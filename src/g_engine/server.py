"""MCP server exposing the genome tools.

Phase 1 deliberately has no policy gateway: this server is pointed straight at
Claude so the *tool design* can be judged before any privacy machinery is built
(spec §16, step 5 — the go/no-go checkpoint). The gateway arrives in step 1.8,
and this server does not change when it does; it simply stops being reachable
from outside.

Run:  .env/bin/python -m g_engine.server
"""

from __future__ import annotations

import json
import logging

from mcp.server.mcpserver import MCPServer

from . import annotation, config, tools
from .bam import RegionError

logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
log = logging.getLogger("g.engine")

INSTRUCTIONS = """\
These tools read one person's aligned nanopore sequencing reads. The reads are the
source of truth; there is no variant list standing in front of them.

How to use them well:

- Resolve a gene to coordinates first, then ask about the locus.
- Call `region_summary` before interpreting anything. Depth and MAPQ decide how much
  the rest of the answer is worth.
- Call `mappability` before any confident claim about a repetitive or paralogous
  region. If it says unreliable, say so instead of answering.
- Call `phase_region` before describing anything as allele-specific, or two variants
  as being on the same or opposite copies.
- For methylation that differs between the two copies — imprinting, allele-specific
  silencing — call `allele_specific_methylation`, not `phase_region` and
  `methylation_profile` separately. They cannot be joined after the fact.
- A result saying no reads, no heterozygous sites, or "refused" is a real answer.
  Report it. Do not retry with a different region hoping for something better.

Two things these tools will not do for you: they do not know ploidy, sex or
organelle copy number, so read `cannot_distinguish` before treating a depth flag
as a defect; and haplotype 1 and 2 are arbitrary labels that cannot be assigned to
a parent without trio data.

Every number comes from the reads. Report coverage and reliability alongside any
claim, and never state more certainty than the depth supports. These tools do not
diagnose; findings worth acting on belong with a genetic counsellor.
"""

mcp = MCPServer("g.engine", instructions=INSTRUCTIONS)


def _run(fn, **kwargs) -> str:
    """Call a tool and serialise it, turning refusals into readable answers.

    A RegionError is a legitimate result, not a crash: "this region is too big"
    or "that gene does not exist" is information the model should relay, not an
    exception that makes it retry blindly.
    """
    try:
        return json.dumps(fn(**kwargs), indent=2, default=str)
    except RegionError as exc:
        return json.dumps({"refused": str(exc), "_class": "public"}, indent=2)
    except Exception as exc:  # noqa: BLE001
        log.exception("tool failed")
        return json.dumps(
            {"error": f"{type(exc).__name__}: {exc}", "_class": "public"}, indent=2
        )


@mcp.tool()
def resolve_locus(
    gene: str | None = None, feature: str = "gene", region: str | None = None
) -> str:
    """Resolve a gene symbol or region string to genomic coordinates.

    Call this first whenever a question names a gene. `feature` may be "gene"
    (the whole transcript span) or "promoter" (-2000/+500 bp around the TSS).
    Pass `region` instead for an explicit "chr17:7668402-7687550".
    """
    return _run(tools.resolve_locus, gene=gene, feature=feature, region=region)


@mcp.tool()
def region_summary(locus: str) -> str:
    """Summarise the reads over a region: depth, read lengths, MAPQ, strand balance.

    The right first call for almost any question about a place in the genome.
    Reports coverage gaps explicitly — a region with no reads returns zero, not
    an error, because "nothing covers this" is a real answer.
    """
    return _run(tools.region_summary, locus=locus)


@mcp.tool()
def coverage_profile(locus: str, window: int = 100) -> str:
    """Sequencing depth in windows across a region.

    Use to find dips, dropouts and pile-ups — e.g. a deletion shows as a run of
    low-depth windows. Large regions are evenly subsampled rather than truncated,
    and the result says so.
    """
    return _run(tools.coverage_profile, locus=locus, window=window)


@mcp.tool()
def mappability(locus: str) -> str:
    """Judge whether a region's alignments can be trusted.

    Returns a verdict (reliable / caution / unreliable) with reasons, from the
    fraction of reads below MAPQ 10, soft clipping, supplementary alignments,
    coverage evenness and depth against the genome baseline. Call this before
    making any confident claim about a repetitive or paralogous region — SMN1,
    HLA, segmental duplications.

    The flags are observations, not causes. `cannot_distinguish` lists what this
    tool has no model for — ploidy, organelle copy number, copy-number variation
    — and on chrM, chrX and chrY it says outright that unusual depth is expected.
    """
    return _run(tools.mappability, locus=locus)


@mcp.tool()
def methylation_profile(
    locus: str,
    context: str = "CpG",
    min_depth: int = 5,
    summary_only: bool = False,
) -> str:
    """Per-site DNA modification fractions from the reads' MM/ML tags.

    Nanopore calls modifications during basecalling, so these exist at every
    covered site — not only where a variant was called.

    `context` selects which sites count:
      "CpG"   cytosines in a CG dinucleotide — what is normally meant by
              "methylation", and the only context in which promoter or
              CpG-island figures are interpretable.
      "any_C" every cytosine call the basecaller emits, all-context. About five
              times as many sites as "CpG"; dilutes island measurements.
      "6mA"   adenine modifications. See the provenance_warning if any appear.
      "all"   everything.

    Set `summary_only` to skip the per-site table when only the aggregate is
    wanted — the table can run to tens of thousands of rows.
    """
    return _run(
        tools.methylation_profile,
        locus=locus,
        context=context,
        min_depth=min_depth,
        summary_only=summary_only,
    )


@mcp.tool()
def allele_specific_methylation(
    locus: str, context: str = "CpG", min_depth: int = 5
) -> str:
    """Compare methylation between the two haplotypes at a locus.

    Phases the reads and reads their modification calls in one pass, joining the
    two on read identity internally, and reports per-haplotype methylation plus
    the per-site difference. This is the question a variant list cannot answer:
    at an imprinted locus (GNAS, H19/IGF2, SNRPN) the two alleles carry different
    methylation and no genotype table shows it.

    Use this instead of calling `phase_region` and `methylation_profile`
    separately — their outputs cannot be joined, by design, because the join key
    is the read name.

    Reports that the alleles differ, not which parent each came from. Check
    `n_blocks` is 1: haplotype labels do not carry across phase blocks.
    """
    return _run(
        tools.allele_specific_methylation,
        locus=locus,
        context=context,
        min_depth=min_depth,
    )


@mcp.tool()
def phase_region(locus: str) -> str:
    """Read-backed phasing: which variants lie on the same physical molecule.

    Returns haplotype blocks with their span, heterozygous site count and the
    agreement among linking reads. Call this before claiming anything is
    allele-specific, or that two variants are in trans. Returns phased=false with
    a reason when the region has too few heterozygous sites to phase.
    """
    return _run(tools.phase_region, locus=locus)


@mcp.tool()
def manifest() -> str:
    """What this engine is reading: sample, reference, basecaller, annotation.

    Call when asked how a result was produced, or whether it can be reproduced.
    """
    return json.dumps(
        {
            **config.MANIFEST,
            "genes_in_annotation": annotation.gene_count(),
            "annotation_source": "UCSC refGene (hg38)",
            "max_region_bp": config.MAX_REGION_BP,
            "max_reads_per_region": config.MAX_READS,
            "limits_note": (
                f"a region is refused above {config.MAX_REGION_BP:,} bp OR above "
                f"{config.MAX_READS:,} overlapping reads, whichever binds first. "
                "At this sample's baseline depth (~53x, ~23 kb reads) the span "
                "limit binds first. The read ceiling binds only where depth is "
                "far above baseline — centromeres, satellite arrays, collapsed "
                "repeats — which is exactly where a wide request is most likely "
                "to be made. A refusal names a span that would fit."
            ),
            "modbase_note": (
                "the declared modbase model produces 5mC and 5hmC only, yet the "
                "reads also carry 6mA calls. The discrepancy is unresolved; 6mA "
                "figures from this BAM should not be treated as measurements."
            ),
            "_class": "public",
        },
        indent=2,
    )


def main() -> None:
    log.info("g.engine MCP server — %s, %s", config.MANIFEST["sample"], config.REFERENCE)
    mcp.run()


if __name__ == "__main__":
    main()
