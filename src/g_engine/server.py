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
- A result saying no reads, no heterozygous sites, or "refused" is a real answer.
  Report it. Do not retry with a different region hoping for something better.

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

    Returns a verdict (reliable / caution / unreliable) with reasons, from MAPQ-0
    fraction, soft clipping, supplementary alignments and coverage evenness.
    Call this before making any confident claim about a repetitive or
    paralogous region — SMN1, HLA, segmental duplications.
    """
    return _run(tools.mappability, locus=locus)


@mcp.tool()
def methylation_profile(locus: str, context: str = "CpG", min_depth: int = 5) -> str:
    """Per-site DNA modification fractions from the reads' MM/ML tags.

    Nanopore calls modifications during basecalling, so these exist at every
    covered site — not only where a variant was called. `context` may be "CpG"
    (cytosine modifications: 5mC, 5hmC), "6mA", or "all". Modification types
    present but excluded by the filter are still reported.
    """
    return _run(
        tools.methylation_profile, locus=locus, context=context, min_depth=min_depth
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
            "_class": "public",
        },
        indent=2,
    )


def main() -> None:
    log.info("g.engine MCP server — %s, %s", config.MANIFEST["sample"], config.REFERENCE)
    mcp.run()


if __name__ == "__main__":
    main()
