"""MCP server exposing the genome tools.

Every tool payload leaves through `gateway.release()` and nothing else does —
see gateway.py for the allow-list and why an undeclared field is refused rather
than stripped. `_release` below is the single egress point in this process.

That is weaker than spec §5, which puts the gateway in its own networked process
with the data plane airgapped behind it. Today Claude reaches this server
directly over stdio, so a bug in *this* file could bypass the module a process
boundary would have stopped. Recorded as such in decisions.md (D-024) rather
than described as finished.

Run:  .env/bin/python -m g_engine.server
"""

from __future__ import annotations

import json
import logging
from typing import Any

from mcp.server.mcpserver import MCPServer

from . import annotation, config, gateway, query, tools
from .bam import Reads, RegionError

logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
log = logging.getLogger("g.engine")

INSTRUCTIONS = """\
These tools read one person's aligned nanopore sequencing reads. The reads are the
source of truth; there is no variant list standing in front of them.

How to use them well:

- When a question takes more than one step, send the whole plan to `run_query`
  instead of calling tools one at a time. What comes back is one signed object
  carrying the plan, every answer, what the engine was reading, and a
  `result_hash` the person can re-run in a year and diff. An argument may
  reference an earlier step as `"$1.locus"`. A single-step question does not
  need it.
- Resolve a gene to coordinates first, then ask about the locus. If `resolve_locus`
  refuses because refGene places the symbol at several loci, do not retry it with
  the same name: the symbol genuinely does not identify one region. Use the
  coordinates it lists, and say which copy you answered about.
- Call `region_summary` before interpreting anything. Depth and MAPQ decide how much
  the rest of the answer is worth.
- Call `mappability` before any confident claim about a repetitive or paralogous
  region. If it says `unreliable`, say so instead of answering; if `caution`, answer
  with the reason attached. It judges whether reads are placed correctly — read
  `coverage_evenness` separately, because uneven depth is reported there and
  deliberately does not change the verdict.
- Call `reference_composition` before interpreting absent coverage or odd depth. A
  gap in GRCh38 and a deletion in this person look identical until you do. It also
  names the paralogue behind a low-MAPQ region.
- Call `phase_region` before describing anything as allele-specific, or two variants
  as being on the same or opposite copies.
- For methylation that differs between the two copies — imprinting, allele-specific
  silencing — call `allele_specific_methylation`, not `phase_region` and
  `methylation_profile` separately. They cannot be joined after the fact. It
  analyses **one phase block**, which is usually smaller than the locus you asked
  about: read `analysed_locus` and report which DNA the answer covers. Methylation
  outside a phase block cannot be attributed to a haplotype at all.
- For "is this cytosine methylated", read the `any_modified_C` row, not 5mC alone.
  The model splits probability between 5mC and 5hmC, so a site modified on half the
  molecules can read 0.000 for each mark separately.
- A result saying no reads, no heterozygous sites, or "refused" is a real answer.
  Report it. Do not retry with a different region hoping for something better.

"No reads here" is not "deleted here". Those are different claims and only
`reference_composition` separates them.

Two things these tools will not do for you: they do not know ploidy, sex or
organelle copy number, so read `cannot_distinguish` before treating a depth flag
as a defect; and haplotype 1 and 2 are arbitrary labels that cannot be assigned to
a parent without trio data.

Every number comes from the reads. Report coverage and reliability alongside any
claim, and never state more certainty than the depth supports. These tools do not
diagnose; findings worth acting on belong with a genetic counsellor.
"""

mcp = MCPServer("g.engine", instructions=INSTRUCTIONS)


def _jsonable(payload: dict) -> dict:
    """Normalise a payload to JSON-safe types.

    A round-trip rather than a recursive walk, deliberately: `default=str`
    catches anything pysam or statistics hands back that json cannot encode,
    and doing it here means a surprising type degrades to a string instead of
    failing the whole call. On a 77 KB payload this costs under a millisecond,
    against the ~5 s the remote BAM fetch costs.
    """
    return json.loads(json.dumps(payload, default=str))


def _run(fn, **kwargs) -> dict:
    """Call a tool and return its result as an object.

    Returns a dict, not a JSON string. Annotating these tools `-> str` made the
    SDK derive an output schema of `{"result": {"type": "string"}}` and ship
    `structured_content` as `{"result": "<JSON string>"}`, so every consumer had
    to parse twice and the advertised schema claimed the tool returned a string
    when it returns a genome analysis. Returning the object fixes the payload and
    the schema together.

    A RegionError is a legitimate result, not a crash: "this region is too big"
    or "that gene does not exist" is information the model should relay, not an
    exception that makes it retry blindly.
    """
    name = getattr(fn, "__name__", "unknown")
    try:
        payload = _jsonable(fn(**kwargs))
    except RegionError as exc:
        payload = {"refused": str(exc), "_class": "public"}
    except Exception as exc:  # noqa: BLE001
        log.exception("tool failed")
        payload = {"error": f"{type(exc).__name__}: {exc}", "_class": "public"}
    return _release(name, payload)


def _release(name: str, payload: dict) -> dict:
    """Everything a tool produces leaves through the gateway or not at all.

    This is the single egress point in the process. A refusal here is not a
    failure of the query — it means a field was returned that nobody has
    classified, and the honest answer is to say so rather than to ship it and
    find out later.
    """
    try:
        return gateway.release(name, payload)
    except gateway.GatewayRefusal as exc:
        log.error("gateway refused %s at the %s layer: %s", name, exc.layer, exc.reason)
        # Built here, not gated again: it carries no field values by
        # construction, only paths and the reason.
        return {
            "refused_by_gateway": exc.reason,
            "layer": exc.layer,
            "detail": exc.detail,
            "note": (
                "the measurement may have succeeded; what failed is the policy "
                "check on what may leave the device. Nothing was sent."
            ),
            "_class": "public",
        }


@mcp.tool()
def resolve_locus(
    gene: str | None = None, feature: str = "gene", region: str | None = None
) -> dict[str, Any]:
    """Resolve a gene symbol or region string to genomic coordinates.

    Call this first whenever a question names a gene. `feature` may be "gene"
    (the whole transcript span) or "promoter" (-2000/+500 bp around the TSS).
    Pass `region` instead for an explicit "chr17:7668402-7687550".
    """
    return _run(tools.resolve_locus, gene=gene, feature=feature, region=region)


@mcp.tool()
def region_summary(locus: str) -> dict[str, Any]:
    """Summarise the reads over a region: depth, read lengths, MAPQ, strand balance.

    The right first call for almost any question about a place in the genome.
    Reports coverage gaps explicitly — a region with no reads returns zero, not
    an error, because "nothing covers this" is a real answer.
    """
    return _run(tools.region_summary, locus=locus)


@mcp.tool()
def coverage_profile(locus: str, window: int = 100) -> dict[str, Any]:
    """Sequencing depth in windows across a region.

    Use to find dips, dropouts and pile-ups — e.g. a deletion shows as a run of
    low-depth windows. Large regions are evenly subsampled rather than truncated,
    and the result says so.
    """
    return _run(tools.coverage_profile, locus=locus, window=window)


@mcp.tool()
def mappability(locus: str) -> dict[str, Any]:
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
) -> dict[str, Any]:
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
) -> dict[str, Any]:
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
def phase_region(locus: str) -> dict[str, Any]:
    """Read-backed phasing: which variants lie on the same physical molecule.

    Returns haplotype blocks with their span, heterozygous site count and the
    agreement among linking reads. Call this before claiming anything is
    allele-specific, or that two variants are in trans. Returns phased=false with
    a reason when the region has too few heterozygous sites to phase.
    """
    return _run(tools.phase_region, locus=locus)


@mcp.tool()
def reference_composition(locus: str) -> dict[str, Any]:
    """What GRCh38 itself is made of at a locus: gaps, centromere, paralogues.

    Call this whenever coverage is absent or depth is strange, BEFORE saying what
    it means. Zero coverage over an assembly gap is certain in advance and says
    nothing about the person; zero coverage over ordinary sequence is a finding.
    The two are indistinguishable without this call.

    Also names the paralogue behind a low-MAPQ region — SMN1's partner, a
    pseudogene, a segmental duplication — and its percent identity. Returns
    public facts about the assembly only; nothing here comes from the person's
    reads.
    """
    return _run(tools.reference_composition, locus=locus)


@mcp.tool()
def unmapped_summary(sample_size: int = 5000) -> dict[str, Any]:
    """The reads that did not align anywhere: how many, and how long.

    Counts are exact, from the index. The length distribution comes from a
    bounded sample of the unplaced records, and the result says so. Use when
    asked how complete the alignment is, or whether something might be missing
    from the reference — a long read that will not align is the interesting
    case, a short one usually is not.

    Cannot say what the unmapped sequence is; that needs assembly or a pangenome.
    """
    return _run(tools.unmapped_summary, sample_size=sample_size)


@mcp.tool()
def run_query(plan: list[dict[str, Any]], asked: str | None = None) -> dict[str, Any]:
    """Run a multi-step plan and return it as one signed, re-runnable object.

    `plan` is a list of steps, each `{"tool": ..., "args": {...}}`. An argument
    may reference an earlier step's output as `"$1.locus"` or `"$2.block.span"`,
    so a plan reads as a plan rather than as coordinates copied by hand.

    Prefer this to calling tools one by one when the question takes more than
    one step. What comes back carries the plan, every answer, what the engine
    was reading, what left the device, a `result_hash` over the deterministic
    part, and an Ed25519 signature over the whole record. Re-run the same plan
    later and compare `result_hash`: equal means the same answer, different
    means an input moved and the manifest says which.

    A step that refuses stops the plan rather than feeding a refusal into the
    next step's arguments. That is a result, not an error — read it and say so.
    """
    try:
        obj = query.run(plan, asked=asked)
    except query.PlanError as exc:
        return {"refused": str(exc), "_class": "public"}
    except Exception as exc:  # noqa: BLE001
        log.exception("query failed")
        return {"error": f"{type(exc).__name__}: {exc}", "_class": "public"}
    obj["_class"] = "derived"
    try:
        return gateway.release_query(obj)
    except gateway.GatewayRefusal as exc:
        log.error("gateway refused a query object: %s", exc.reason)
        return {
            "refused_by_gateway": exc.reason,
            "layer": exc.layer,
            "detail": exc.detail,
            "_class": "public",
        }


@mcp.tool()
def verify_query(query_object: dict[str, Any]) -> dict[str, Any]:
    """Check a query object's signature and recompute its result hash.

    Answers two separate questions. `result_hash_matches` says the answers
    still match the plan and manifest they were recorded with.
    `signature_valid` says the whole record — timings and timestamps included —
    has not been edited since this device signed it. A tampered timestamp
    breaks the signature while leaving the result hash intact, which is the
    intended distinction, not a contradiction.
    """
    try:
        out = query.verify(query_object)
    except Exception as exc:  # noqa: BLE001
        return {"error": f"{type(exc).__name__}: {exc}", "_class": "public"}
    out["verdict"] = (
        "intact"
        if out.get("signature_valid") and out.get("result_hash_matches")
        else "do not rely on this record"
    )
    out["_class"] = "public"
    return _release("verify_query", out)


@mcp.tool()
def manifest() -> dict[str, Any]:
    """What this engine is reading: sample, reference, basecaller, annotation.

    Call when asked how a result was produced, or whether it can be reproduced.
    """
    return _release(
        "manifest",
        _jsonable(
        {
            **config.MANIFEST,
            "gateway": gateway.status(),
            "data_source": config.data_source(),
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
            "signing_public_key": query.public_key_line(),
            "signing_note": (
                "query objects from run_query are signed with this device's "
                "Ed25519 key. Anyone holding this public key can verify one "
                "without the device — that is why it is asymmetric and the "
                "egress log's HMAC is not. data/gateway/signing.pub "
                "holds the same key as a PEM."
            ),
            "transient_read_retries": Reads.stats()["transient_read_retries"],
            "retries_note": (
                "dropped connections to the remote BAM that were retried and "
                "survived, this process. Non-zero does not invalidate any answer "
                "— a retried read is re-collected from scratch, never stitched "
                "from a partial one — but a climbing count means the link is "
                "unreliable and queries are slower than they look."
            ),
            "modbase_note": (
                "the declared modbase model produces 5mC and 5hmC only, yet the "
                "reads also carry 6mA calls. The discrepancy is unresolved; 6mA "
                "figures from this BAM should not be treated as measurements."
            ),
            "_class": "public",
        }
        ),
    )


def main() -> None:
    log.info("g.engine MCP server — %s, %s", config.MANIFEST["sample"], config.REFERENCE)
    mcp.run()


if __name__ == "__main__":
    main()
