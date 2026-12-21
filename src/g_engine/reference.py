"""What the reference itself is made of at a locus.

This module describes GRCh38, not the person. That distinction is the whole
point: without it the engine cannot tell a homozygous deletion from a run of N
in the assembly, and a blind test of Phase 1 found exactly that hole — a 90 kb
window of zero coverage at chr22:18,243,000-18,333,000 that nothing in the
catalogue could explain (it is a `contig` gap).

Three tracks, built once by scripts/fetch-reference-tracks.sh:

    gaps.tsv         assembly gaps — contig, scaffold, telomere, centromere,
                     heterochromatin, short_arm. Runs of N. No read can align
                     here, so absent coverage is the reference's doing.
    centromeres.tsv  centromere models. Present as sequence but largely
                     modelled, so alignment there is unreliable by construction.
    segdups.tsv      segmental duplications, with the paralogue each one aligns
                     to and the identity between them. This is what lets the
                     engine name SMN2 when asked about SMN1.

Kept local rather than queried from an API, deliberately: a per-query reference
lookup would leak which regions this person is examining, which is close to
leaking what they are worried about. See docs/decisions.md D-011 and D-015.

UCSC tables are 0-based half-open; loci here are 1-based inclusive. The
conversion happens once, on load, so every coordinate below is 1-based.
"""

from __future__ import annotations

import csv
import functools

from . import config
from .bam import Locus, RegionError

TRACKS = {
    "gaps": ("gaps.tsv", ("type", "bridge")),
    "centromeres": ("centromeres.tsv", ("model",)),
    "segdups": ("segdups.tsv", ("other_chrom", "other_start", "other_end", "frac_match")),
}


@functools.lru_cache(maxsize=len(TRACKS))
def _track(name: str) -> dict[str, list[dict]]:
    """Load a track, grouped by contig, as 1-based inclusive intervals."""
    filename, extra = TRACKS[name]
    path = config.ANNOTATION / filename
    if not path.exists():
        raise RegionError(
            f"no {name} track; run scripts/fetch-reference-tracks.sh first. "
            "Without it the engine cannot tell a reference gap from a deletion, "
            "so it will not guess."
        )
    by_chrom: dict[str, list[dict]] = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            rec = {
                "start": int(row["start"]) + 1,  # UCSC start is 0-based
                "end": int(row["end"]),          # UCSC end is exclusive == 1-based inclusive
            }
            for k in extra:
                rec[k] = row[k]
            by_chrom.setdefault(row["chrom"], []).append(rec)
    for recs in by_chrom.values():
        recs.sort(key=lambda r: r["start"])
    return by_chrom


def overlapping(name: str, locus: Locus) -> list[dict]:
    """Records of a track that overlap a locus, each with its overlap in bp.

    A linear scan per contig: a few thousand records at most, which is
    microseconds against the ~5 s a remote BAM fetch costs. Chosen over a
    bisect because an interval tree's edge cases are a worse trade here than
    the time saved.
    """
    out = []
    for rec in _track(name).get(locus.chrom, ()):
        if rec["start"] > locus.end:
            break  # sorted by start; nothing later can overlap
        if rec["end"] < locus.start:
            continue
        hit = dict(rec)
        hit["overlap_bp"] = min(rec["end"], locus.end) - max(rec["start"], locus.start) + 1
        out.append(hit)
    return out


def covered_bp(records: list[dict], locus: Locus) -> int:
    """Union of the records' overlap with the locus.

    Summing `overlap_bp` would double-count: segmental duplications overlap each
    other heavily, and a naive sum reports 294,372 bp inside a 100,000 bp window.
    """
    spans = sorted(
        (max(r["start"], locus.start), min(r["end"], locus.end)) for r in records
    )
    total = 0
    cur_s = cur_e = None
    for s, e in spans:
        if cur_e is None or s > cur_e + 1:
            if cur_e is not None:
                total += cur_e - cur_s + 1
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        total += cur_e - cur_s + 1
    return total


def available() -> bool:
    try:
        for name in TRACKS:
            _track(name)
        return True
    except RegionError:
        return False


def summary(locus: Locus) -> dict:
    """Gap / centromere / segdup composition of a locus. Reference facts only."""
    n = locus.length
    gaps = overlapping("gaps", locus)
    cents = overlapping("centromeres", locus)
    sds = overlapping("segdups", locus)

    gap_bp = covered_bp(gaps, locus)
    cent_bp = covered_bp(cents, locus)
    sd_bp = covered_bp(sds, locus)

    partners = sorted(sds, key=lambda r: -float(r["frac_match"]))
    return {
        "length_bp": n,
        "assembly_gap": {
            "bp": gap_bp,
            "fraction": round(gap_bp / n, 4),
            "types": sorted({r["type"] for r in gaps}),
            "records": [
                {
                    "span": f"{locus.chrom}:{r['start']}-{r['end']}",
                    "type": r["type"],
                    "bridged": r["bridge"] != "no",
                    "overlap_bp": r["overlap_bp"],
                }
                for r in gaps[:20]
            ],
        },
        "centromere": {
            "bp": cent_bp,
            "fraction": round(cent_bp / n, 4),
            "models": sorted({r["model"] for r in cents})[:10],
        },
        "segmental_duplication": {
            "bp": sd_bp,
            "fraction": round(sd_bp / n, 4),
            "n_records": len(sds),
            "max_identity": (
                max(float(r["frac_match"]) for r in sds) if sds else None
            ),
            "paralogues": [
                {
                    "partner": f"{r['other_chrom']}:{r['other_start']}-{r['other_end']}",
                    "identity": float(r["frac_match"]),
                    "overlap_bp": r["overlap_bp"],
                }
                for r in partners[:10]
            ],
        },
        "resolvable_bp": n - gap_bp,
        "fraction_resolvable": round((n - gap_bp) / n, 4),
    }
