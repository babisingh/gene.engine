"""Gene coordinate lookup.

Built from UCSC refGene by scripts/fetch-annotation.sh — one row per symbol, longest
transcript, primary contigs only. Deliberately small and local: the device must
resolve a gene name without asking anyone.

Known limitation, reported rather than hidden: refGene is transcript-level RefSeq,
so a symbol's span here is the longest transcript, not a curated gene body, and
promoter coordinates are inferred from the transcript start.
"""

from __future__ import annotations

import csv
import functools

from . import config
from .bam import Locus, RegionError

# How much upstream sequence counts as "promoter" when someone asks for one.
PROMOTER_UPSTREAM = 2000
PROMOTER_DOWNSTREAM = 500


@functools.lru_cache(maxsize=1)
def _genes() -> dict[str, dict]:
    path = config.ANNOTATION / "genes.tsv"
    if not path.exists():
        raise RegionError(
            "no gene annotation; run scripts/fetch-annotation.sh first"
        )
    table: dict[str, dict] = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            table[row["symbol"].upper()] = {
                "symbol": row["symbol"],
                "chrom": row["chrom"],
                "start": int(row["start"]) + 1,  # refGene txStart is 0-based
                "end": int(row["end"]),
                "strand": row["strand"],
            }
    return table


def gene_count() -> int:
    return len(_genes())


def lookup(symbol: str, feature: str = "gene") -> tuple[Locus, dict]:
    """Resolve a gene symbol (and optional feature) to coordinates.

    Returns the locus and a provenance dict. Raises with suggestions rather than
    guessing when the symbol is unknown — a wrong gene silently returned is the
    worst failure this function has.
    """
    key = symbol.strip().upper()
    genes = _genes()
    rec = genes.get(key)
    if rec is None:
        near = [s for s in genes if s.startswith(key[:4])][:8] if len(key) >= 4 else []
        hint = f" Did you mean: {', '.join(sorted(near))}?" if near else ""
        raise RegionError(f"{symbol!r} is not a gene symbol in refGene.{hint}")

    feature = (feature or "gene").lower()
    if feature in ("gene", "body", "transcript"):
        locus = Locus(rec["chrom"], rec["start"], rec["end"])
    elif feature in ("promoter", "tss"):
        if rec["strand"] == "+":
            tss = rec["start"]
            locus = Locus(
                rec["chrom"],
                max(1, tss - PROMOTER_UPSTREAM),
                tss + PROMOTER_DOWNSTREAM,
            )
        else:
            tss = rec["end"]
            locus = Locus(
                rec["chrom"],
                max(1, tss - PROMOTER_DOWNSTREAM),
                tss + PROMOTER_UPSTREAM,
            )
    else:
        raise RegionError(
            f"unknown feature {feature!r}; this build supports 'gene' and 'promoter'"
        )

    provenance = {
        "symbol": rec["symbol"],
        "strand": rec["strand"],
        "feature": feature,
        "gene_span": f"{rec['chrom']}:{rec['start']}-{rec['end']}",
        "source": "UCSC refGene (hg38), longest transcript per symbol",
        "caveat": (
            "promoter window is inferred as "
            f"-{PROMOTER_UPSTREAM}/+{PROMOTER_DOWNSTREAM} bp around the transcript "
            "start, not a curated regulatory annotation"
        )
        if feature in ("promoter", "tss")
        else None,
    }
    return locus, provenance
