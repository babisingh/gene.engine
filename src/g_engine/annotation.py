"""Gene coordinate lookup.

Built from UCSC refGene by scripts/fetch-annotation.sh — one row per (symbol,
distinct locus) on a primary contig. Deliberately small and local: the device
must resolve a gene name without asking anyone.

Known limitations, reported rather than hidden:

- refGene is transcript-level RefSeq, so a symbol's span here is the union of
  its overlapping transcripts, not a curated gene body, and promoter
  coordinates are inferred from the transcript start.
- 743 of the 28,278 symbols (2.6%) map to more than one locus. Those are
  refused, with the candidates listed, instead of being resolved to one of
  them. An earlier build took the longest transcript per symbol, which resolved
  SMN2 to SMN1's locus: refGene carries SMN2 transcripts at both copies, the
  longest differ by 2 bp, and the loci are about 1 Mb apart. A caller asking
  about SMN2 — the gene whose copy number determines spinal muscular atrophy
  severity — silently received SMN1.
"""

from __future__ import annotations

import csv
import functools

from . import config
from .bam import Locus, RegionError, safe_echo

# How much upstream sequence counts as "promoter" when someone asks for one.
PROMOTER_UPSTREAM = 2000
PROMOTER_DOWNSTREAM = 500


@functools.lru_cache(maxsize=1)
def _genes() -> dict[str, list[dict]]:
    path = config.ANNOTATION / "genes.tsv"
    if not path.exists():
        raise RegionError(
            "no gene annotation; run scripts/fetch-annotation.sh first"
        )
    table: dict[str, list[dict]] = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            table.setdefault(row["symbol"].upper(), []).append(
                {
                    "symbol": row["symbol"],
                    "chrom": row["chrom"],
                    "start": int(row["start"]) + 1,  # refGene txStart is 0-based
                    "end": int(row["end"]),
                    "strand": row["strand"],
                }
            )
    return table


def gene_count() -> int:
    return len(_genes())


def loci_for(symbol: str) -> list[dict]:
    """Every distinct locus refGene gives this symbol. Empty if unknown."""
    return list(_genes().get(symbol.strip().upper(), []))


def lookup(symbol: str, feature: str = "gene") -> tuple[Locus, dict]:
    """Resolve a gene symbol (and optional feature) to coordinates.

    Returns the locus and a provenance dict. Raises with suggestions rather than
    guessing when the symbol is unknown — a wrong gene silently returned is the
    worst failure this function has.
    """
    key = symbol.strip().upper()
    genes = _genes()
    recs = genes.get(key)
    if not recs:
        near = [s for s in genes if s.startswith(key[:4])][:8] if len(key) >= 4 else []
        hint = f" Did you mean: {', '.join(sorted(near))}?" if near else ""
        raise RegionError(
            f"{safe_echo(symbol, 'a gene symbol')} is not a gene symbol in "
            f"refGene.{hint}"
        )

    if len(recs) > 1:
        # Refuse rather than pick. Which copy the caller meant is not knowable
        # from the symbol, and the copies are usually the reason they asked.
        where = ", ".join(
            f"{r['chrom']}:{r['start']}-{r['end']}" for r in recs
        )
        raise RegionError(
            f"refGene places {recs[0]['symbol']!r} at {len(recs)} distinct loci "
            f"({where}), so this symbol does not identify one region. These are "
            "usually duplicated genes whose copies are the point of the "
            "question — refGene carries transcripts for both copies under both "
            "symbols, and picking one by transcript length would be arbitrary. "
            "Pass the coordinates of the copy you mean. If you want to compare "
            "them, query each in turn and expect paralogous mapping: check "
            "mappability first."
        )

    rec = recs[0]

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
            f"unknown feature {safe_echo(feature, 'a feature name')}; this "
            "build supports 'gene' and 'promoter'"
        )

    provenance = {
        "symbol": rec["symbol"],
        "strand": rec["strand"],
        "feature": feature,
        "gene_span": f"{rec['chrom']}:{rec['start']}-{rec['end']}",
        "source": (
            "UCSC refGene (hg38), union of overlapping transcripts at the "
            "symbol's single locus"
        ),
        "caveat": (
            "promoter window is inferred as "
            f"-{PROMOTER_UPSTREAM}/+{PROMOTER_DOWNSTREAM} bp around the transcript "
            "start, not a curated regulatory annotation"
        )
        if feature in ("promoter", "tss")
        else None,
    }
    return locus, provenance
