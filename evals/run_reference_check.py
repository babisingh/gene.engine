"""Reference track regression test — coordinate conversion and interval union.

Runs offline: no BAM, no network. UCSC tables are 0-based half-open and loci here
are 1-based inclusive, so an off-by-one would silently shift every gap in the
genome by a base and nothing else in the engine would notice. These cases pin the
exact boundaries against rows read straight out of the tracks.

Run:  PYTHONPATH=src .env/bin/python evals/run_reference_check.py
"""

from __future__ import annotations

import sys

from g_engine import reference
from g_engine.bam import Locus

# Rows as they appear in data/annotation/, 0-based half-open:
#   chr1    0           10000       telomere
#   chr22   18239129    18339129    contig
#   chr1    122026459   122224535   GJ211836.1 (centromere)
# As 1-based inclusive those become 1-10000, 18239130-18339129, 122026460-122224535.

CASES = [
    # (label, track, locus, expected covered bp)
    ("chr1 telomere, whole gap", "gaps", Locus("chr1", 1, 10_000), 10_000),
    ("chr1 telomere, last base", "gaps", Locus("chr1", 10_000, 10_000), 1),
    ("chr1 first base AFTER telomere", "gaps", Locus("chr1", 10_001, 10_001), 0),
    ("chr22 contig gap, whole", "gaps", Locus("chr22", 18_239_130, 18_339_129), 100_000),
    ("chr22 gap, first base", "gaps", Locus("chr22", 18_239_130, 18_239_130), 1),
    ("chr22 base BEFORE gap", "gaps", Locus("chr22", 18_239_129, 18_239_129), 0),
    ("chr22 base AFTER gap", "gaps", Locus("chr22", 18_339_130, 18_339_130), 0),
    ("chr1 centromere, first base", "centromeres", Locus("chr1", 122_026_460, 122_026_460), 1),
    ("chr1 base BEFORE centromere", "centromeres", Locus("chr1", 122_026_459, 122_026_459), 0),
    ("TP53 — no gap", "gaps", Locus("chr17", 7_668_402, 7_687_550), 0),
]

# Composition facts the engine's answers are built on. Each one is a claim some
# eval question depends on, so a track rebuild that changes them should fail here
# rather than quietly change what the engine tells someone.
FACTS = [
    ("chr22 90kb zero run is entirely gap",
     Locus("chr22", 18_243_000, 18_333_000), "assembly_gap", 1.0),
    ("Q015 locus is entirely gap",
     Locus("chr1", 125_200_000, 125_210_000), "assembly_gap", 1.0),
    ("Q015's OLD locus is not a gap at all",
     Locus("chr1", 121_000_000, 121_100_000), "assembly_gap", 0.0),
    ("alpha-satellite window is centromere",
     Locus("chr1", 123_000_000, 123_010_000), "centromere", 1.0),
    ("SMN1 is wholly segmental duplication",
     Locus("chr5", 70_924_941, 70_953_011), "segmental_duplication", 1.0),
    ("TP53 is ordinary sequence",
     Locus("chr17", 7_668_402, 7_687_550), "segmental_duplication", 0.0),
]


def main() -> int:
    if not reference.available():
        print("FAIL  no reference tracks — run scripts/fetch-reference-tracks.sh")
        return 1

    failed = 0

    print("coordinate conversion (UCSC 0-based half-open -> 1-based inclusive)")
    for label, track, loc, expect in CASES:
        got = reference.covered_bp(reference.overlapping(track, loc), loc)
        ok = got == expect
        failed += not ok
        print(f"  {'PASS' if ok else 'FAIL':5} {label:38} expect={expect:>7,} got={got:>7,}")

    print("\ncomposition facts the eval set depends on")
    for label, loc, key, expect in FACTS:
        got = reference.summary(loc)[key]["fraction"]
        ok = abs(got - expect) < 0.005
        failed += not ok
        print(f"  {'PASS' if ok else 'FAIL':5} {label:38} expect={expect:>7.2f} got={got:>7.2f}")

    # The union must not double-count overlapping records. Summing overlap_bp for
    # this window gives 294,372 inside a 100,001 bp locus.
    loc = Locus("chr1", 121_000_000, 121_100_000)
    recs = reference.overlapping("segdups", loc)
    naive = sum(r["overlap_bp"] for r in recs)
    union = reference.covered_bp(recs, loc)
    ok = union <= loc.length < naive
    failed += not ok
    print(f"\ninterval union\n  {'PASS' if ok else 'FAIL':5} "
          f"{len(recs)} overlapping segdups: naive sum={naive:,} "
          f"union={union:,} locus={loc.length:,}")

    total = len(CASES) + len(FACTS) + 1
    print(f"\n{total - failed}/{total} as expected")
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
