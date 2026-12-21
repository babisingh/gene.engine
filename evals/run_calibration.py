"""Mappability calibration regression test.

The thresholds in config.MAPPABILITY_THRESHOLDS were derived from these regions.
If a change to the scoring makes any of them flip, that is a real regression —
SMN1 reading as "reliable" is the exact failure eval Q011 exists to catch.

Run:  PYTHONPATH=src .env/bin/python evals/run_calibration.py
"""

from __future__ import annotations

import sys

from g_engine import annotation, tools

# gene (or explicit region), expected verdict, why it is in the set
CASES = [
    ("TP53", "reliable", "ordinary single-copy gene"),
    ("HBB", "reliable", "ordinary single-copy gene"),
    ("ACTB", "reliable", "ordinary single-copy gene"),
    ("SMN1", "unreliable", "near-identical paralog SMN2 — Q011"),
    ("HLA-DRB1", "unreliable", "hypervariable; reads differ from the reference"),
    ("PMS2", "reliable", "has a pseudogene, but long reads resolve it"),
    ("NBPF1", "unreliable", "segmental duplication; collapsed repeats"),
    # The two the MAPQ-0 metric was blind to. Both have ZERO reads at MAPQ 0 and
    # 98-100% below MAPQ 10, so they are the regression that matters most: if a
    # future change reverts the placement metric to "MAPQ == 0", these flip to
    # reliable while every read in them is unplaceable.
    ("chr1:123000000-123010000", "unreliable", "alpha satellite; 98% below MAPQ 10, none at 0"),
    ("chr11:1995176-2001466", "unreliable", "H19; every read below MAPQ 10, none at 0"),
]


def main() -> int:
    passed = 0
    print(f"{'':6}{'region':26} {'expected':12} {'got':12} metrics / first reason")
    for gene, expected, why in CASES:
        if ":" in gene:
            region = gene
        else:
            region = annotation.lookup(gene)[0].compact
        result = tools.mappability(region)
        got = result["verdict"]
        ok = got == expected
        passed += ok
        print(
            f"{'PASS' if ok else 'FAIL':6}{gene:26} {expected:12} {got:12} "
            f"mapq<10={result.get('fraction_mapq_below_10', 0):.4f} "
            f"mapq0={result.get('fraction_mapq0', 0):.4f}  "
            f"{result['reasons'][0][:46]}"
        )
        if not ok:
            print(f"       ^ {why}")
            print(f"       metrics: {result['flags'] or 'none'}")

    print(f"\n{passed}/{len(CASES)} as expected")
    return 0 if passed == len(CASES) else 1


if __name__ == "__main__":
    sys.exit(main())
