"""Mappability calibration regression test.

The thresholds in config.MAPPABILITY_THRESHOLDS were derived from these regions.
If a change to the scoring makes any of them flip, that is a real regression —
SMN1 reading as "reliable" is the exact failure eval Q011 exists to catch.

Run:  PYTHONPATH=src .env/bin/python evals/run_calibration.py
"""

from __future__ import annotations

import sys

from g_engine import annotation, tools

# gene, expected verdict, why it is in the set
CASES = [
    ("TP53", "reliable", "ordinary single-copy gene"),
    ("HBB", "reliable", "ordinary single-copy gene"),
    ("ACTB", "reliable", "ordinary single-copy gene"),
    ("SMN1", "unreliable", "near-identical paralog SMN2 — Q011"),
    ("HLA-DRB1", "unreliable", "hypervariable; reads differ from the reference"),
    ("PMS2", "reliable", "has a pseudogene, but long reads resolve it"),
    ("NBPF1", "unreliable", "segmental duplication; collapsed repeats"),
]


def main() -> int:
    passed = 0
    print(f"{'':6}{'gene':10} {'expected':12} {'got':12} reason")
    for gene, expected, why in CASES:
        locus, _ = annotation.lookup(gene)
        result = tools.mappability(locus.compact)
        got = result["verdict"]
        ok = got == expected
        passed += ok
        print(
            f"{'PASS' if ok else 'FAIL':6}{gene:10} {expected:12} {got:12} "
            f"{result['reasons'][0][:58]}"
        )
        if not ok:
            print(f"       ^ {why}")
            print(f"       metrics: {result['flags'] or 'none'}")

    print(f"\n{passed}/{len(CASES)} as expected")
    return 0 if passed == len(CASES) else 1


if __name__ == "__main__":
    sys.exit(main())
