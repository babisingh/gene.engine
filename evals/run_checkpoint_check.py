"""Regression guards for the six findings of checkpoint 1.6.

Every one of these passed a 55-question eval set before it was caught, so each
is pinned here against the reads rather than against expectations.

Run:  PYTHONPATH=src .env/bin/python evals/run_checkpoint_check.py
"""

from __future__ import annotations

import sys

from g_engine import annotation, tools
from g_engine.bam import RegionError

CHECKS: list[tuple[str, object, object]] = []


def check(name, got, expected):
    CHECKS.append((name, got, expected))


def main() -> int:
    # --- 1. phase_region does not sample heterozygous sites -----------------
    # 238 kb from chr6:31,121,818 has 2,088 candidate sites at the engine's own
    # thresholds. The old cap of 200 reported exactly 190 of them (step 11) and
    # called the whole span one block.
    ph = tools.phase_region("chr6:31121818-31359818")
    check("het sites are not subsampled", ph["heterozygous_sites"], 2088)
    check("the count is stated to be complete",
          ph.get("heterozygous_sites_are"),
          "every candidate site found, not a sample")
    check("the span is not one block", ph["n_blocks"] > 1, True)
    check("no block spans the whole query",
          ph["largest_block_bp"] < 238000, True)
    # Narrow windows agreed with an independent pileup before the fix and must
    # keep agreeing: this is what rules out a method difference.
    for span, n in ((10000, 51), (24000, 91)):
        p = tools.phase_region(f"chr6:31121818-{31121818 + span}")
        check(f"het count at {span:,} bp", p["heterozygous_sites"], n)

    # --- 2. ASM stays inside the block it claims ----------------------------
    gnas = "chr20:58839748-58911192"
    a = tools.allele_specific_methylation(gnas, max_sites=100000)
    b0, b1 = a["block"]["start"], a["block"]["end"]
    check("ASM reports which block it analysed",
          a["analysed_locus"], f"chr20:{b0}-{b1}")
    check("ASM analysed a block, not the query",
          a["analysed_locus"] != a["requested_locus"], True)
    check("no site lies outside the block",
          sum(1 for s in a["sites"] if not b0 <= s["pos"] <= b1), 0)
    # The headline figure this fix corrects: 0.442 pooled, 0.047 in-block.
    # Pinned exactly, not as an inequality, because the tool quotes this figure
    # and the TP53 control below back to the model in its own docstring and in
    # how_to_read. Prose that states a measurement has to be held to it: the
    # docstring drifted to 5.6% and how_to_read still carried the pre-fix
    # control of 0.04, which is the yardstick it tells the reader to judge by.
    asm = a["allele_specific_methylation"]
    check("GNAS in-block comparable sites", asm["comparable_sites"], 234)
    check("GNAS in-block sites differing over 50 pts",
          asm["sites_differing_over_50pct"], 11)
    check("GNAS in-block differing fraction is not the pooled artefact",
          asm["fraction_of_sites_differing_over_50pct"], 0.047)

    tp53 = tools.allele_specific_methylation(
        annotation.lookup("TP53")[0].compact, max_sites=1)
    t = tp53["allele_specific_methylation"]
    check("TP53 control comparable sites", t["comparable_sites"], 120)
    check("TP53 control differing fraction, as how_to_read quotes it",
          t["fraction_of_sites_differing_over_50pct"], 0.025)
    check("how_to_read quotes the measured control",
          "0.025" in tp53["how_to_read"], True)

    # --- 3. a cytosine modified on half the reads is not reported as zero ---
    # chr20:58,891,647 and five neighbours read 5mC 0.000 and 5hmC 0.000 while
    # ~49% of covering molecules carry a modified C.
    prof = tools.methylation_profile("chr20:58891500-58891900", context="CpG",
                                     min_depth=5)
    rows = {(r["pos"], r["mod"]): r["fraction"] for r in prof["sites"]}
    for pos, want in ((58891647, 0.49), (58891708, 0.521), (58891720, 0.429)):
        check(f"{pos} 5mC alone", rows.get((pos, "5mC")), 0.0)
        check(f"{pos} 5hmC alone", rows.get((pos, "5hmC")), 0.0)
        check(f"{pos} combined", rows.get((pos, tools.MOD_ANY_C)), want)

    # --- 4. the verdict reads reference context and not depth ripple --------
    brca1 = tools.mappability(annotation.lookup("BRCA1")[0].compact)
    check("BRCA1 is trustworthy", brca1["trustworthy"], True)
    check("BRCA1's uneven depth is reported", brca1["coverage_cv"] > 0.15, True)
    check("evenness is not scored",
          brca1["coverage_evenness"]["scored_into_verdict"], False)
    cyp = tools.mappability("chr22:42126499-42132375")
    check("CYP2D6 is not reliable", cyp["verdict"], "caution")
    check("CYP2D6's paralogue is the reason",
          any(f["metric"] == "reference_paralogue" for f in cyp["flags"]), True)
    # ACTB's pseudogene is 94.2% identical — resolvable, so it must not flag.
    actb = tools.mappability(annotation.lookup("ACTB")[0].compact)
    check("a 94% paralogue does not flag", actb["verdict"], "reliable")

    # --- 5. a symbol at two loci is refused, not guessed --------------------
    for sym in ("SMN1", "SMN2"):
        try:
            annotation.lookup(sym)
            check(f"{sym} is refused", "resolved", "refused")
        except RegionError as exc:
            check(f"{sym} is refused", "refused", "refused")
            check(f"{sym} names both loci",
                  "70049523" in str(exc) and "70924941" in str(exc), True)
    check("single-locus symbols still resolve",
          annotation.lookup("TP53")[0].compact, "chr17:7668402-7687550")

    # --- 6. no confident false cause on chrM --------------------------------
    m = tools.mappability("chrM:1-16569")
    text = " ".join(m.get("reference_may_account_for") or [])
    note = " ".join(m.get("cannot_distinguish") or [])
    check("chrM mentions the organelle note", "mitochondrial" in note, True)
    check("chrM does not claim collapsed copies",
          "copies collapsed" in text or "those copies collapsed" in text, False)
    check("chrM explains the NUMT direction", "NUMT" in text, True)

    width = max(len(n) for n, _, _ in CHECKS)
    passed = 0
    for name, got, expected in CHECKS:
        ok = got == expected
        passed += ok
        print(f"  {'PASS' if ok else 'FAIL'}  {name:<{width}}  "
              f"got={got!r}" + ("" if ok else f" expected={expected!r}"))
    print(f"\n{passed}/{len(CHECKS)} as expected")
    return 0 if passed == len(CHECKS) else 1


if __name__ == "__main__":
    sys.exit(main())
