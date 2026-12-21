"""Local slice regression suite (step 1.4).

A slice is the one data source in this engine that can lie by omission. The
full BAM, asked about a barren region, says "no coverage" and is right. A
slice, asked about a region it does not hold, says the same thing and is
wrong — with a depth of 0.0, a mappability verdict to match, and nothing in
the payload to tell the two apart.

That is the shape of both artefacts this project has already had to withdraw,
so the guard is tested before it is trusted: every case below either refuses a
locus the slice does not hold, or confirms the guard stays out of the way when
there is no slice at all.

Offline and free — `_check_slice` is a pure function of a locus and the
manifest, so none of this touches the BAM.

Run:  PYTHONPATH=src .env/bin/python evals/run_slice_check.py
"""

from __future__ import annotations

import json
import sys
import tempfile
from pathlib import Path

from g_engine import config
from g_engine.bam import Locus, RegionError, _check_slice

CHECKS: list[tuple[str, object, object]] = []


def check(name, got, expected):
    CHECKS.append((name, got, expected))


def refusal_for(locus: Locus) -> str | None:
    try:
        _check_slice(locus)
        return None
    except RegionError as exc:
        return str(exc)


def main() -> int:
    original = config.SLICE
    try:
        # A slice holding TP53 and HBB and nothing else.
        config.SLICE = {
            "kind": "slice",
            "regions": [
                {"chrom": "chr17", "start": 7_643_401, "end": 7_712_550},
                {"chrom": "chr11", "start": 5_200_463, "end": 5_252_071},
                {"chrom": "chr11", "start": 2_583_327, "end": 2_730_000},
            ],
        }

        # --- inside the slice: silence ---------------------------------
        check("a locus inside a held region is allowed",
              refusal_for(Locus("chr17", 7_668_402, 7_687_550)), None)
        check("a locus exactly filling a held region is allowed",
              refusal_for(Locus("chr17", 7_643_401, 7_712_550)), None)
        check("a single base inside is allowed",
              refusal_for(Locus("chr11", 5_227_002, 5_227_002)), None)
        check("the second region on a contig is found too",
              refusal_for(Locus("chr11", 2_600_000, 2_700_000)), None)

        # --- outside: refused ------------------------------------------
        for name, locus in (
            ("a contig the slice does not touch", Locus("chr1", 100, 200)),
            ("a gap between two held regions", Locus("chr11", 3_000_000, 3_001_000)),
            ("just past the end of a held region", Locus("chr17", 7_712_551, 7_713_000)),
            ("just before the start of a held region", Locus("chr17", 7_643_000, 7_643_400)),
        ):
            check(f"refused: {name}", refusal_for(locus) is not None, True)

        # Partial overlap is the subtle one. It returns *some* reads, so
        # nothing looks broken — the figures are simply averaged over
        # reference that was never fetched.
        partial = refusal_for(Locus("chr17", 7_700_000, 7_800_000))
        check("a region that only partly overlaps is refused", partial is not None, True)
        check("the refusal explains the partial case rather than the absent one",
              "overlaps the slice but is not inside it" in (partial or ""), True)
        check("a region straddling the start of a held region is refused",
              refusal_for(Locus("chr11", 5_100_000, 5_210_000)) is not None, True)

        # --- what the refusal says -------------------------------------
        msg = refusal_for(Locus("chr1", 100, 200)) or ""
        check("the refusal says this is a slice", "is a slice" in msg, True)
        check("the refusal says why it is not answered instead",
              "looks exactly like a real coverage desert" in msg, True)
        check("the refusal names a way out",
              all(w in msg for w in ("G_ENGINE_BAM", "make-local-slice.py")), True)
        held = refusal_for(Locus("chr11", 3_000_000, 3_001_000)) or ""
        check("the refusal lists what the contig does hold",
              "chr11:5,200,463-5,252,071" in held or "chr11:2,583,327-2,730,000" in held,
              True)
        check("a contig with nothing held says so",
              "nothing on this contig" in msg, True)

        # --- no slice: the guard must not exist ------------------------
        config.SLICE = None
        check("with no slice manifest nothing is refused",
              [refusal_for(l) for l in (Locus("chr1", 1, 1000),
                                        Locus("chr22", 10_000_000, 10_001_000),
                                        Locus("chrM", 1, 16_569))],
              [None, None, None])

        # A manifest with no regions is treated as absent rather than as a
        # slice holding nothing, which would refuse the entire genome.
        config.SLICE = {"kind": "slice", "regions": []}
        check("an empty region list does not refuse everything",
              refusal_for(Locus("chr17", 7_668_402, 7_687_550)), None)

        # --- the loader ------------------------------------------------
        with tempfile.TemporaryDirectory() as tmp:
            bam = Path(tmp) / "slice.bam"
            bam.write_bytes(b"not really a bam")
            side = Path(str(bam) + ".slice.json")

            config.LOCAL_BAM = str(bam)
            check("a local BAM with no sidecar is taken to be whole",
                  config._load_slice(), None)

            side.write_text(json.dumps({"regions": [
                {"chrom": "chr17", "start": 1, "end": 100}]}))
            loaded = config._load_slice()
            check("a sidecar beside the BAM is picked up",
                  (loaded or {}).get("regions"),
                  [{"chrom": "chr17", "start": 1, "end": 100}])

            side.write_text("{ this is not json")
            check("a corrupt sidecar is ignored rather than crashing the engine",
                  config._load_slice(), None)

            side.write_text(json.dumps({"regions": []}))
            check("a sidecar with no regions is treated as absent",
                  config._load_slice(), None)

            config.LOCAL_BAM = None
            check("no local BAM means no slice",
                  config._load_slice(), None)

        # --- what a payload may say about where the reads came from -----
        # `_manifest.source` is stamped on every tool result and classed
        # public, so it crosses the gateway. Pointing G_ENGINE_BAM at a local
        # file used to put /Users/<account>/... in all of them.
        remote_url = "https://ont-open-data.s3.amazonaws.com/x/calls.sorted.bam"
        config.LOCAL_BAM = None
        config.SLICE = None
        check("a remote BAM publishes its URL unchanged",
              config.published_source(remote_url), remote_url)

        config.LOCAL_BAM = "/Users/someone/data/whole.bam"
        check("a local BAM publishes no path",
              "/Users/" not in config.published_source(config.LOCAL_BAM), True)
        check("and says why it is withheld",
              "account name" in config.published_source(config.LOCAL_BAM), True)

        config.LOCAL_BAM = "/Users/someone/data/slice.bam"
        config.SLICE = {"regions": [{"chrom": "chr17", "start": 1, "end": 10}],
                        "built_from": remote_url}
        published = config.published_source(config.LOCAL_BAM)
        check("a slice publishes the BAM it was cut from, not the disk",
              (remote_url in published, "/Users/" not in published), (True, True))
        check("and says it is a slice, so a figure is not read as genome-wide",
              "local slice" in published, True)
        config.LOCAL_BAM = None
        config.SLICE = None

        # --- the real slice, if it has been built -----------------------
        built = config.DATA / "hg002" / "slice.bam"
        manifest_path = Path(str(built) + ".slice.json")
        if manifest_path.exists():
            m = json.loads(manifest_path.read_text())
            config.SLICE = m
            check("the built slice holds TP53",
                  refusal_for(Locus("chr17", 7_668_402, 7_687_550)), None)
            check("the built slice holds KCNQ1OT1 ICR2",
                  refusal_for(Locus("chr11", 2_698_000, 2_701_000)), None)
            check("the built slice refuses a region it was not asked for",
                  refusal_for(Locus("chr2", 1_000_000, 1_001_000)) is not None, True)
            check("the built slice records what it came from",
                  m["built_from"].endswith("calls.sorted.bam"), True)
            check("the built slice carries the warning",
                  "coverage desert" in m["warning"], True)
        else:
            print(f"  (slice not built yet at {built} — "
                  "its own checks are skipped)\n")
    finally:
        config.SLICE = original

    width = max(len(n) for n, _, _ in CHECKS)
    passed = 0
    for name, got, expected in CHECKS:
        ok = got == expected
        passed += ok
        print(f"  {'PASS' if ok else 'FAIL'}  {name:<{width}}  got={got!r}"
              + ("" if ok else f" expected={expected!r}"))
    print(f"\n{passed}/{len(CHECKS)} as expected")
    return 0 if passed == len(CHECKS) else 1


if __name__ == "__main__":
    sys.exit(main())
