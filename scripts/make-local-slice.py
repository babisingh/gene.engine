#!/usr/bin/env python
"""Build a local BAM slice for offline development (step 1.4).

Remote range requests made this optional, so it stayed open: the engine reads a
306 GB BAM over HTTPS and never needed a local copy. What a local slice buys is
development and testing with no network at all, and a realistic stand-in for
the ark.bio device, where the BAM is on the key rather than in S3.

**A slice is dangerous in a way the full BAM is not.** Ask the full BAM about a
region with no coverage and the answer is "no coverage", which is true. Ask a
slice about a region it does not contain and the answer is also "no coverage" —
and that is a lie, told confidently, with a depth of 0.0 and a verdict to match.
This project has already shipped two numbers that were artefacts of scope; a
slice is a scope artefact generator.

So this writes a sidecar manifest next to the BAM listing exactly which
intervals it holds, and `bam.py` refuses a locus outside them instead of
returning an empty pileup. The slice knows what it is.

    # the regions every eval suite touches, ~11 Mb, enough to run the tests offline
    .env/bin/python scripts/make-local-slice.py --eval-loci --out data/hg002/slice.bam

    # a whole chromosome, the conventional GIAB benchmark target
    .env/bin/python scripts/make-local-slice.py --chrom chr20 --out data/hg002/chr20.bam

    # then
    export G_ENGINE_BAM=$PWD/data/hg002/slice.bam
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from g_engine import annotation, config  # noqa: E402

SAMTOOLS = str(ROOT / ".env" / "bin" / "samtools")
PAD = 25_000  # so a tool that widens a locus still finds reads at the edges
MERGE_GAP = 50_000


def eval_regions() -> list[tuple[str, int, int]]:
    """Every locus the eval suites touch, resolved and merged.

    Read out of the question set and the suites themselves rather than kept as
    a second list, because a hand-maintained copy would drift and the drift
    would show up as a region the offline tests silently cannot reach.
    """
    text = (ROOT / "evals" / "questions" / "phase1.yaml").read_text()
    for p in sorted((ROOT / "evals").glob("run_*.py")):
        text += p.read_text()

    out: list[tuple[str, int, int]] = []
    for chrom, start, end in re.findall(r"\b(chr[\dXYM]+):([\d,]+)-([\d,]+)", text):
        out.append((chrom, int(start.replace(",", "")), int(end.replace(",", ""))))

    for symbol in sorted(set(re.findall(r"\b[A-Z][A-Z0-9]{1,9}(?:-[A-Z0-9]+)?\b", text))):
        try:
            for rec in annotation.loci_for(symbol):
                out.append((rec["chrom"], rec["start"], rec["end"]))
        except Exception:  # noqa: BLE001 — not a gene symbol; most matches are not
            continue
    return out


def merge(regions, lengths: dict[str, int]) -> list[tuple[str, int, int]]:
    """Clamp to the contig, then merge.

    Clamping has to happen first. The eval set deliberately contains
    coordinates past the end of a contig — that is what the boundary questions
    test — so a naive pass produces a region whose end is below its start and
    samtools rejects the whole BED.
    """
    by_chrom: dict[str, list[list[int]]] = {}
    dropped, past_end = [], []
    for chrom, start, end in regions:
        length = lengths.get(chrom)
        if length is None:
            dropped.append(chrom)
            continue
        lo = max(1, start - PAD)
        hi = min(end + PAD, length)
        if lo > length or hi < lo:
            past_end.append(f"{chrom}:{start}-{end}")
            continue
        by_chrom.setdefault(chrom, []).append([lo, hi])
    if dropped:
        print(f"  skipped {len(set(dropped))} name(s) absent from the BAM header: "
              f"{sorted(set(dropped))}")
    if past_end:
        print(f"  skipped {len(past_end)} region(s) past the end of their contig "
              f"(the boundary questions use these deliberately): "
              f"{sorted(set(past_end))[:4]}")
    merged: list[tuple[str, int, int]] = []
    for chrom in sorted(by_chrom):
        for lo, hi in sorted(by_chrom[chrom]):
            if merged and merged[-1][0] == chrom and lo <= merged[-1][2] + MERGE_GAP:
                merged[-1] = (chrom, merged[-1][1], max(merged[-1][2], hi))
            else:
                merged.append((chrom, lo, hi))
    return merged


def contig_lengths(source: str) -> dict[str, int]:
    out = subprocess.run([SAMTOOLS, "view", "-H", source],
                         capture_output=True, text=True, check=True).stdout
    lengths = {}
    for line in out.splitlines():
        if line.startswith("@SQ"):
            name = length = None
            for field in line.split("\t"):
                if field.startswith("SN:"):
                    name = field[3:]
                elif field.startswith("LN:"):
                    length = int(field[3:])
            if name and length:
                lengths[name] = length
    return lengths


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--eval-loci", action="store_true",
                    help="every region the eval suites touch")
    ap.add_argument("--chrom", action="append", default=[],
                    help="a whole contig; repeatable")
    ap.add_argument("--flowcell", default=config.DEFAULT_FLOWCELL)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    source = config.FLOWCELLS[args.flowcell]
    out = Path(args.out)
    if out.exists() and not args.force:
        print(f"{out} exists; --force to rebuild")
        return 0
    out.parent.mkdir(parents=True, exist_ok=True)

    print(f"source   {source}")
    print("reading the header for contig lengths...")
    lengths = contig_lengths(source)
    print(f"  {len(lengths)} contigs in the header")

    regions: list[tuple[str, int, int]] = []
    if args.eval_loci:
        regions += eval_regions()
    for chrom in args.chrom:
        if chrom not in lengths:
            print(f"no contig named {chrom!r} in the header")
            return 1
        regions.append((chrom, 1, lengths[chrom]))
    if not regions:
        print("nothing selected — pass --eval-loci or --chrom")
        return 1

    merged = merge(regions, lengths)
    span = sum(e - s + 1 for _, s, e in merged)
    print(f"  {len(merged)} merged region(s), {span/1e6:.2f} Mb of reference")

    bed = out.with_suffix(".regions.bed")
    bed.write_text("".join(f"{c}\t{s - 1}\t{e}\n" for c, s, e in merged))
    print(f"  regions -> {bed}")

    started = time.time()
    print("slicing (this is the slow part — one pass over the remote BAM)...")
    subprocess.run(
        [SAMTOOLS, "view", "-b", "-M", "-L", str(bed), "-o", str(out), source],
        check=True,
    )
    took = time.time() - started
    size = out.stat().st_size
    print(f"  {size/1e9:.2f} GB in {took/60:.1f} min")

    print("indexing...")
    subprocess.run([SAMTOOLS, "index", str(out)], check=True)

    counted = subprocess.run([SAMTOOLS, "view", "-c", str(out)],
                             capture_output=True, text=True, check=True).stdout.strip()

    manifest = {
        "kind": "slice",
        "built_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "built_from": source,
        "flowcell": args.flowcell,
        "reference": config.REFERENCE,
        "reads": int(counted),
        "bytes": size,
        "pad_bp": PAD,
        "selection": {"eval_loci": args.eval_loci, "chroms": args.chrom},
        "regions": [{"chrom": c, "start": s, "end": e} for c, s, e in merged],
        "span_bp": span,
        "warning": (
            "This BAM holds only the regions listed here. A query outside them "
            "returns no reads, which is indistinguishable from a real coverage "
            "desert, so the engine refuses those loci rather than answering "
            "0.0x. Do not delete this file and keep it beside the BAM."
        ),
    }
    side = Path(str(out) + ".slice.json")
    side.write_text(json.dumps(manifest, indent=2))
    print(f"  manifest -> {side}")
    print(f"  {int(counted):,} reads")
    print(f"\nexport G_ENGINE_BAM={out.resolve()}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
