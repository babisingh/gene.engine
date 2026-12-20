#!/usr/bin/env bash
# Build a gene coordinate table for GRCh38 from UCSC refGene.
# One row per gene symbol, taking the longest transcript on a primary contig.
set -euo pipefail
cd "$(dirname "$0")/.."
OUT=data/annotation/genes.tsv
mkdir -p data/annotation
if [ -f "$OUT" ]; then echo ">> $OUT exists"; exit 0; fi
echo ">> downloading refGene (hg38)"
curl -fsSL "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/refGene.txt.gz" \
  -o data/annotation/refGene.txt.gz
echo ">> building $OUT"
.env/bin/python - <<'PY'
import gzip, csv, re
best = {}
with gzip.open("data/annotation/refGene.txt.gz", "rt") as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        # bin name chrom strand txStart txEnd cdsStart cdsEnd exonCount ... name2
        chrom, strand, start, end, sym = f[2], f[3], int(f[4]), int(f[5]), f[12]
        if not re.fullmatch(r"chr(\d{1,2}|X|Y|M)", chrom):
            continue
        span = end - start
        cur = best.get(sym)
        if cur is None or span > cur[3] - cur[2]:
            best[sym] = (sym, chrom, start, end, strand)
with open("data/annotation/genes.tsv", "w", newline="") as out:
    w = csv.writer(out, delimiter="\t")
    w.writerow(["symbol", "chrom", "start", "end", "strand"])
    for sym in sorted(best):
        w.writerow(best[sym])
print(f"wrote {len(best)} genes")
PY
rm -f data/annotation/refGene.txt.gz
