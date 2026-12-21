#!/usr/bin/env bash
# Build a gene coordinate table for GRCh38 from UCSC refGene.
#
# One row per (symbol, distinct locus) on a primary contig. Transcripts that
# overlap are merged into one locus; a symbol whose transcripts land in two
# separate places gets two rows, and annotation.lookup() then refuses rather
# than picking one.
#
# This is not a corner case. refGene maps 743 of 28,278 symbols (2.6%) to more
# than one primary locus, and they are exactly the symbols where guessing hurts:
# SMN1/SMN2, the AMY1 amylase cluster, ARL17A/B across the 17q21.31 inversion,
# and the pseudoautosomal genes that sit on chrX and chrY at once. Taking the
# longest transcript resolved SMN2 to SMN1's locus — the two differ by 2 bp of
# transcript length and about 1 Mb of position.
set -euo pipefail
cd "$(dirname "$0")/.."
OUT=data/annotation/genes.tsv
mkdir -p data/annotation
if [ -f "$OUT" ] && [ "${1:-}" != "--force" ]; then
  echo ">> $OUT exists (pass --force to rebuild)"; exit 0
fi
echo ">> downloading refGene (hg38)"
curl -fsSL "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/refGene.txt.gz" \
  -o data/annotation/refGene.txt.gz
echo ">> building $OUT"
.env/bin/python - <<'PY'
import gzip, csv, re, collections

PRIMARY = re.compile(r"chr(\d{1,2}|X|Y|M)")
tx = collections.defaultdict(list)
with gzip.open("data/annotation/refGene.txt.gz", "rt") as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        # bin name chrom strand txStart txEnd cdsStart cdsEnd exonCount ... name2
        chrom, strand, start, end, sym = f[2], f[3], int(f[4]), int(f[5]), f[12]
        if not PRIMARY.fullmatch(chrom):
            continue
        tx[sym].append((chrom, start, end, strand))

rows, multi = [], 0
for sym in sorted(tx):
    loci: list[list] = []
    for chrom, start, end, strand in sorted(tx[sym]):
        for L in loci:
            if L[0] == chrom and start < L[2] and end > L[1]:
                L[1], L[2] = min(L[1], start), max(L[2], end)
                break
        else:
            loci.append([chrom, start, end, strand])
    if len(loci) > 1:
        multi += 1
    for chrom, start, end, strand in loci:
        rows.append((sym, chrom, start, end, strand, len(loci)))

with open("data/annotation/genes.tsv", "w", newline="") as out:
    w = csv.writer(out, delimiter="\t")
    w.writerow(["symbol", "chrom", "start", "end", "strand", "n_loci"])
    w.writerows(rows)
print(f"wrote {len(rows)} rows for {len(tx)} symbols; "
      f"{multi} symbols map to more than one locus")
PY
rm -f data/annotation/refGene.txt.gz
