#!/usr/bin/env bash
# Build local reference-composition tracks for GRCh38 from UCSC.
#
# These describe the *reference*, not the person: assembly gaps, centromere
# models, and segmental duplications. They are what lets the engine tell a
# homozygous deletion from a run of N in GRCh38 — see docs/decisions.md D-015.
#
# Downloaded once and kept locally, deliberately. A per-query reference API
# would leak which regions this person is examining, which is close to leaking
# what they are worried about (D-011).
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p data/annotation
BASE="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database"

if [ -f data/annotation/gaps.tsv ] \
   && [ -f data/annotation/centromeres.tsv ] \
   && [ -f data/annotation/segdups.tsv ]; then
  echo ">> reference tracks already present"; exit 0
fi

for t in gap centromeres genomicSuperDups; do
  echo ">> downloading $t (hg38)"
  curl -fsSL "$BASE/${t}.txt.gz" -o "data/annotation/${t}.txt.gz"
done

echo ">> building tracks"
.env/bin/python - <<'PY'
import csv, gzip, re
from pathlib import Path

OUT = Path("data/annotation")
PRIMARY = re.compile(r"^chr(\d{1,2}|X|Y|M)$")


def rows(name, cols):
    with gzip.open(OUT / f"{name}.txt.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            yield [f[i] for i in cols]


def write(path, header, data):
    with open(OUT / path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(header)
        w.writerows(data)
    print(f"  wrote {path}: {len(data)} rows")


# gap: bin chrom chromStart chromEnd ix n size type bridge
gaps = sorted(
    (c, int(s), int(e), t, b)
    for c, s, e, t, b in rows("gap", [1, 2, 3, 7, 8])
    if PRIMARY.match(c)
)
write("gaps.tsv", ["chrom", "start", "end", "type", "bridge"], gaps)

# centromeres: bin chrom chromStart chromEnd name
cents = sorted(
    (c, int(s), int(e), n)
    for c, s, e, n in rows("centromeres", [1, 2, 3, 4])
    if PRIMARY.match(c)
)
write("centromeres.tsv", ["chrom", "start", "end", "model"], cents)

# genomicSuperDups: ... chromStart(2) chromEnd(3) otherChrom(7) otherStart(8)
# otherEnd(9) fracMatch(26). Self-alignments of the assembly, so each record
# names the paralogue the aligner has to choose between.
sd = sorted(
    (c, int(s), int(e), oc, int(os_), int(oe), round(float(fm), 4))
    for c, s, e, oc, os_, oe, fm in rows(
        "genomicSuperDups", [1, 2, 3, 7, 8, 9, 26]
    )
    if PRIMARY.match(c)
)
write(
    "segdups.tsv",
    ["chrom", "start", "end", "other_chrom", "other_start", "other_end", "frac_match"],
    sd,
)
PY

rm -f data/annotation/gap.txt.gz data/annotation/centromeres.txt.gz \
      data/annotation/genomicSuperDups.txt.gz
echo ">> done"
