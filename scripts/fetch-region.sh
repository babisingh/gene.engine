#!/usr/bin/env bash
# Fetch one region from a remote indexed BAM over HTTPS range requests.
#
# No bulk download: the 306 GB of HG002 stays on S3 and only the requested region
# crosses the wire. The index is cached locally — without that, samtools re-fetches
# 47 MB per query and a lookup takes ~55 s instead of ~5 s.
#
#   ./scripts/fetch-region.sh chr17:7668402-7687550          # count reads
#   ./scripts/fetch-region.sh chr17:7668402-7687550 out.bam  # write a slice
#
set -euo pipefail
cd "$(dirname "$0")/.."

FLOWCELL="${FLOWCELL:-PAW70337}"
BASE="https://ont-open-data.s3.amazonaws.com/giab_2025.01/basecalling/sup/HG002/${FLOWCELL}/calls.sorted.bam"
IDX="data/hg002/index/${FLOWCELL}.bam.bai"
SAMTOOLS=".env/bin/samtools"

REGION="${1:?usage: fetch-region.sh <region> [output.bam]}"
OUT="${2:-}"

if [ ! -f "$IDX" ]; then
  echo ">> caching index for ${FLOWCELL} (~47 MB, once)" >&2
  mkdir -p "$(dirname "$IDX")"
  curl -fsSL -o "$IDX" "${BASE}.bai"
fi

if [ -n "$OUT" ]; then
  "$SAMTOOLS" view -X -b -o "$OUT" "$BASE" "$IDX" "$REGION"
  "$SAMTOOLS" index "$OUT"
  echo "wrote $OUT ($("$SAMTOOLS" view -c "$OUT") reads)"
else
  "$SAMTOOLS" view -c -X "$BASE" "$IDX" "$REGION"
fi
