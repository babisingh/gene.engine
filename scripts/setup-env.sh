#!/usr/bin/env bash
# Project-local bioinformatics toolchain. Touches nothing outside this folder.
set -euo pipefail
cd "$(dirname "$0")/.."
ROOT="$PWD"
export MAMBA_ROOT_PREFIX="$ROOT/.micromamba"

if [ ! -x "$ROOT/bin/micromamba" ]; then
  echo ">> fetching micromamba"
  mkdir -p "$ROOT/bin"
  ARCH="osx-arm64"; [ "$(uname -m)" = "x86_64" ] && ARCH="osx-64"
  curl -Ls "https://micro.mamba.pm/api/micromamba/${ARCH}/latest" \
    | tar -xvj -C "$ROOT" bin/micromamba
fi

MM="$ROOT/bin/micromamba"
echo ">> creating env"
"$MM" create -y -p "$ROOT/.env" -c conda-forge -c bioconda \
  python=3.11 samtools=1.21 htslib=1.21 bcftools=1.21 minimap2 pysam \
  numpy pandas pyarrow duckdb

echo ">> versions"
"$ROOT/.env/bin/samtools" --version | head -2
"$ROOT/.env/bin/minimap2" --version
"$ROOT/.env/bin/python" -c "import pysam; print('pysam', pysam.__version__)"
echo ">> done"
