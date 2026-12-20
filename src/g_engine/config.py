"""Paths and data sources.

Everything the engine reads is declared here so that provenance — which BAM, which
reference, which basecaller — can be reported with any answer. See spec §7.
"""

from __future__ import annotations

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
ANNOTATION = DATA / "annotation"
INDEX_CACHE = DATA / "hg002" / "index"

# Development sample: GIAB HG002, ONT open data, SUP basecalling.
# Published GRCh38-aligned; T2T realignment is Phase 3 (decisions.md D-002).
ONT_OPEN_DATA = "https://ont-open-data.s3.amazonaws.com/giab_2025.01/basecalling/sup"

FLOWCELLS = {
    "PAW70337": f"{ONT_OPEN_DATA}/HG002/PAW70337/calls.sorted.bam",
    "PAW71238": f"{ONT_OPEN_DATA}/HG002/PAW71238/calls.sorted.bam",
}

DEFAULT_FLOWCELL = os.environ.get("G_ENGINE_FLOWCELL", "PAW70337")

# A local BAM overrides the remote one entirely — the engine must not care which
# it is talking to. Set G_ENGINE_BAM to a path to work offline.
LOCAL_BAM = os.environ.get("G_ENGINE_BAM")

REFERENCE = "GRCh38"

# Reported with every answer so a result can be reproduced or invalidated later.
MANIFEST = {
    "sample": "HG002",
    "reference": REFERENCE,
    "basecall_model": "dna_r10.4.1_e8.2_400bps_sup@v5.0.0",
    "modbase_model": "dna_r10.4.1_e8.2_400bps_sup@v5.0.0_5mC_5hmC@v2.0.1",
    "source": "s3://ont-open-data/giab_2025.01",
}

# Modification codes as they appear in SAM MM tags.
MOD_NAMES = {"m": "5mC", "h": "5hmC", "f": "5fC", "c": "5caC", "a": "6mA"}

# Guard rails. A region larger than this is refused rather than silently sampled —
# an engine that quietly truncates is worse than one that says no (principle 5).
MAX_REGION_BP = 5_000_000
MAX_READS = 20_000

# Genome-wide depth for this sample. Should be measured once at ingest; this value
# is the mean across the control regions below.
EXPECTED_DEPTH = 53.0

# Mappability thresholds, calibrated 2026-12-21 against measured control regions
# rather than guessed. Measurements (HG002, PAW70337):
#
#   gene      expectation        mapq0    clip     cv     depth
#   TP53      easy              0.0000   0.0202   0.067    52.9
#   HBB       easy              0.0000   0.0210   0.036    52.5
#   ACTB      easy              0.0000   0.0249   0.032    55.8
#   SMN1      paralog           0.0886   0.0651   0.404    31.8
#   HLA-DRB1  hypervariable     0.0000   0.2331   0.318    53.2
#   PMS2      pseudogene        0.0000   0.0282   0.070    56.5
#   NBPF1     segmental dup     0.0042   0.0279   0.196   132.2
#
# Note the baseline for an easy region is literally 0% MAPQ 0, so any appreciable
# value is abnormal. HLA-DRB1 is caught by clipping alone (reads genuinely differ
# from the reference) and NBPF1 by excess depth (collapsed repeats), which is why
# both signals are needed — neither MAPQ nor evenness alone would catch both.
MAPPABILITY_THRESHOLDS = {
    "mapq0_caution": 0.01,
    "mapq0_strong": 0.05,
    "clip_caution": 0.05,
    "clip_strong": 0.15,
    "cv_caution": 0.15,
    "cv_strong": 0.35,
    "supp_caution": 0.10,
    "supp_strong": 0.25,
    "depth_excess_caution": 1.5,
    "depth_excess_strong": 2.0,
    "depth_low_caution": 0.6,
    "depth_low_strong": 0.4,
}
