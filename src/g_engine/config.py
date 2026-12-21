"""Paths and data sources.

Everything the engine reads is declared here so that provenance — which BAM, which
reference, which basecaller — can be reported with any answer. See spec §7.
"""

from __future__ import annotations

import json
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


def _load_slice() -> dict | None:
    """What a local BAM declares it holds, if it is a slice (step 1.4).

    A slice is the one source that can lie by omission. Ask the full BAM about
    a barren region and "no coverage" is true; ask a slice about a region it
    does not contain and "no coverage" is false, delivered with a depth of 0.0
    and a verdict to match. `scripts/make-local-slice.py` writes this sidecar
    so `bam.py` can refuse those loci instead of answering them. A local BAM
    with no sidecar is taken to be whole.
    """
    if not LOCAL_BAM:
        return None
    side = Path(str(LOCAL_BAM) + ".slice.json")
    if not side.exists():
        return None
    try:
        data = json.loads(side.read_text())
    except (OSError, json.JSONDecodeError):
        return None
    return data if data.get("regions") else None


SLICE = _load_slice()


def published_source(actual: str) -> str:
    """The data source as it may appear in a payload that leaves the device.

    `_manifest.source` is stamped on every tool result and classed `public`,
    so whatever it holds crosses the gateway. For the remote BAM that is a
    published URL and exactly what provenance wants. For a local BAM it is a
    filesystem path, which on this machine reads
    /Users/<account>/..., and an account name is not something a payload
    should carry off the device just because provenance is a good idea.

    A slice can do better than withholding: it records the published BAM it
    was cut from, so the answer stays reproducible without naming the disk.
    """
    if not LOCAL_BAM:
        return actual
    if SLICE and SLICE.get("built_from"):
        return f"{SLICE['built_from']} (local slice)"
    return "local BAM (path withheld — it would carry the account name)"


def data_source() -> dict:
    """What the engine is reading, in terms that are safe to publish.

    Deliberately not the path and not the region list.

    The path of a local BAM contains the person's home directory and therefore
    their account name, and the manifest is classed `public` — it is the one
    payload designed to travel. And the *regions a slice holds* are the
    regions its owner chose to fetch, which is the disclosure D-011 refused
    (sending loci to a third party leaks which regions a person is examining)
    and D-015 applied to the annotation tracks. A published slice manifest
    would make that disclosure in one payload.

    What does go out is the kind, and for a slice its size — because a reader
    has to know an answer came from 11 Mb of reference rather than from the
    genome, or they will read a refusal as a finding.
    """
    if not LOCAL_BAM:
        return {
            "kind": "remote",
            "note": ("reads are fetched from the published BAM over HTTPS "
                     "range requests; nothing is stored locally but the index"),
        }
    if not SLICE:
        return {
            "kind": "local_whole",
            "note": "reads come from a local BAM taken to hold the whole genome",
        }
    return {
        "kind": "local_slice",
        "regions_held": len(SLICE["regions"]),
        "span_bp": SLICE.get("span_bp"),
        "note": (
            "reads come from a local SLICE of the BAM, not the whole genome. "
            "A locus the slice does not hold is refused rather than answered, "
            "because a slice returns no reads for what it lacks and that is "
            "indistinguishable from a real coverage desert. Which regions it "
            "holds is not reported here: that list is the set of regions its "
            "owner chose to fetch, and the manifest is a public payload."
        ),
    }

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
# rather than guessed, then re-measured after the MAPQ fix. Measurements
# (HG002, PAW70337) — note the two right-hand columns:
#
#   region            expectation      MAPQ=0   MAPQ<10    clip     cv    depth
#   TP53              easy             0.0000   0.0000   0.0202  0.067    52.9
#   HBB               easy             0.0000   0.0000   0.0210  0.036    52.5
#   ACTB              easy             0.0000   0.0000   0.0249  0.032    55.8
#   PMS2              pseudogene       0.0000   0.0654   0.0282  0.070    56.5
#   HLA-DRB1          hypervariable    0.0000   0.0168   0.2331  0.318    53.2
#   NBPF1             segmental dup    0.0042   0.0463   0.0279  0.196   132.2
#   SMN1              paralog          0.0886   0.4177   0.0651  0.404    31.8
#   alpha-sat chr1    satellite        0.0000   0.9844   0.5460  0.175     ~47
#   H19               low coverage     0.0000   1.0000   -       0.542     5.1
#
# The MAPQ=0 column is why the original metric was wrong. Alpha-satellite chr1
# and H19 have *no* reads at MAPQ 0 at all, yet 98% and 100% of their reads sit
# below MAPQ 10: minimap2 gives 1-3 to a read with a near-tied secondary
# alignment, not 0. The old gate reported 0.0% placement trouble in the most
# degenerate sequence in the genome and would have called it reliable had its
# clipping been normal. The gate is now MAPQ < 10.
#
# Threshold placement: the three unambiguous easy regions measure exactly
# 0.0000. PMS2 has a known pseudogene and is still resolved by long reads at
# 0.0654. Everything genuinely unresolvable measures 0.42 or more. So the
# boundary between "resolvable despite a paralog" and "not resolvable" lies in
# the measured gap 0.0654 -> 0.4177, and the thresholds sit inside it.
#
# HLA-DRB1 is caught by clipping alone (reads genuinely differ from the
# reference) and NBPF1 by excess depth (collapsed repeats), which is why all
# the signals are needed — no single one catches every case.
MAPPABILITY_THRESHOLDS = {
    "mapq_lt10_caution": 0.08,
    "mapq_lt10_strong": 0.25,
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
    # Reference paralogy. A duplicated region only defeats long reads when the
    # copies are near-identical; below that a 23 kb read carries enough
    # distinguishing differences to place itself. Measured max identity to the
    # closest partner, HG002 PAW70337, GRCh38:
    #
    #   HLA-DRB1  0.9019   BRCA1  0.9236 (only 10% covered)   ACTB  0.9423
    #   CYP2D6    0.9699   NBPF1  0.9850                      PMS2  0.9919
    #   SMN1      0.9987   H19    0.9988
    #
    # The gap between ACTB's processed pseudogene (0.9423, resolvable — ACTB
    # measures 0.0000 of reads below MAPQ 10) and CYP2D7 (0.9699, the entire
    # difficulty of CYP2D6 genotyping) is where the line belongs.
    "paralogue_fraction": 0.5,
    "paralogue_fraction_strong": 0.9,
    "paralogue_identity_caution": 0.96,
    "paralogue_identity_strong": 0.995,
}

# Policy gateway (spec §8). The log is deliberately inside data/, which is
# gitignored: it records which regions of their own genome this person looked
# at, which is sensitive even though no sequence appears in it.
GATEWAY_LOG = DATA / "gateway" / "egress.jsonl"
GATEWAY_KEY = DATA / "gateway" / "device.key"
SIGNING_KEY = DATA / "gateway" / "signing.key"
SIGNING_PUB = DATA / "gateway" / "signing.pub"
