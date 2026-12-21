"""The policy gateway: the only thing that decides what may leave the device.

Spec §8. "The single most important component, and the one that should be the
least clever."

The guarantee is structural, not perceptive. Nothing leaves unless a field of
that exact name is declared in `SCHEMAS` below with a privacy class at or under
`EGRESS_CEILING`. There is no code path that serialises a read, a sequence
string, a read name or a genotype outward — not because a classifier catches
one, but because no schema here has a slot for one. An undeclared field is
refused rather than stripped: silence is how the engine's other bugs survived
two reviews, and a developer who adds a field should have to say what it is.

Four layers, cheapest first, as the spec orders them:

1. **Schema allow-list** — structural and deterministic. The real guard.
2. **Pattern rules** — long ACGT runs, read-name UUIDs, control characters.
   A backstop that should *never* fire. If it does, layer 1 has a hole, so it
   refuses and records `pattern_backstop`, which is a bug report.
3. **Classifier backstop** — deferred to Phase 2 with the local model (step
   1.9). Declared here so its absence is visible rather than forgotten.
4. **Rate and volume caps** — a slow leak is still a leak.

Then the log: append-only, hash-chained, HMAC'd with a device-local key, and
readable by the person whose genome it is. `verify_log()` re-walks the chain.

What this is not, yet: the spec's three-plane split, where the gateway is a
separate networked process and the data plane has no socket at all. Today the
MCP server is a single process that Claude reaches over stdio, so this module
is the egress point inside it. That is weaker — a bug in the server could
bypass the module that a process boundary would have stopped — and it is
recorded as such in decisions.md rather than described as finished.
"""

from __future__ import annotations

import hashlib
import hmac
import json
import os
import re
import secrets
import threading
import time
from collections import deque

from . import config

PUBLIC = "public"
DERIVED = "derived"
IDENTIFYING = "identifying"

_ORDER = {PUBLIC: 0, DERIVED: 1, IDENTIFYING: 2}

# Nothing above this leaves, ever. `identifying` is not a thing the person can
# consent to send: consent does not create an outbound path (D-011, D-015).
EGRESS_CEILING = DERIVED

ANY = "*"  # schema key matching any field name

# Volume caps. The largest legitimate payload measured is a 216-site
# allele_specific_methylation at 29 KB; 500 sites would be about 70 KB.
MAX_PAYLOAD_BYTES = 256 * 1024
MAX_PAYLOADS_PER_MINUTE = 120
MAX_SESSION_BYTES = 64 * 1024 * 1024

# Layer 2. Each of these describes something that cannot legitimately appear in
# any declared field, so a hit means layer 1 was wrong.
PATTERNS = (
    (
        "sequence_run",
        re.compile(r"[ACGT]{20,}"),
        "a run of 20 or more unbroken ACGT characters — sequence",
    ),
    (
        "read_name",
        re.compile(
            r"\b[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\b",
            re.I,
        ),
        "a UUID in the shape of a nanopore read name",
    ),
    (
        "filesystem_path",
        re.compile(r"/(?:Users|home)/[^/\s\"]+", re.I),
        "a path under a home directory, which carries the account name of "
        "whoever is running the engine. Provenance is a good reason to name a "
        "data source and no reason at all to name a disk",
    ),
    (
        "control_characters",
        re.compile(r"[\x00-\x1f\x7f]"),
        "control characters, which no legitimate field contains and which can "
        "forge structure in whatever reads this downstream",
    ),
)

# Longest string any field may carry. Caps an echo of caller-supplied input.
MAX_STRING = 4000


class GatewayRefusal(Exception):
    """The payload does not leave. Carries no field values, only paths."""

    def __init__(self, reason: str, layer: str, detail: dict | None = None):
        super().__init__(reason)
        self.reason = reason
        self.layer = layer
        self.detail = detail or {}


# --------------------------------------------------------------------------
# The allow-list.
#
# A leaf is a privacy class. A dict is a nested object; the key "*" matches any
# field name, for maps keyed by data (modification name, haplotype). A
# single-element list is an array whose items match that schema.
#
# Classes are assigned by what the field *is*, not by what it is usually used
# for. A coordinate is public: GRCh38 is public knowledge. A depth or a
# methylation fraction at a coordinate is derived — a measurement of this
# person's reads, which cannot be reversed into their sequence. A read name, a
# base call, a genotype or a haplotype sequence would be identifying, and none
# appears below, which is the point.
# --------------------------------------------------------------------------

_ENVELOPE = {
    "_class": PUBLIC,
    "_manifest": {ANY: PUBLIC},
    # Every tool may refuse, and a refusal is a public answer.
    "refused": PUBLIC,
    "error": PUBLIC,
    "clamped": PUBLIC,
}

_MAPQ_HISTOGRAM = {ANY: DERIVED}

_MOD_SUMMARY = {
    ANY: {
        "sites": DERIVED,
        "mean_fraction": DERIVED,
        "median_fraction": DERIVED,
        "sites_above_50pct": DERIVED,
    }
}

_PHASE_BLOCK = {
    "start": PUBLIC,
    "end": PUBLIC,
    "span": PUBLIC,
    "span_bp": PUBLIC,
    "n_het_sites": DERIVED,
    "mean_agreement": DERIVED,
    "reads_assigned": DERIVED,
}

_THRESHOLDS = {ANY: PUBLIC}

SCHEMAS: dict[str, dict] = {
    "resolve_locus": {
        "locus": PUBLIC,
        "pretty": PUBLIC,
        "length_bp": PUBLIC,
        "strand": PUBLIC,
        "gene_span": PUBLIC,
        "resolved_from": PUBLIC,
        "annotation_source": PUBLIC,
        "caveat": PUBLIC,
    },
    "region_summary": {
        "locus": PUBLIC,
        "length_bp": PUBLIC,
        "read_count": DERIVED,
        "mean_depth": DERIVED,
        "median_depth": DERIVED,
        "min_depth": DERIVED,
        "max_depth": DERIVED,
        "fraction_covered": DERIVED,
        "bases_with_zero_coverage": DERIVED,
        "depth_note": PUBLIC,
        # Returned when no read overlaps the region: prose about the request,
        # carrying no measurement of this person's reads.
        "note": PUBLIC,
        "strand_balance": DERIVED,
        "read_length": {ANY: DERIVED},
        "mapping_quality": {
            "mean": DERIVED,
            "median": DERIVED,
            "fraction_mapq0": DERIVED,
            "fraction_below_10": DERIVED,
            "histogram": _MAPQ_HISTOGRAM,
        },
    },
    "coverage_profile": {
        "locus": PUBLIC,
        "window_bp": PUBLIC,
        "n_windows": PUBLIC,
        "row_stride_bp": PUBLIC,
        "rows_are_adjacent": PUBLIC,
        "mean_depth": DERIVED,
        "coefficient_of_variation": DERIVED,
        "cv_note": PUBLIC,
        "zero_coverage_windows": DERIVED,
        "windows": [{"start": PUBLIC, "depth": DERIVED}],
        # Set when the window list is downsampled: how many windows there were
        # and how far apart the published rows sit. Both are public facts about
        # the request, not about the reads.
        "note": PUBLIC,
    },
    "mappability": {
        "locus": PUBLIC,
        "verdict": DERIVED,
        "trustworthy": DERIVED,
        "reasons": [DERIVED],
        # The zero-read early return says why in the singular.
        "reason": PUBLIC,
        "flags": [{"level": DERIVED, "metric": PUBLIC, "note": DERIVED}],
        "mean_depth": DERIVED,
        "depth_vs_genome_baseline": DERIVED,
        "coverage_cv": DERIVED,
        "coverage_evenness": {
            "cv": DERIVED,
            "window_bp": PUBLIC,
            "baseline_cv": PUBLIC,
            "scored_into_verdict": PUBLIC,
            "note": PUBLIC,
        },
        "fraction_mapq0": DERIVED,
        "fraction_mapq_below_10": DERIVED,
        "fraction_clipped_bases": DERIVED,
        "fraction_supplementary": DERIVED,
        "mapq_histogram": _MAPQ_HISTOGRAM,
        "cannot_distinguish": [PUBLIC],
        "reference_context": {ANY: PUBLIC},
        "reference_may_account_for": [PUBLIC],
        "method": PUBLIC,
    },
    "methylation_profile": {
        "locus": PUBLIC,
        "context": PUBLIC,
        "context_definition": PUBLIC,
        "min_depth": PUBLIC,
        "reads_examined": DERIVED,
        "reads_with_modification_calls": DERIVED,
        "distinct_positions": DERIVED,
        "n_rows": DERIVED,
        "counts_are_region_scoped": PUBLIC,
        "cpg_share_of_cytosine_calls": DERIVED,
        "non_cpg_calls_excluded": DERIVED,
        "modification_types": {ANY: DERIVED},
        # Keyed by modification name, valued by how many calls were dropped.
        "modification_types_excluded": {ANY: DERIVED},
        "summary": _MOD_SUMMARY,
        # `base` is the reference base at a coordinate, which GRCh38 already
        # publishes. It is not a call from this person's read.
        "sites": [
            {
                "pos": PUBLIC,
                "base": PUBLIC,
                "mod": PUBLIC,
                "calls": DERIVED,
                "modified": DERIVED,
                "fraction": DERIVED,
                "mean_prob": DERIVED,
            }
        ],
        # Set when there are no calls in this context, and when the per-site
        # table is downsampled. Prose about the request either way.
        "note": PUBLIC,
        "sites_omitted": PUBLIC,
        "provenance_warning": PUBLIC,
    },
    "phase_region": {
        "locus": PUBLIC,
        "phased": DERIVED,
        "reason": PUBLIC,
        "heterozygous_sites": DERIVED,
        "heterozygous_sites_are": PUBLIC,
        "n_blocks": DERIVED,
        "blocks": [_PHASE_BLOCK],
        "blocks_listed": PUBLIC,
        "blocks_note": PUBLIC,
        "largest_block": PUBLIC,
        "largest_block_bp": DERIVED,
        "reads_assigned": DERIVED,
        "reads_total": DERIVED,
        "haplotype_read_counts": {ANY: DERIVED},
        "haplotype_labels": PUBLIC,
        "method": PUBLIC,
        "thresholds": _THRESHOLDS,
    },
    "allele_specific_methylation": {
        "locus": PUBLIC,
        "requested_locus": PUBLIC,
        "analysed_locus": PUBLIC,
        "analysed_because": PUBLIC,
        "context": PUBLIC,
        "phased": DERIVED,
        "reason": PUBLIC,
        "n_blocks": DERIVED,
        "block": _PHASE_BLOCK,
        "other_blocks": PUBLIC,
        "heterozygous_sites": DERIVED,
        "reads_total": DERIVED,
        "reads_assigned_to_a_haplotype": DERIVED,
        "per_haplotype": {
            ANY: {"reads": DERIVED, "sites": DERIVED, "summary": _MOD_SUMMARY}
        },
        "allele_specific_methylation": {ANY: DERIVED},
        "sites": [
            {
                "pos": PUBLIC,
                "hap1_fraction": DERIVED,
                "hap2_fraction": DERIVED,
                "difference": DERIVED,
                "hap1_calls": DERIVED,
                "hap2_calls": DERIVED,
            }
        ],
        "sites_note": PUBLIC,
        "how_to_read": PUBLIC,
        "haplotype_labels": PUBLIC,
        "caveats": [PUBLIC],
        "provenance_warning": PUBLIC,
        "method": PUBLIC,
        "thresholds": _THRESHOLDS,
    },
    "reference_composition": {
        "locus": PUBLIC,
        "length_bp": PUBLIC,
        "resolvable_bp": PUBLIC,
        "fraction_resolvable": PUBLIC,
        "assembly_gap": {
            "bp": PUBLIC,
            "fraction": PUBLIC,
            "types": [PUBLIC],
            "records": [
                {
                    "span": PUBLIC,
                    "type": PUBLIC,
                    "bridged": PUBLIC,
                    "overlap_bp": PUBLIC,
                }
            ],
        },
        "centromere": {
            "bp": PUBLIC,
            "fraction": PUBLIC,
            "models": [{ANY: PUBLIC}],
        },
        "segmental_duplication": {
            "bp": PUBLIC,
            "fraction": PUBLIC,
            "n_records": PUBLIC,
            "max_identity": PUBLIC,
            "paralogues": [{ANY: PUBLIC}],
        },
        "zero_coverage_would_mean": PUBLIC,
        "notes": [PUBLIC],
        "source": PUBLIC,
    },
    "unmapped_summary": {
        "read_counts": {ANY: DERIVED},
        "counts_are": PUBLIC,
        "sample": {ANY: DERIVED},
        "unmapped_read_length": {ANY: DERIVED},
        "long_unmapped_reads": {
            "threshold_bp": PUBLIC,
            "count_in_sample": DERIVED,
            "fraction_of_sample": DERIVED,
            "longest_bp": DERIVED,
            "note": PUBLIC,
        },
        "carry_modification_calls": {
            "count_in_sample": DERIVED,
            "fraction_of_sample": DERIVED,
        },
        "cannot_say": [PUBLIC],
        # Set when the index counts are exact but the unplaced records
        # themselves could not be read.
        "sampling_failed": PUBLIC,
        "method": PUBLIC,
    },
    "verify_query": {
        "_class": PUBLIC,
        "refused": PUBLIC,
        "error": PUBLIC,
        "id": PUBLIC,
        "result_hash": PUBLIC,
        "result_hash_matches": PUBLIC,
        "signed": PUBLIC,
        "signature_valid": PUBLIC,
        "why": PUBLIC,
        "verdict": PUBLIC,
    },
    "manifest": {
        "sample": PUBLIC,
        "reference": PUBLIC,
        "basecall_model": PUBLIC,
        "modbase_model": PUBLIC,
        "modbase_note": PUBLIC,
        "source": PUBLIC,
        "genes_in_annotation": PUBLIC,
        "annotation_source": PUBLIC,
        "max_region_bp": PUBLIC,
        "max_reads_per_region": PUBLIC,
        "limits_note": PUBLIC,
        "transient_read_retries": PUBLIC,
        "retries_note": PUBLIC,
        "signing_public_key": PUBLIC,
        # Step 1.4. Deliberately no path and no region list — see
        # config.data_source for why both are withheld from a public payload.
        "data_source": {
            "kind": PUBLIC,
            "regions_held": PUBLIC,
            "span_bp": PUBLIC,
            "note": PUBLIC,
        },
        "signing_note": PUBLIC,
        # The gateway describing itself. Counts are about this process's own
        # activity, not about the genome.
        "gateway": {
            "egress_ceiling": PUBLIC,
            "model": PUBLIC,
            "tools_declared": PUBLIC,
            "released_this_process": PUBLIC,
            "refused_this_process": PUBLIC,
            "bytes_released_this_process": PUBLIC,
            "layers": [PUBLIC],
            "layers_not_built": [PUBLIC],
            "log": PUBLIC,
            "log_location": PUBLIC,
            "log_note": PUBLIC,
        },
    },
}

for _name, _schema in SCHEMAS.items():
    _schema.update(_ENVELOPE)


# --------------------------------------------------------------------------
# Layer 1 — walk the payload against the schema.
# --------------------------------------------------------------------------

_SCALARS = (str, int, float, bool, type(None))


def _walk(value, schema, path: str, seen: list[tuple[str, str]]) -> None:
    """Raise unless every leaf of `value` is declared in `schema`."""
    if value is None:
        # Carries nothing. Several fields are written `x or None`, and a null
        # where a list was declared is an absence, not a type error.
        seen.append((path, PUBLIC))
        return

    if isinstance(schema, str):
        if not isinstance(value, _SCALARS):
            raise GatewayRefusal(
                f"field {path!r} is declared as a {schema} value but carries a "
                f"{type(value).__name__}; the gateway does not release a "
                "structure through a scalar declaration",
                layer="schema",
                detail={"path": path},
            )
        if isinstance(value, str) and len(value) > MAX_STRING:
            raise GatewayRefusal(
                f"field {path!r} is {len(value):,} characters, over the "
                f"{MAX_STRING:,} allowed for any single field",
                layer="schema",
                detail={"path": path, "length": len(value)},
            )
        seen.append((path, schema))
        return

    if isinstance(schema, list):
        if not isinstance(value, list):
            raise GatewayRefusal(
                f"field {path!r} is declared as a list but carries a "
                f"{type(value).__name__}",
                layer="schema",
                detail={"path": path},
            )
        for i, item in enumerate(value):
            _walk(item, schema[0], f"{path}[{i}]", seen)
        return

    if isinstance(schema, dict):
        if not isinstance(value, dict):
            raise GatewayRefusal(
                f"field {path!r} is declared as an object but carries a "
                f"{type(value).__name__}",
                layer="schema",
                detail={"path": path},
            )
        wildcard = schema.get(ANY)
        for key, item in value.items():
            sub = schema.get(key, wildcard)
            if sub is None:
                # The whole point of the module. Note that the field's *value*
                # is never quoted here — it may be the thing that must not go.
                raise GatewayRefusal(
                    f"field {path}.{key!r} is not declared in the gateway "
                    "schema, so its privacy class is unknown and it does not "
                    "leave. Declare it in gateway.SCHEMAS with a class, or "
                    "stop returning it.",
                    layer="schema",
                    detail={"path": f"{path}.{key}"},
                )
            _walk(item, sub, f"{path}.{key}", seen)
        return

    raise GatewayRefusal(
        f"the schema for {path!r} is malformed ({type(schema).__name__})",
        layer="schema",
        detail={"path": path},
    )


def _strings(value):
    if isinstance(value, str):
        yield value
    elif isinstance(value, dict):
        for k, v in value.items():
            yield k
            yield from _strings(v)
    elif isinstance(value, list):
        for v in value:
            yield from _strings(v)


def _pattern_check(payload: dict) -> None:
    """Layer 2. Should never fire; if it does, layer 1 has a hole."""
    for text in _strings(payload):
        for name, rx, why in PATTERNS:
            if rx.search(text):
                raise GatewayRefusal(
                    f"a field matched the {name} pattern — {why}. The schema "
                    "layer should have stopped this, so this is a bug in the "
                    "gateway's own allow-list, not a policy decision.",
                    layer="pattern_backstop",
                    detail={"pattern": name},
                )


# --------------------------------------------------------------------------
# Layer 4 — rate and volume caps.
# --------------------------------------------------------------------------


class _Meter:
    def __init__(self) -> None:
        self.lock = threading.Lock()
        self.recent: deque[float] = deque()
        self.session_bytes = 0
        self.released = 0
        self.refused = 0

    def admit(self, size: int) -> None:
        now = time.monotonic()
        with self.lock:
            while self.recent and now - self.recent[0] > 60.0:
                self.recent.popleft()
            if size > MAX_PAYLOAD_BYTES:
                raise GatewayRefusal(
                    f"payload is {size:,} bytes, over the "
                    f"{MAX_PAYLOAD_BYTES:,} byte ceiling for one release. Ask "
                    "for a narrower region or fewer rows.",
                    layer="volume",
                    detail={"bytes": size},
                )
            if len(self.recent) >= MAX_PAYLOADS_PER_MINUTE:
                raise GatewayRefusal(
                    f"{MAX_PAYLOADS_PER_MINUTE} payloads have already left in "
                    "the last minute. A slow leak is still a leak, so the "
                    "gateway rate-limits itself.",
                    layer="rate",
                    detail={"in_last_minute": len(self.recent)},
                )
            if self.session_bytes + size > MAX_SESSION_BYTES:
                raise GatewayRefusal(
                    f"this process has released {self.session_bytes:,} bytes, "
                    f"and the session ceiling is {MAX_SESSION_BYTES:,}.",
                    layer="volume",
                    detail={"session_bytes": self.session_bytes},
                )
            self.recent.append(now)
            self.session_bytes += size


_meter = _Meter()


# --------------------------------------------------------------------------
# The log — append-only, hash-chained, HMAC'd with a device-local key.
# --------------------------------------------------------------------------

_log_lock = threading.Lock()


def _key() -> bytes:
    path = config.GATEWAY_KEY
    if path.exists():
        return path.read_bytes()
    path.parent.mkdir(parents=True, exist_ok=True)
    key = secrets.token_bytes(32)
    # Written before the first record so an unsigned log cannot exist.
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    try:
        os.write(fd, key)
    finally:
        os.close(fd)
    return key


# The tail hash is cached after the first read. Re-reading the whole log on
# every append is O(n) per entry and O(n^2) over a session, which on a device
# that runs for months is a real cost for no benefit — the chain only ever
# grows at the end, and this process is the only writer. Keyed by path so the
# tests, which point GATEWAY_LOG at a temporary file, do not inherit it.
_tail_cache: dict[str, str] = {}


def _tail_hash() -> str:
    path = config.GATEWAY_LOG
    key = str(path)
    if key in _tail_cache:
        return _tail_cache[key]
    tail = "0" * 64
    if path.exists():
        with open(path, "rb") as fh:
            for line in fh:
                if line.strip():
                    tail = json.loads(line)["hash"]
    _tail_cache[key] = tail
    return tail


def _append(record: dict) -> None:
    path = config.GATEWAY_LOG
    path.parent.mkdir(parents=True, exist_ok=True)
    with _log_lock:
        record["prev"] = _tail_hash()
        body = json.dumps(record, sort_keys=True, separators=(",", ":"))
        record["hash"] = hashlib.sha256(
            (record["prev"] + body).encode()
        ).hexdigest()
        record["hmac"] = hmac.new(
            _key(), record["hash"].encode(), hashlib.sha256
        ).hexdigest()
        with open(path, "a") as fh:
            fh.write(json.dumps(record, sort_keys=True) + "\n")
        _tail_cache[str(path)] = record["hash"]


def verify_log() -> dict:
    """Re-walk the chain. The person can run this; so can an auditor."""
    path = config.GATEWAY_LOG
    if not path.exists():
        return {"entries": 0, "intact": True, "note": "no egress log yet"}
    key = _key()
    prev = "0" * 64
    n = 0
    with open(path) as fh:
        for lineno, line in enumerate(fh, 1):
            if not line.strip():
                continue
            rec = json.loads(line)
            got_hash, got_hmac = rec.pop("hash"), rec.pop("hmac")
            if rec.get("prev") != prev:
                return {
                    "entries": n,
                    "intact": False,
                    "broken_at_line": lineno,
                    "why": "chain does not link to the previous entry",
                }
            body = json.dumps(rec, sort_keys=True, separators=(",", ":"))
            want = hashlib.sha256((prev + body).encode()).hexdigest()
            if want != got_hash:
                return {
                    "entries": n,
                    "intact": False,
                    "broken_at_line": lineno,
                    "why": "entry contents do not match its hash",
                }
            if not hmac.compare_digest(
                hmac.new(key, got_hash.encode(), hashlib.sha256).hexdigest(),
                got_hmac,
            ):
                return {
                    "entries": n,
                    "intact": False,
                    "broken_at_line": lineno,
                    "why": "signature does not match this device's key",
                }
            prev = got_hash
            n += 1
    return {"entries": n, "intact": True}


# --------------------------------------------------------------------------
# The one entry point.
# --------------------------------------------------------------------------


def release(tool: str, payload: dict, *, log: bool = True) -> dict:
    """Let a payload out, or refuse it. Raises GatewayRefusal."""
    started = time.monotonic()
    try:
        schema = SCHEMAS.get(tool)
        if schema is None:
            raise GatewayRefusal(
                f"no gateway schema is declared for tool {tool!r}, so nothing "
                "it returns may leave. A tool is not reachable from outside "
                "until its fields are classified.",
                layer="schema",
                detail={"tool": tool},
            )
        if not isinstance(payload, dict):
            raise GatewayRefusal(
                f"{tool!r} returned a {type(payload).__name__}; the gateway "
                "releases objects only",
                layer="schema",
                detail={"tool": tool},
            )

        seen: list[tuple[str, str]] = []
        _walk(payload, schema, tool, seen)

        worst = max((_ORDER[c] for _, c in seen), default=0)
        if worst > _ORDER[EGRESS_CEILING]:
            over = [p for p, c in seen if _ORDER[c] > _ORDER[EGRESS_CEILING]]
            raise GatewayRefusal(
                f"{len(over)} field(s) are classed above {EGRESS_CEILING} and "
                "cannot leave at all. Consent does not create an outbound "
                "path for them.",
                layer="class_ceiling",
                detail={"paths": over[:10]},
            )

        _pattern_check(payload)

        size = len(json.dumps(payload, default=str))
        _meter.admit(size)

    except GatewayRefusal as exc:
        _meter.refused += 1
        if log:
            _append(
                {
                    "ts": time.time(),
                    "tool": tool,
                    "decision": "refused",
                    "layer": exc.layer,
                    "reason": exc.reason,
                    "detail": exc.detail,
                }
            )
        raise

    counts: dict[str, int] = {}
    for _, c in seen:
        counts[c] = counts.get(c, 0) + 1
    _meter.released += 1
    if log:
        _append(
            {
                "ts": time.time(),
                "tool": tool,
                "decision": "released",
                "bytes": size,
                "fields": len(seen),
                "classes": counts,
                "highest_class": next(
                    c for c, i in _ORDER.items() if i == worst
                ),
                "top_level_fields": sorted(
                    k for k in payload if not k.startswith("_")
                ),
                "took_ms": round((time.monotonic() - started) * 1000, 2),
            }
        )
    return payload


def status() -> dict:
    """What the gateway is, for the manifest. No per-query detail."""
    return {
        "egress_ceiling": EGRESS_CEILING,
        "model": "allow-list: an undeclared field is refused, not stripped",
        "tools_declared": len(SCHEMAS),
        "released_this_process": _meter.released,
        "refused_this_process": _meter.refused,
        "bytes_released_this_process": _meter.session_bytes,
        "layers": [
            "schema allow-list",
            "pattern backstop (should never fire)",
            "rate and volume caps",
        ],
        "layers_not_built": [
            "classifier backstop — Phase 2, needs the local model (step 1.9)",
            "decoy bundling for rare-variant lookups — Phase 2, needs gnomAD "
            "and a variant tool",
            "process separation — today the gateway is a module inside the MCP "
            "server, not the separate networked process of spec §5",
        ],
        # The file name, not the path. The path runs through a home directory
        # and would carry the account name off the device — provenance is a
        # reason to name the log, not the disk it sits on. Same reasoning as
        # config.published_source.
        "log": config.GATEWAY_LOG.name,
        "log_location": "under the project's data/gateway directory",
        "log_note": (
            "append-only, hash-chained, signed with a device-local key. It "
            "records which regions were queried and how much left, never the "
            "contents. Verify with gateway.verify_log()."
        ),
    }

# --------------------------------------------------------------------------
# Query objects (spec §7).
#
# A query object carries whole tool payloads inside `results`. Declaring that
# field with a wildcard would put a hole straight through the allow-list, so
# instead each result is re-validated against *its own tool's* schema — the
# walk is deterministic and costs nothing — and the wrapper around them is
# declared here. Nothing is trusted because it was released once already.
# --------------------------------------------------------------------------

_EGRESS_ROW = {
    "step": PUBLIC,
    "tool": PUBLIC,
    "class": PUBLIC,
    "bytes": PUBLIC,
    "fields": [PUBLIC],
}

_PLAN_STEP = {"step": PUBLIC, "tool": PUBLIC, "args": {ANY: PUBLIC}}

QUERY_WRAPPER = {
    "_class": PUBLIC,
    "refused": PUBLIC,
    "error": PUBLIC,
    "id": PUBLIC,
    "asked": PUBLIC,
    "plan": [_PLAN_STEP],
    "steps": [
        {
            "step": PUBLIC,
            "tool": PUBLIC,
            "args": {ANY: PUBLIC},
            "args_resolved": {ANY: PUBLIC},
            "released": PUBLIC,
            "refused": PUBLIC,
            "took_ms": PUBLIC,
        }
    ],
    "verify_query": {
        "_class": PUBLIC,
        "refused": PUBLIC,
        "error": PUBLIC,
        "id": PUBLIC,
        "result_hash": PUBLIC,
        "result_hash_matches": PUBLIC,
        "signed": PUBLIC,
        "signature_valid": PUBLIC,
        "why": PUBLIC,
        "verdict": PUBLIC,
    },
    "manifest": {
        "sample": PUBLIC,
        "reference": PUBLIC,
        "basecall_model": PUBLIC,
        "modbase_model": PUBLIC,
        "source": PUBLIC,
        "bam": PUBLIC,
        "engine_sha256": PUBLIC,
        "annotation": {ANY: PUBLIC},
        "reference_tracks_present": PUBLIC,
        "thresholds": {ANY: {ANY: PUBLIC}},
        "limits": {ANY: PUBLIC},
    },
    "planner": {ANY: PUBLIC},
    "executed_at": PUBLIC,
    "duration_ms": PUBLIC,
    "egress": [_EGRESS_ROW],
    "egress_bytes_total": PUBLIC,
    "transient_read_retries_during_run": PUBLIC,
    "stopped_at_step": PUBLIC,
    "result_hash": PUBLIC,
    "result_hash_covers": [PUBLIC],
    "reproducibility": PUBLIC,
    "signature": PUBLIC,
    "public_key_sha256": PUBLIC,
}

# What a gateway refusal looks like when it is a step's result.
_REFUSAL = {
    "_class": PUBLIC,
    "refused": PUBLIC,
    "refused_by_gateway": PUBLIC,
    "layer": PUBLIC,
    "detail": {ANY: PUBLIC},
    "note": PUBLIC,
    "error": PUBLIC,
}


def release_query(obj: dict) -> dict:
    """Release a query object: wrapper by schema, results by their own tools."""
    if not isinstance(obj, dict):
        raise GatewayRefusal(
            "a query object is an object", layer="schema", detail={}
        )
    plan = obj.get("plan") or []
    results = obj.get("results") or []
    if len(results) > len(plan):
        raise GatewayRefusal(
            f"the object carries {len(results)} results for {len(plan)} planned "
            "steps, so at least one cannot be attributed to a tool and cannot "
            "be classified",
            layer="schema",
            detail={"results": len(results), "plan": len(plan)},
        )

    seen: list[tuple[str, str]] = []
    for step, result in zip(plan, results):
        tool = step.get("tool") if isinstance(step, dict) else None
        schema = SCHEMAS.get(tool)
        if schema is None:
            raise GatewayRefusal(
                f"step {step.get('step') if isinstance(step, dict) else '?'} "
                "names a tool with no gateway schema, so its result cannot "
                "leave inside a query object either",
                layer="schema",
                detail={"tool": tool},
            )
        if isinstance(result, dict) and "refused_by_gateway" in result:
            _walk(result, _REFUSAL, f"results[{step.get('step')}]", seen)
        else:
            _walk(result, schema, f"results[{step.get('step')}]", seen)

    wrapper = {k: v for k, v in obj.items() if k != "results"}
    _walk(wrapper, QUERY_WRAPPER, "query", seen)

    worst = max((_ORDER[c] for _, c in seen), default=0)
    if worst > _ORDER[EGRESS_CEILING]:
        raise GatewayRefusal(
            "a query object carries a field above the egress ceiling",
            layer="class_ceiling",
            detail={"paths": [p for p, c in seen
                              if _ORDER[c] > _ORDER[EGRESS_CEILING]][:10]},
        )

    _pattern_check(obj)
    size = len(json.dumps(obj, default=str))
    _meter.admit(size)
    _meter.released += 1
    counts: dict[str, int] = {}
    for _, c in seen:
        counts[c] = counts.get(c, 0) + 1
    _append(
        {
            "ts": time.time(),
            "tool": "query_object",
            "decision": "released",
            "bytes": size,
            "fields": len(seen),
            "classes": counts,
            "highest_class": next(c for c, i in _ORDER.items() if i == worst),
            "query_id": obj.get("id"),
            "result_hash": obj.get("result_hash"),
            "steps": [s.get("tool") for s in plan if isinstance(s, dict)],
        }
    )
    return obj

