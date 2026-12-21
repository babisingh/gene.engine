"""The query object: a plan, its answers, and a signature over both.

Spec §7, principle 4 — "every answer is a reproducible object. A query is a
readable, editable, re-runnable, signed artifact, not a chat message."

A plan is a list of steps, each a tool and its arguments, where an argument may
reference an earlier step's output as `$1.locus` or `$2.block.span`. The same
notation the eval gold plans already use. Running one produces an object that
carries the plan, the answers, what the engine was reading when it answered,
what left the device, and two separate guarantees:

- **`result_hash`** covers the deterministic part — plan, manifest, results —
  and nothing else. Re-run the plan later and compare this one value: equal
  means the engine gave the same answer, different means something moved, and
  the diff says what. Every tool in this engine is byte-identical across runs,
  which is checked rather than assumed (`evals/run_query_check.py`).
- **`signature`** is Ed25519 over the whole record including timestamps and
  timings, so the artifact cannot be edited after the fact.

They are separate on purpose. Signing the volatile fields too means a
counsellor can trust the record of *when* a result was produced; keeping them
out of `result_hash` means a replay a year later can still match, which is the
whole point of re-analysis. Collapsing the two would force a choice between
them.

Ed25519 rather than the HMAC the egress log uses: §12 wants a counsellor to
verify a finding, and an HMAC would mean handing them the key that forges it.
The public key is written beside the private one for exactly that.
"""

from __future__ import annotations

import base64
import hashlib
import json
import os
import time
import uuid

from cryptography.exceptions import InvalidSignature
from cryptography.hazmat.primitives import serialization
from cryptography.hazmat.primitives.asymmetric.ed25519 import (
    Ed25519PrivateKey,
    Ed25519PublicKey,
)

from . import annotation, config, gateway, reference, tools
from .bam import Reads, RegionError, safe_echo

MAX_STEPS = 12


class PlanError(ValueError):
    """The plan cannot be run. Says why, without repeating unknown input."""


# --------------------------------------------------------------------------
# What the engine was when it answered.
# --------------------------------------------------------------------------


def _engine_fingerprint() -> str:
    """sha256 over this package's own source.

    Pins "exact tool versions" (spec §7) without depending on git: a device in
    someone's hand has no repository, and the question a year from now is
    whether the code that produced an answer is the code running now.
    """
    here = os.path.dirname(os.path.abspath(__file__))
    h = hashlib.sha256()
    for name in sorted(os.listdir(here)):
        if name.endswith(".py"):
            h.update(name.encode())
            with open(os.path.join(here, name), "rb") as fh:
                h.update(fh.read())
    return h.hexdigest()


def _file_digest(path) -> str | None:
    if not path.exists():
        return None
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def manifest() -> dict:
    """Everything an answer is pinned to. Must be free of volatile values.

    Deliberately excludes retry counts, egress totals and timings: those belong
    to one execution, not to the answer, and putting them here would make a
    replay never match. They are recorded on the object instead.
    """
    return {
        "sample": config.MANIFEST["sample"],
        "reference": config.REFERENCE,
        "basecall_model": config.MANIFEST["basecall_model"],
        "modbase_model": config.MANIFEST["modbase_model"],
        "source": config.MANIFEST["source"],
        "bam": Reads.source(),
        "engine_sha256": _engine_fingerprint(),
        "annotation": {
            "source": "UCSC refGene (hg38)",
            "symbols": annotation.gene_count(),
            "table_sha256": _file_digest(config.ANNOTATION / "genes.tsv"),
        },
        "reference_tracks_present": reference.available(),
        "thresholds": {
            "mappability": dict(config.MAPPABILITY_THRESHOLDS),
            "phasing": dict(tools.PHASE_THRESHOLDS),
        },
        "limits": {
            "max_region_bp": config.MAX_REGION_BP,
            "max_reads_per_region": config.MAX_READS,
        },
    }


# --------------------------------------------------------------------------
# Signing.
# --------------------------------------------------------------------------


def _private_key() -> Ed25519PrivateKey:
    path = config.SIGNING_KEY
    if path.exists():
        return serialization.load_pem_private_key(path.read_bytes(), password=None)
    path.parent.mkdir(parents=True, exist_ok=True)
    key = Ed25519PrivateKey.generate()
    pem = key.private_bytes(
        encoding=serialization.Encoding.PEM,
        format=serialization.PrivateFormat.PKCS8,
        encryption_algorithm=serialization.NoEncryption(),
    )
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    try:
        os.write(fd, pem)
    finally:
        os.close(fd)
    # The public half is written beside it so it can be handed to a counsellor
    # without handing over the ability to sign.
    config.SIGNING_PUB.write_bytes(
        key.public_key().public_bytes(
            encoding=serialization.Encoding.PEM,
            format=serialization.PublicFormat.SubjectPublicKeyInfo,
        )
    )
    return key


def public_key_pem() -> str:
    """The PEM, for a counsellor or an auditor holding the file."""
    _private_key()
    return config.SIGNING_PUB.read_text()


def public_key_line() -> str:
    """The same key on one line, as `ed25519:<base64 of the raw 32 bytes>`.

    The manifest carries this form rather than the PEM because a PEM is
    multi-line, and the gateway refuses control characters in any released
    field — correctly, since nothing else legitimately contains one. Narrowing
    that rule for one field would be the wrong trade: the single-line form
    verifies identically and `verify()` accepts either.
    """
    raw = _private_key().public_key().public_bytes(
        encoding=serialization.Encoding.Raw,
        format=serialization.PublicFormat.Raw,
    )
    return "ed25519:" + base64.b64encode(raw).decode()


def _load_public(text: str) -> Ed25519PublicKey:
    text = text.strip()
    if text.startswith("ed25519:"):
        return Ed25519PublicKey.from_public_bytes(
            base64.b64decode(text.split(":", 1)[1])
        )
    if "BEGIN PUBLIC KEY" in text:
        key = serialization.load_pem_public_key(text.encode())
        if not isinstance(key, Ed25519PublicKey):
            raise ValueError("not an Ed25519 public key")
        return key
    return Ed25519PublicKey.from_public_bytes(base64.b64decode(text))


def _canonical(obj) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), default=str).encode()


def _digest(obj) -> str:
    return hashlib.sha256(_canonical(obj)).hexdigest()


# --------------------------------------------------------------------------
# Running a plan.
# --------------------------------------------------------------------------


def _resolve_ref(token: str, results: list[dict]):
    """`$2.block.span` -> results[1]["block"]["span"]."""
    body = token[1:]
    head, _, rest = body.partition(".")
    if not head.isdigit():
        raise PlanError(
            f"step reference {safe_echo(token, 'a $N.field reference')} does not "
            "start with a step number"
        )
    idx = int(head)
    if not 1 <= idx <= len(results):
        raise PlanError(
            f"step reference {token!r} points at step {idx}, which has not run; "
            f"{len(results)} step(s) are available"
        )
    value = results[idx - 1]
    if not rest:
        raise PlanError(
            f"step reference {token!r} names a step but no field of it"
        )
    for part in rest.split("."):
        if not isinstance(value, dict) or part not in value:
            raise PlanError(
                f"step reference {token!r} asks for {part!r}, which step {idx} "
                "did not return. That step may have refused; read its result "
                "before referencing it."
            )
        value = value[part]
    return value


def _substitute(args: dict, results: list[dict]) -> dict:
    out = {}
    for key, value in args.items():
        if isinstance(value, str) and value.startswith("$"):
            out[key] = _resolve_ref(value, results)
        else:
            out[key] = value
    return out


def run(
    plan: list[dict],
    *,
    asked: str | None = None,
    planner: dict | None = None,
    sign: bool = True,
) -> dict:
    """Execute a plan and return the signed query object.

    Every step's payload goes through the gateway exactly as it would on its
    own; a step the gateway refuses is recorded as refused and the plan stops
    there rather than carrying a refusal forward into later arguments.
    """
    if not isinstance(plan, list) or not plan:
        raise PlanError("a plan is a non-empty list of steps")
    if len(plan) > MAX_STEPS:
        raise PlanError(
            f"{len(plan)} steps; this build runs at most {MAX_STEPS}. A longer "
            "plan is usually several questions, and separate query objects are "
            "easier to read and to re-run."
        )

    normalised: list[dict] = []
    for i, step in enumerate(plan, 1):
        if not isinstance(step, dict) or "tool" not in step:
            raise PlanError(f"step {i} has no tool")
        name = step["tool"]
        if name not in tools.TOOLS:
            known = ", ".join(sorted(tools.TOOLS))
            raise PlanError(
                f"step {i} names {safe_echo(name, 'a tool name')}, which this "
                f"engine does not have. It has: {known}."
            )
        args = step.get("args", {})
        if not isinstance(args, dict):
            raise PlanError(f"step {i} has args that are not an object")
        normalised.append({"step": i, "tool": name, "args": args})

    started_wall = time.time()
    started = time.monotonic()
    retries_before = Reads.stats()["transient_read_retries"]

    results: list[dict] = []
    egress: list[dict] = []
    steps_out: list[dict] = []
    stopped_at = None

    for step in normalised:
        t0 = time.monotonic()
        try:
            args = _substitute(step["args"], results)
        except PlanError as exc:
            payload = {"refused": str(exc), "_class": "public"}
            args = step["args"]
        else:
            try:
                payload = tools.TOOLS[step["tool"]](**args)
            except RegionError as exc:
                payload = {"refused": str(exc), "_class": "public"}
            except TypeError as exc:
                payload = {
                    "refused": f"{step['tool']} does not take those arguments: {exc}",
                    "_class": "public",
                }

        try:
            payload = gateway.release(step["tool"], payload)
            released = True
        except gateway.GatewayRefusal as exc:
            payload = {
                "refused_by_gateway": exc.reason,
                "layer": exc.layer,
                "detail": exc.detail,
                "_class": "public",
            }
            released = False

        results.append(payload)
        steps_out.append(
            {
                **step,
                "args_resolved": args,
                "released": released,
                "refused": bool(
                    payload.get("refused") or payload.get("refused_by_gateway")
                ),
                "took_ms": round((time.monotonic() - t0) * 1000, 1),
            }
        )
        egress.append(
            {
                "step": step["step"],
                "tool": step["tool"],
                "class": payload.get("_class", "public"),
                "bytes": len(_canonical(payload)),
                "fields": sorted(k for k in payload if not k.startswith("_")),
            }
        )
        if steps_out[-1]["refused"]:
            # Stop rather than feed a refusal into the next step's arguments.
            stopped_at = step["step"]
            break

    # The deterministic part, and only it.
    answer = {
        "plan": normalised,
        "manifest": manifest(),
        "results": results,
    }

    obj = {
        "id": "q_" + uuid.uuid4().hex[:16],
        "asked": asked,
        "plan": normalised,
        "steps": steps_out,
        "results": results,
        "manifest": answer["manifest"],
        "planner": planner
        or {
            "model": None,
            "note": (
                "no planner recorded: this plan was supplied directly, not "
                "written by a model. When Claude plans a query its model, "
                "prompt hash and token counts belong here (spec §7)."
            ),
        },
        "executed_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(started_wall)),
        "duration_ms": round((time.monotonic() - started) * 1000, 1),
        "egress": egress,
        "egress_bytes_total": sum(e["bytes"] for e in egress),
        "transient_read_retries_during_run": (
            Reads.stats()["transient_read_retries"] - retries_before
        ),
        "stopped_at_step": stopped_at,
        "result_hash": "sha256:" + _digest(answer),
        "result_hash_covers": [
            "plan",
            "manifest",
            "results",
        ],
        "reproducibility": (
            "Re-run this plan and compare result_hash. Every tool here is "
            "byte-identical across runs on the same inputs, so a difference "
            "means an input moved — a new BAM, a rebuilt annotation table, a "
            "changed threshold, a different engine build — and the manifest "
            "says which. Timings, retry counts and egress totals belong to this "
            "execution and are deliberately outside the hash."
        ),
    }

    if sign:
        key = _private_key()
        obj["signature"] = "ed25519:" + key.sign(_canonical(obj)).hex()
        obj["public_key_sha256"] = hashlib.sha256(
            config.SIGNING_PUB.read_bytes()
        ).hexdigest()
    return obj


# --------------------------------------------------------------------------
# Verifying and replaying.
# --------------------------------------------------------------------------


def verify(obj: dict, public_key_pem_text: str | None = None) -> dict:
    """Check the signature and recompute the result hash.

    Takes the public key as an argument so this runs anywhere — a counsellor
    with the PEM and the JSON needs nothing else from the device.
    """
    out: dict = {"id": obj.get("id")}

    body = {k: v for k, v in obj.items()
            if k not in ("signature", "public_key_sha256")}
    recomputed = "sha256:" + _digest(
        {
            "plan": obj.get("plan"),
            "manifest": obj.get("manifest"),
            "results": obj.get("results"),
        }
    )
    out["result_hash_matches"] = recomputed == obj.get("result_hash")
    out["result_hash"] = recomputed

    sig = obj.get("signature")
    if not sig:
        out["signed"] = False
        out["signature_valid"] = None
        return out
    out["signed"] = True
    try:
        pub = _load_public(public_key_pem_text or config.SIGNING_PUB.read_text())
        pub.verify(bytes.fromhex(sig.split(":", 1)[1]), _canonical(body))
        out["signature_valid"] = True
    except InvalidSignature:
        out["signature_valid"] = False
        out["why"] = (
            "the signature does not match this record under that key. Either "
            "the record was edited after signing, or it was signed by another "
            "device."
        )
    except Exception as exc:  # noqa: BLE001
        out["signature_valid"] = False
        out["why"] = f"could not check the signature: {type(exc).__name__}"
    return out


def replay(obj: dict) -> dict:
    """Re-run a query object's plan and report what moved."""
    fresh = run(obj["plan"], asked=obj.get("asked"), sign=False)
    same = fresh["result_hash"] == obj.get("result_hash")
    out = {
        "id": obj.get("id"),
        "original_result_hash": obj.get("result_hash"),
        "replayed_result_hash": fresh["result_hash"],
        "identical": same,
        "replayed_at": fresh["executed_at"],
    }
    if same:
        out["note"] = (
            "byte-for-byte the same answer from the same plan. Nothing the "
            "answer depends on has moved."
        )
        return out

    before, after = obj.get("manifest", {}), fresh["manifest"]
    moved = sorted(
        k for k in set(before) | set(after) if before.get(k) != after.get(k)
    )
    out["manifest_fields_that_moved"] = moved
    out["results_that_differ"] = [
        s["step"]
        for s, old, new in zip(fresh["plan"], obj.get("results", []), fresh["results"])
        if _digest(old) != _digest(new)
    ]
    out["note"] = (
        "the answer changed. If manifest_fields_that_moved is empty the inputs "
        "look identical, which would mean non-determinism in the engine itself "
        "— that is a bug, not a re-analysis."
    )
    return out
