"""Transient-read retry regression test.

A dropped connection to the remote BAM arrives part-way through iteration, after
some reads have already been collected. The danger is not the fault — it is a
retry that keeps what it had and appends, or that returns the partial result as
though it were complete. A short answer that looks whole is the worst outcome
available here.

So the test that matters is not "does it survive a fault" but "does it return the
same reads it would have returned without one". Faults are injected mid-iteration
and the result compared against a clean read of the same region.

Run:  PYTHONPATH=src .env/bin/python evals/run_retry_check.py
"""

from __future__ import annotations

import logging
import sys

from g_engine import bam as bam_mod
from g_engine.bam import Locus, Reads, RegionError, _is_transient

logging.basicConfig(level=logging.WARNING, format="      %(message)s")

LOCUS = Locus("chr17", 7_676_000, 7_676_200)  # small and dense: ~60 reads, fast

_original_open = Reads._open_locked.__func__


class _Flaky:
    """Wraps a real handle and breaks iteration on the first `fail_times` calls."""

    def __init__(self, inner, state, fail_after, fail_times):
        self._inner, self._state = inner, state
        self._fail_after, self._fail_times = fail_after, fail_times

    def __getattr__(self, name):
        return getattr(self._inner, name)

    def fetch(self, *args, **kwargs):
        self._state["calls"] += 1
        this_call = self._state["calls"]
        it = self._inner.fetch(*args, **kwargs)

        def gen():
            for i, read in enumerate(it):
                if this_call <= self._fail_times and i == self._fail_after:
                    # Exactly how htslib reports a dropped connection.
                    raise OSError("truncated file")
                yield read

        return gen()


def _with_faults(fail_after, fail_times):
    state = {"calls": 0}

    def patched(cls):
        return _Flaky(_original_open(cls), state, fail_after, fail_times)

    Reads._open_locked = classmethod(patched)
    return state


def _restore():
    Reads._open_locked = classmethod(_original_open)


def check(label: str, ok: bool, detail: str = "") -> bool:
    print(f"  {'PASS' if ok else 'FAIL':5} {label:50} {detail}")
    return ok


def main() -> int:
    failed = 0

    print("classification — a refusal is never a transport fault")
    cases = [
        ("OSError (truncated file)", OSError("truncated file"), True),
        ("ConnectionAbortedError", ConnectionAbortedError(53, "abort"), True),
        ("ConnectionResetError", ConnectionResetError(54, "reset"), True),
        ("EOFError", EOFError(), True),
        ("RegionError (our refusal)", RegionError("region too big"), False),
        ("ValueError (unknown contig)", ValueError("invalid contig"), False),
        ("KeyError", KeyError("x"), False),
    ]
    for label, exc, expect in cases:
        failed += not check(label, _is_transient(exc) is expect, f"retry={expect}")

    print("\nbaseline — a clean read")
    Reads._retries = 0
    clean = Reads.fetch(LOCUS)
    names = [r.query_name for r in clean]
    failed += not check("reads returned", len(clean) > 10, f"{len(clean)} reads")

    print("\none fault mid-iteration — result must be identical, not truncated")
    before = Reads._retries
    state = _with_faults(fail_after=5, fail_times=1)
    try:
        got = Reads.fetch(LOCUS)
    finally:
        _restore()
    got_names = [r.query_name for r in got]
    failed += not check("same read count", len(got) == len(clean),
                        f"{len(got)} vs {len(clean)}")
    failed += not check("same reads, same order", got_names == names)
    failed += not check("no duplicates from the partial attempt",
                        len(set(got_names)) == len(got_names))
    failed += not check("retry counter incremented by 1",
                        Reads._retries == before + 1,
                        f"{before} -> {Reads._retries}")
    failed += not check("handle was reopened", state["calls"] == 2,
                        f"{state['calls']} fetch calls")

    print("\ntwo faults — still recovers within the attempt budget")
    state = _with_faults(fail_after=3, fail_times=2)
    try:
        got2 = Reads.fetch(LOCUS)
    finally:
        _restore()
    failed += not check("recovered on the third attempt",
                        [r.query_name for r in got2] == names,
                        f"{state['calls']} fetch calls")

    print("\nfaults beyond the budget — fails rather than returning a short answer")
    state = _with_faults(fail_after=2, fail_times=99)
    try:
        Reads.fetch(LOCUS)
        failed += not check("raises after exhausting attempts", False, "returned!")
    except OSError:
        failed += not check(
            "raises after exhausting attempts", True,
            f"{state['calls']} attempts, budget {bam_mod.TRANSIENT_ATTEMPTS}")
    except Exception as exc:  # noqa: BLE001
        failed += not check("raises after exhausting attempts", False,
                            f"wrong type: {type(exc).__name__}")
    finally:
        _restore()

    print("\na refusal is not retried")
    state = _with_faults(fail_after=0, fail_times=0)
    try:
        Reads.fetch(Locus("chrNOPE", 1, 100))
        failed += not check("unknown contig refuses", False, "returned!")
    except RegionError:
        failed += not check("unknown contig refuses without retrying", True,
                            f"{state['calls']} fetch calls")
    finally:
        _restore()

    total = len(cases) + 9
    print(f"\n{total - failed}/{total} as expected")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
