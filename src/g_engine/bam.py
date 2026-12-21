"""Access to the aligned reads.

The BAM is the product (decisions.md D-001), so this is the only module that opens
it and everything else goes through here.

Remote BAMs are read over HTTPS range requests with the index cached locally. That
caching is not an optimisation detail: without it htslib re-fetches 47 MB per query
and a lookup takes ~55 s instead of ~5 s. Measured, see PROGRESS.md.
"""

from __future__ import annotations

import difflib
import logging
import re
import threading
import time
import urllib.request
from dataclasses import dataclass
from pathlib import Path

import pysam

from . import config

log = logging.getLogger("g.engine.bam")

_REGION_RE = re.compile(r"^(?P<chrom>[\w.]+):(?P<start>[\d,]+)-(?P<end>[\d,]+)$")


# Caller input appears in refusal messages, and a refusal is engine-voiced
# output. Quoting arbitrary input verbatim turns every "that is not a gene
# symbol" into a relay: a client could put instructions, a sequence or a read
# name into a gene name and have the engine repeat them inside an authoritative
# payload. The gateway's pattern layer catches the sequence-shaped cases, but
# prose passes it, and prose is the useful payload for an injection.
#
# So input is echoed only when it is shaped like the thing it was supposed to
# be. Anything else is described, never repeated. A legitimate typo — "BRCA9",
# "chr5:1-x" — still comes back quoted, because it fits the shape.
_ECHOABLE = re.compile(r"^[A-Za-z0-9._:@*+-]{1,64}$")


def safe_echo(value: object, expected: str) -> str:
    """Render caller input for a message, or describe it without relaying it."""
    text = value if isinstance(value, str) else str(value)
    if _ECHOABLE.match(text):
        return repr(text)
    return (
        f"a {len(text)}-character value which is not shaped like {expected} "
        "(the engine does not repeat unrecognised input verbatim, because its "
        "own output carries more authority than yours does)"
    )


class RegionError(ValueError):
    """A region that cannot be served as asked. Refuse rather than truncate."""


@dataclass(frozen=True)
class Locus:
    chrom: str
    start: int  # 1-based inclusive, as a person would write it
    end: int

    @property
    def length(self) -> int:
        return self.end - self.start + 1

    def __str__(self) -> str:
        return f"{self.chrom}:{self.start:,}-{self.end:,}"

    @property
    def compact(self) -> str:
        return f"{self.chrom}:{self.start}-{self.end}"


def parse_locus(text: str) -> Locus:
    """Accept 'chr17:7,668,402-7,687,550' or 'chr17:7668402-7687550'."""
    m = _REGION_RE.match(text.strip())
    if not m:
        raise RegionError(
            f"could not read {safe_echo(text, 'a region')} as a region; "
            "expected chrom:start-end"
        )
    chrom = m.group("chrom")
    start = int(m.group("start").replace(",", ""))
    end = int(m.group("end").replace(",", ""))
    if end < start:
        raise RegionError(f"region {text!r} ends before it starts")
    length = end - start + 1
    if length > config.MAX_REGION_BP:
        raise RegionError(
            f"region is {length:,} bp; the limit is {config.MAX_REGION_BP:,} bp. "
            "Ask for a smaller window — the engine will not silently sample."
        )
    return Locus(chrom, start, end)


def _suggest_contig(name: str, contigs: dict[str, int]) -> str:
    """A hint when a contig name is wrong, built from the BAM's own header."""
    # The common case is numeric continuation past 22, which is a different
    # convention rather than a typo, so name the sex chromosomes explicitly.
    numeric = {"chr23": "chrX", "chr24": "chrY", "chr25": "chrM",
               "23": "chrX", "24": "chrY", "25": "chrM"}
    if name in numeric and numeric[name] in contigs:
        return f". Did you mean {numeric[name]}?"
    near = difflib.get_close_matches(name, list(contigs), n=3, cutoff=0.6)
    if near:
        return f". Did you mean: {', '.join(near)}?"
    if not name.startswith("chr") and f"chr{name}" in contigs:
        return f". Did you mean chr{name}?"
    return f". This BAM uses names like {', '.join(list(contigs)[:3])}"


def resolve_bounds(locus: Locus) -> tuple[Locus, str | None]:
    """Check a locus against the BAM header before anything reads from it.

    A coordinate past the end of a contig cannot exist. Returning an empty
    region for one would present it in the exact shape of a real zero-coverage
    finding, and under principle 5 ("absence is a result") a reader has every
    reason to take that for a deletion. So: refuse what cannot exist, clamp what
    merely overruns, and say which happened.
    """
    contigs = Reads.contigs()
    if locus.chrom not in contigs:
        raise RegionError(
            f"{locus.chrom} is not a contig in this BAM"
            + _suggest_contig(locus.chrom, contigs)
        )
    length = contigs[locus.chrom]
    if locus.start > length:
        raise RegionError(
            f"{locus.chrom} is {length:,} bp long, so position {locus.start:,} "
            "does not exist. This is not an empty region — the coordinate is "
            "off the end of the contig."
        )
    note = None
    if locus.end > length:
        requested_end = locus.end
        locus = Locus(locus.chrom, locus.start, length)
        note = (
            f"requested end {requested_end:,} is past the end of {locus.chrom} "
            f"({length:,} bp); the region was clamped to {locus}. Figures "
            "below describe the clamped region only."
        )

    _check_slice(locus)
    return locus, note


def _check_slice(locus: Locus) -> None:
    """Refuse a locus a sliced BAM does not hold (step 1.4).

    Same reasoning as the contig check above, for the same reason. A slice
    keeps the full header, so every contig still looks present and every
    coordinate still looks valid — the reads are simply not there. Depth comes
    back 0.0, `mappability` calls it unreliable, and nothing in the payload
    distinguishes that from a genuine desert. Partial overlap is no better: the
    figures would be averaged over reference the slice never fetched, which is
    a scope artefact of exactly the kind that has twice reached this project's
    own documentation.

    A full BAM has no sidecar and never reaches this check.
    """
    manifest = config.SLICE
    # An empty region list means "not a slice", the same as no manifest at
    # all. Reading it as "a slice holding nothing" would refuse the entire
    # genome, which is the most confusing possible failure: every locus would
    # come back as out-of-slice and the BAM itself would look empty.
    if not manifest or not manifest.get("regions"):
        return
    held = [
        r for r in manifest["regions"]
        if r["chrom"] == locus.chrom
    ]
    covered = any(
        r["start"] <= locus.start and locus.end <= r["end"] for r in held
    )
    if covered:
        return

    overlapping = [
        r for r in held
        if r["start"] <= locus.end and locus.start <= r["end"]
    ]
    where = ", ".join(
        f"{r['chrom']}:{r['start']:,}-{r['end']:,}" for r in held[:6]
    ) or "nothing on this contig"
    more = f" (and {len(held) - 6} more)" if len(held) > 6 else ""
    partly = (
        "The region overlaps the slice but is not inside it, so part of it was "
        "never fetched and any figure would be averaged over reference that "
        "holds no reads by construction. "
        if overlapping else
        "The region lies outside the slice entirely. "
    )
    raise RegionError(
        f"this BAM is a slice, not the whole genome, and it does not hold "
        f"{locus}. " + partly +
        f"On {locus.chrom} the slice holds: {where}{more}. "
        "This is refused rather than answered because a slice returns no reads "
        "for what it does not contain, which looks exactly like a real "
        "coverage desert. Point G_ENGINE_BAM at the full BAM, unset it to read "
        "the remote one, or rebuild the slice with this region included "
        "(scripts/make-local-slice.py)."
    )


def _ensure_index(flowcell: str) -> Path:
    """Fetch the .bai once and keep it. See module docstring for why."""
    config.INDEX_CACHE.mkdir(parents=True, exist_ok=True)
    path = config.INDEX_CACHE / f"{flowcell}.bam.bai"
    if not path.exists():
        url = config.FLOWCELLS[flowcell] + ".bai"
        tmp = path.with_suffix(".bai.partial")
        try:
            with urllib.request.urlopen(url) as resp, open(tmp, "wb") as out:
                while chunk := resp.read(1 << 20):
                    out.write(chunk)
            tmp.rename(path)
        except BaseException:
            # Never leave a half-written index where the next run would take it
            # for a complete one. The rename is the commit point.
            tmp.unlink(missing_ok=True)
            raise
    return path


# A remote BAM is read over a long-lived HTTPS connection, and connections drop.
# Observed twice in one session, both mid-query:
#
#   [E::bgzf_read_block] Failed to read BGZF header at offset 103910350439
#   OSError: truncated file
#   ConnectionAbortedError: [Errno 53] Software caused connection abort
#
# An engine whose first principle is reading a remote BAM over range requests
# should not end a query because one connection dropped.
TRANSIENT_ATTEMPTS = 3
TRANSIENT_BACKOFF = (0.5, 2.0)  # seconds before attempts 2 and 3


def _is_transient(exc: BaseException) -> bool:
    """Is this worth trying again?

    Transport faults are. A region we refused, or a contig that does not exist,
    is a real answer and must never be retried — pysam signals a bad contig with
    ValueError, which is deliberately not caught here.
    """
    if isinstance(exc, RegionError):
        return False
    return isinstance(exc, (OSError, EOFError))


class Reads:
    """One open handle on the aligned reads, local or remote.

    Every read of the BAM goes through this class, including the unplaced
    records: nothing else in the engine opens the file or holds a pysam handle.

    Reads are serialised by `_lock`. A pysam AlignmentFile is not safe for
    concurrent iteration, and two tools fetching at once over one handle would
    corrupt each other's iterators. Serialising costs little — a fetch is
    I/O-bound at ~5 s and all of them share one HTTPS connection anyway — and it
    is what makes reopening the handle on a dropped connection safe.
    """

    _lock = threading.RLock()  # reentrant: a retry re-enters while holding it
    _handle: pysam.AlignmentFile | None = None
    _source: str | None = None
    _retries = 0  # transient faults survived, surfaced in the manifest

    @classmethod
    def _open_locked(cls) -> pysam.AlignmentFile:
        if cls._handle is None:
            if config.LOCAL_BAM:
                cls._source = config.LOCAL_BAM
                cls._handle = pysam.AlignmentFile(config.LOCAL_BAM, "rb")
            else:
                fc = config.DEFAULT_FLOWCELL
                idx = _ensure_index(fc)
                cls._source = config.FLOWCELLS[fc]
                cls._handle = pysam.AlignmentFile(
                    cls._source, "rb", index_filename=str(idx)
                )
        return cls._handle

    @classmethod
    def _discard_locked(cls) -> None:
        """Drop the handle so the next read reopens it.

        After a connection abort the handle is not reusable: htslib has already
        torn down the connection underneath it. Closing can itself raise, which
        is not interesting once we have decided to throw the handle away.
        """
        handle, cls._handle = cls._handle, None
        if handle is not None:
            try:
                handle.close()
            except Exception:  # noqa: BLE001
                pass

    @classmethod
    def handle(cls) -> pysam.AlignmentFile:
        with cls._lock:
            return cls._open_locked()

    @classmethod
    def source(cls) -> str:
        cls.handle()
        return cls._source or "unknown"

    @classmethod
    def stats(cls) -> dict:
        return {"transient_read_retries": cls._retries}

    @classmethod
    def _read(cls, collect):
        """Run `collect(bam)` to completion, retrying a dropped connection.

        `collect` must build its whole result and return it. Anything it built
        before a fault is thrown away and the attempt starts over, because the
        fault arrives part-way through iteration: keeping the partial result
        would silently drop every read after the break. A short answer that
        looks complete is the worst outcome available here, so it is the one
        thing this must not produce.
        """
        for attempt in range(1, TRANSIENT_ATTEMPTS + 1):
            try:
                with cls._lock:
                    return collect(cls._open_locked())
            except Exception as exc:  # noqa: BLE001
                if not _is_transient(exc) or attempt == TRANSIENT_ATTEMPTS:
                    raise
                cls._retries += 1
                pause = TRANSIENT_BACKOFF[attempt - 1]
                log.warning(
                    "transient read fault (%s: %s); discarding partial result, "
                    "reopening and retrying in %.1fs [attempt %d of %d]",
                    type(exc).__name__, exc, pause, attempt + 1, TRANSIENT_ATTEMPTS,
                )
                with cls._lock:
                    cls._discard_locked()
                time.sleep(pause)
        raise AssertionError("unreachable")

    @classmethod
    def fetch(cls, locus: Locus, *, primary_only: bool = True) -> list:
        """Reads overlapping a locus.

        pysam uses 0-based half-open coordinates; loci here are 1-based inclusive.
        """

        def collect(bam):
            out = []
            try:
                it = bam.fetch(locus.chrom, locus.start - 1, locus.end)
            except ValueError as exc:
                raise RegionError(
                    f"{locus.chrom} is not a contig in this BAM ({cls.source()})"
                ) from exc
            for read in it:
                if read.is_unmapped:
                    continue
                if primary_only and (read.is_secondary or read.is_supplementary):
                    continue
                out.append(read)
                if len(out) > config.MAX_READS:
                    # Reads come back ordered by start position, so the position
                    # we reached is how far the ceiling got us. Turning that into
                    # a concrete span is the difference between a refusal a caller
                    # can act on and one it has to guess against.
                    reached = (read.reference_start or locus.start) + 1
                    span = max(reached - locus.start, 1)
                    raise RegionError(
                        f"region has more than {config.MAX_READS:,} overlapping "
                        f"reads, which is the ceiling. The first "
                        f"{config.MAX_READS:,} fell within about {span:,} bp of "
                        f"{locus.chrom}:{locus.start:,}, so ask for a window of "
                        f"that order — e.g. {locus.chrom}:{locus.start:,}-"
                        f"{locus.start + span:,}. Depth here is high, which is why "
                        f"a span well inside the {config.MAX_REGION_BP:,} bp limit "
                        "still exceeds it."
                    )
            return out

        return cls._read(collect)

    @classmethod
    def counts(cls) -> dict:
        """Mapped / unmapped totals straight from the index. Exact and cheap."""

        def collect(bam):
            return {
                "mapped": bam.mapped,
                "unmapped": bam.unmapped,
                "unplaced": bam.nocoordinate,
            }

        return cls._read(collect)

    @classmethod
    def unplaced(cls, limit: int) -> list:
        """Up to `limit` reads that aligned nowhere.

        htslib serves region '*' remotely by seeking to the no-coordinate block
        at the end of the file, so this does not scan the BAM.
        """

        def collect(bam):
            out = []
            for read in bam.fetch("*"):
                out.append(read)
                if len(out) >= limit:
                    break
            return out

        return cls._read(collect)

    @classmethod
    def contigs(cls) -> dict[str, int]:
        return cls._read(lambda bam: dict(zip(bam.references, bam.lengths)))
