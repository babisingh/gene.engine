"""Access to the aligned reads.

The BAM is the product (decisions.md D-001), so this is the only module that opens
it and everything else goes through here.

Remote BAMs are read over HTTPS range requests with the index cached locally. That
caching is not an optimisation detail: without it htslib re-fetches 47 MB per query
and a lookup takes ~55 s instead of ~5 s. Measured, see PROGRESS.md.
"""

from __future__ import annotations

import re
import threading
import urllib.request
from dataclasses import dataclass
from pathlib import Path

import pysam

from . import config

_REGION_RE = re.compile(r"^(?P<chrom>[\w.]+):(?P<start>[\d,]+)-(?P<end>[\d,]+)$")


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
            f"could not read {text!r} as a region; expected chrom:start-end"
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


def _ensure_index(flowcell: str) -> Path:
    """Fetch the .bai once and keep it. See module docstring for why."""
    config.INDEX_CACHE.mkdir(parents=True, exist_ok=True)
    path = config.INDEX_CACHE / f"{flowcell}.bam.bai"
    if not path.exists():
        url = config.FLOWCELLS[flowcell] + ".bai"
        tmp = path.with_suffix(".bai.partial")
        with urllib.request.urlopen(url) as resp, open(tmp, "wb") as out:
            while chunk := resp.read(1 << 20):
                out.write(chunk)
        tmp.rename(path)
    return path


class Reads:
    """One open handle on the aligned reads, local or remote."""

    _lock = threading.Lock()
    _handle: pysam.AlignmentFile | None = None
    _source: str | None = None

    @classmethod
    def handle(cls) -> pysam.AlignmentFile:
        with cls._lock:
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
    def source(cls) -> str:
        cls.handle()
        return cls._source or "unknown"

    @classmethod
    def fetch(cls, locus: Locus, *, primary_only: bool = True) -> list:
        """Reads overlapping a locus.

        pysam uses 0-based half-open coordinates; loci here are 1-based inclusive.
        """
        bam = cls.handle()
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
                raise RegionError(
                    f"region has more than {config.MAX_READS:,} reads; "
                    "ask for a smaller window"
                )
        return out

    @classmethod
    def contigs(cls) -> dict[str, int]:
        bam = cls.handle()
        return dict(zip(bam.references, bam.lengths))
