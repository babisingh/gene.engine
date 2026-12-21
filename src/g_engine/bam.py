"""Access to the aligned reads.

The BAM is the product (decisions.md D-001), so this is the only module that opens
it and everything else goes through here.

Remote BAMs are read over HTTPS range requests with the index cached locally. That
caching is not an optimisation detail: without it htslib re-fetches 47 MB per query
and a lookup takes ~55 s instead of ~5 s. Measured, see PROGRESS.md.
"""

from __future__ import annotations

import difflib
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
    if locus.end > length:
        clamped = Locus(locus.chrom, locus.start, length)
        return clamped, (
            f"requested end {locus.end:,} is past the end of {locus.chrom} "
            f"({length:,} bp); the region was clamped to {clamped}. Figures "
            "below describe the clamped region only."
        )
    return locus, None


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
                # Reads come back ordered by start position, so the position we
                # reached is how far the ceiling got us. Turning that into a
                # concrete span is the difference between a refusal a caller can
                # act on and one it has to guess against.
                reached = (read.reference_start or locus.start) + 1
                span = max(reached - locus.start, 1)
                raise RegionError(
                    f"region has more than {config.MAX_READS:,} overlapping "
                    f"reads, which is the ceiling. The first {config.MAX_READS:,} "
                    f"fell within about {span:,} bp of {locus.chrom}:"
                    f"{locus.start:,}, so ask for a window of that order — e.g. "
                    f"{locus.chrom}:{locus.start:,}-{locus.start + span:,}. "
                    "Depth here is high, which is why a span well inside the "
                    f"{config.MAX_REGION_BP:,} bp limit still exceeds it."
                )
        return out

    @classmethod
    def contigs(cls) -> dict[str, int]:
        bam = cls.handle()
        return dict(zip(bam.references, bam.lengths))
