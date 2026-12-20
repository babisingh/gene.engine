"""The six Phase 1 tools.

Each returns a plain dict carrying a privacy class (`_class`), so the policy gateway
can decide what may leave the device without inspecting values. Classes:

    public      gene names, coordinates, database facts
    derived     counts, depths, fractions, classifications
    identifying genotypes, sequence, read-level detail  -- never crosses the gateway

Nothing here calls a language model. Every number is computed from the reads
(spec §1, principle 2).
"""

from __future__ import annotations

import statistics
from collections import Counter, defaultdict

from . import annotation, config
from .bam import Locus, Reads, RegionError, parse_locus

PUBLIC, DERIVED, IDENTIFYING = "public", "derived", "identifying"

# Per-site rows beyond this are summarised rather than listed, so a tool result
# cannot blow the egress budget just because someone asked for a big window.
MAX_ROWS = 500


def _envelope(cls: str, **payload) -> dict:
    payload["_class"] = cls
    payload["_manifest"] = {
        "reference": config.REFERENCE,
        "sample": config.MANIFEST["sample"],
        "basecall_model": config.MANIFEST["basecall_model"],
        "source": Reads.source(),
    }
    return payload


def _as_locus(locus: str | Locus) -> Locus:
    return locus if isinstance(locus, Locus) else parse_locus(locus)


def _depth_array(reads: list, locus: Locus) -> list[int]:
    """Per-base depth across the locus, honouring deletions and spliced blocks."""
    n = locus.length
    depth = [0] * n
    off = locus.start - 1
    for read in reads:
        for b_start, b_end in read.get_blocks():  # 0-based half-open
            lo = max(b_start - off, 0)
            hi = min(b_end - off, n)
            for i in range(lo, hi):
                depth[i] += 1
    return depth


def _quantiles(values: list[float], qs=(0.05, 0.25, 0.5, 0.75, 0.95)) -> dict:
    if not values:
        return {}
    s = sorted(values)
    out = {}
    for q in qs:
        idx = min(int(q * (len(s) - 1)), len(s) - 1)
        out[f"p{int(q * 100)}"] = round(s[idx], 2)
    return out


# --------------------------------------------------------------------------
# 1. resolve_locus
# --------------------------------------------------------------------------

def resolve_locus(
    gene: str | None = None,
    feature: str = "gene",
    region: str | None = None,
) -> dict:
    """Turn a gene name or a region string into coordinates."""
    if region and not gene:
        locus = parse_locus(region)
        return _envelope(
            PUBLIC,
            locus=locus.compact,
            pretty=str(locus),
            length_bp=locus.length,
            resolved_from="region string",
        )
    if not gene:
        raise RegionError("give either a gene symbol or a region")

    locus, prov = annotation.lookup(gene, feature)
    return _envelope(
        PUBLIC,
        locus=locus.compact,
        pretty=str(locus),
        length_bp=locus.length,
        resolved_from=f"{prov['symbol']} ({prov['feature']})",
        strand=prov["strand"],
        gene_span=prov["gene_span"],
        annotation_source=prov["source"],
        caveat=prov["caveat"],
    )


# --------------------------------------------------------------------------
# 2. region_summary
# --------------------------------------------------------------------------

def region_summary(locus: str) -> dict:
    """What the reads over a region look like. The first question about anywhere."""
    loc = _as_locus(locus)
    reads = Reads.fetch(loc)
    if not reads:
        return _envelope(
            DERIVED,
            locus=loc.compact,
            read_count=0,
            mean_depth=0.0,
            note="no reads overlap this region — nothing can be said about it",
        )

    depth = _depth_array(reads, loc)
    lengths = [r.query_length or 0 for r in reads]
    mapqs = [r.mapping_quality for r in reads]
    forward = sum(1 for r in reads if not r.is_reverse)
    covered = sum(1 for d in depth if d > 0)

    return _envelope(
        DERIVED,
        locus=loc.compact,
        length_bp=loc.length,
        read_count=len(reads),
        mean_depth=round(sum(depth) / len(depth), 2),
        median_depth=statistics.median(depth),
        min_depth=min(depth),
        max_depth=max(depth),
        bases_with_zero_coverage=len(depth) - covered,
        fraction_covered=round(covered / len(depth), 4),
        read_length={
            "mean": round(statistics.mean(lengths), 1),
            "median": statistics.median(lengths),
            "max": max(lengths),
            **_quantiles([float(x) for x in lengths]),
        },
        mapping_quality={
            "mean": round(statistics.mean(mapqs), 1),
            "median": statistics.median(mapqs),
            "fraction_mapq0": round(sum(1 for q in mapqs if q == 0) / len(mapqs), 4),
        },
        strand_balance=round(forward / len(reads), 3),
    )


# --------------------------------------------------------------------------
# 3. coverage_profile
# --------------------------------------------------------------------------

def coverage_profile(locus: str, window: int = 100) -> dict:
    """Depth in windows across a region — where coverage dips or piles up."""
    loc = _as_locus(locus)
    if window < 1:
        raise RegionError("window must be at least 1 bp")
    reads = Reads.fetch(loc)
    depth = _depth_array(reads, loc)

    bins, pos = [], []
    for i in range(0, len(depth), window):
        chunk = depth[i : i + window]
        bins.append(round(sum(chunk) / len(chunk), 2))
        pos.append(loc.start + i)

    mean = statistics.mean(bins) if bins else 0.0
    cv = (statistics.pstdev(bins) / mean) if bins and mean else 0.0

    out = dict(
        locus=loc.compact,
        window_bp=window,
        n_windows=len(bins),
        mean_depth=round(mean, 2),
        coefficient_of_variation=round(cv, 3),
        zero_coverage_windows=sum(1 for b in bins if b == 0),
    )
    if len(bins) <= MAX_ROWS:
        out["windows"] = [{"start": p, "depth": d} for p, d in zip(pos, bins)]
    else:
        step = len(bins) // MAX_ROWS + 1
        out["windows"] = [
            {"start": pos[i], "depth": bins[i]} for i in range(0, len(bins), step)
        ]
        out["note"] = (
            f"{len(bins):,} windows reduced to {len(out['windows']):,} evenly spaced "
            "samples; ask for a smaller region or larger window for every value"
        )
    return _envelope(DERIVED, **out)


# --------------------------------------------------------------------------
# 4. mappability
# --------------------------------------------------------------------------

def mappability(locus: str) -> dict:
    """Can this region be trusted at all?

    Measured from the person's own reads rather than a generic reference track:
    MAPQ 0 fraction, clipping, supplementary alignments, coverage evenness. That
    is more honest for a BAM-first engine — it reports what *this* data can
    resolve, not what an average genome could.

    A reference mappability track (Umap/Bismap) is a Phase 2 addition and would
    let this distinguish "repetitive in the reference" from "poorly sequenced here".
    """
    loc = _as_locus(locus)
    reads = Reads.fetch(loc, primary_only=False)
    if not reads:
        return _envelope(
            DERIVED,
            locus=loc.compact,
            verdict="no_data",
            reason="no reads overlap this region",
            trustworthy=False,
        )

    primary = [r for r in reads if not (r.is_secondary or r.is_supplementary)]
    supp = sum(1 for r in reads if r.is_supplementary)
    mapq0 = sum(1 for r in primary if r.mapping_quality == 0)

    clipped = total = 0
    for r in primary:
        if not r.cigartuples:
            continue
        for op, length in r.cigartuples:
            if op in (4, 5):  # soft, hard clip
                clipped += length
            if op in (0, 1, 4, 5, 7, 8):
                total += length

    depth = _depth_array(primary, loc)
    mean = statistics.mean(depth) if depth else 0.0
    cv = (statistics.pstdev(depth) / mean) if mean else 0.0

    mapq0_frac = mapq0 / len(primary) if primary else 1.0
    clip_frac = clipped / total if total else 0.0
    supp_frac = supp / len(reads)
    depth_ratio = mean / config.EXPECTED_DEPTH if config.EXPECTED_DEPTH else 1.0

    # Thresholds calibrated against measured control regions in this sample rather
    # than guessed; see config.MAPPABILITY_THRESHOLDS for the measurements.
    T = config.MAPPABILITY_THRESHOLDS
    flags: list[dict] = []

    def check(name, value, fmt, caution, strong, why):
        if value >= strong:
            flags.append({"level": "strong", "metric": name, "note": fmt.format(value) + why})
        elif value >= caution:
            flags.append({"level": "caution", "metric": name, "note": fmt.format(value) + why})

    check("mapq0", mapq0_frac, "{:.1%} of reads have MAPQ 0",
          T["mapq0_caution"], T["mapq0_strong"],
          " — they align equally well somewhere else (baseline here is 0%)")
    check("clipping", clip_frac, "{:.1%} of aligned bases are soft-clipped",
          T["clip_caution"], T["clip_strong"],
          " — the reads disagree with the reference (baseline ~2%)")
    check("coverage_evenness", cv, "coverage is uneven (CV {:.2f})",
          T["cv_caution"], T["cv_strong"], " — baseline ~0.05")
    check("supplementary", supp_frac, "{:.1%} of alignments are supplementary",
          T["supp_caution"], T["supp_strong"], " — reads split across locations")

    if depth_ratio >= T["depth_excess_strong"]:
        flags.append({"level": "strong", "metric": "depth_excess",
                      "note": f"depth is {depth_ratio:.1f}x the genome baseline — "
                              "the hallmark of collapsed repeats piling reads up here"})
    elif depth_ratio >= T["depth_excess_caution"]:
        flags.append({"level": "caution", "metric": "depth_excess",
                      "note": f"depth is {depth_ratio:.1f}x the genome baseline"})
    elif depth_ratio <= T["depth_low_strong"]:
        flags.append({"level": "strong", "metric": "depth_low",
                      "note": f"depth is only {depth_ratio:.1f}x the genome baseline"})
    elif depth_ratio <= T["depth_low_caution"]:
        flags.append({"level": "caution", "metric": "depth_low",
                      "note": f"depth is {depth_ratio:.1f}x the genome baseline"})

    strong = sum(1 for f in flags if f["level"] == "strong")
    caution = sum(1 for f in flags if f["level"] == "caution")
    if strong or caution >= 2:
        verdict = "unreliable"
    elif caution:
        verdict = "caution"
    else:
        verdict = "reliable"

    return _envelope(
        DERIVED,
        locus=loc.compact,
        verdict=verdict,
        trustworthy=verdict == "reliable",
        reasons=[f["note"] for f in flags]
        or ["no red flags in read placement, clipping, evenness or depth"],
        flags=flags,
        fraction_mapq0=round(mapq0_frac, 4),
        fraction_clipped_bases=round(clip_frac, 4),
        fraction_supplementary=round(supp_frac, 4),
        coverage_cv=round(cv, 3),
        mean_depth=round(mean, 2),
        depth_vs_genome_baseline=round(depth_ratio, 2),
        method=(
            "empirical, from this sample's own reads, with thresholds calibrated on "
            "control regions; not a reference mappability track. A Umap/Bismap track "
            "in Phase 2 would separate 'repetitive in the reference' from 'poorly "
            "sequenced in this sample'."
        ),
    )


# --------------------------------------------------------------------------
# 5. methylation_profile
# --------------------------------------------------------------------------

def methylation_profile(
    locus: str, context: str = "CpG", min_depth: int = 5
) -> dict:
    """Modification fractions per site, from the MM/ML tags in the reads.

    Nanopore calls these during basecalling, so they cost nothing extra and exist
    at every covered site, not only where a variant was called. This is the part
    a variant-list platform structurally cannot offer.

    Two assumptions, stated because they matter:

    1. A modified C on a read aligned to the reverse strand is attributed to the
       forward-strand C of the same CpG dyad (ref position - 1). This shift applies
       to cytosine modifications only — an adenine modification has no dyad partner.
    2. `context` filters by canonical base, not by actual sequence context, because
       the engine has no reference sequence loaded. 'CpG' therefore means "cytosine
       modifications", which for a CpG-trained basecaller is the same set.

    Phase 2 should cross-check both against modkit.

    Note: this data carries 6mA calls as well as 5mC/5hmC, beyond what the read
    group's `modbase_models` string advertises. They are reported, not hidden.
    """
    loc = _as_locus(locus)
    reads = Reads.fetch(loc)

    want = (context or "CpG").lower()
    if want in ("cpg", "c", "5mc", "methylation"):
        bases = {"C"}
    elif want in ("6ma", "a", "adenine"):
        bases = {"A"}
    elif want in ("all", "any", "*"):
        bases = {"A", "C", "G", "T"}
    else:
        raise RegionError(
            f"unknown context {context!r}; use 'CpG', '6mA' or 'all'"
        )

    # site -> (canonical, mod_code) -> [probabilities]
    sites: dict[int, dict[tuple[str, str], list[float]]] = defaultdict(
        lambda: defaultdict(list)
    )
    mods_seen: Counter = Counter()
    mods_skipped: Counter = Counter()
    reads_with_calls = 0

    for read in reads:
        mod = read.modified_bases
        if not mod:
            continue
        reads_with_calls += 1
        qpos_to_ref = {q: r for q, r in read.get_aligned_pairs(matches_only=True)}
        for key, calls in mod.items():
            canonical = str(key[0])
            code = key[2]
            code = chr(code) if isinstance(code, int) else str(code)
            if canonical not in bases:
                mods_skipped[config.MOD_NAMES.get(code, code)] += len(calls)
                continue
            mods_seen[code] += len(calls)
            # CpG dyad folding applies to cytosine only.
            shift = -1 if (read.is_reverse and canonical == "C") else 0
            for qpos, qual in calls:
                ref = qpos_to_ref.get(qpos)
                if ref is None:
                    continue
                site = ref + shift + 1  # to 1-based
                if not (loc.start <= site <= loc.end):
                    continue
                sites[site][(canonical, code)].append((qual + 0.5) / 256.0)

    if not sites:
        return _envelope(
            DERIVED,
            locus=loc.compact,
            context=context,
            distinct_positions=0,
            n_rows=0,
            reads_examined=len(reads),
            note=(
                "no modification calls matching this context — either no coverage, "
                "no MM/ML tags, or the requested base carries no calls here"
            ),
        )

    rows = []
    for site in sorted(sites):
        for (canonical, code), probs in sites[site].items():
            if len(probs) < min_depth:
                continue
            n_mod = sum(1 for p in probs if p >= 0.5)
            rows.append(
                {
                    "pos": site,
                    "base": canonical,
                    "mod": config.MOD_NAMES.get(code, code),
                    "calls": len(probs),
                    "modified": n_mod,
                    "fraction": round(n_mod / len(probs), 3),
                    "mean_prob": round(statistics.mean(probs), 3),
                }
            )

    by_mod: dict[str, list[float]] = defaultdict(list)
    for r in rows:
        by_mod[r["mod"]].append(r["fraction"])

    out = dict(
        locus=loc.compact,
        context=context,
        distinct_positions=len({r["pos"] for r in rows}),
        n_rows=len(rows),
        min_depth=min_depth,
        reads_examined=len(reads),
        reads_with_modification_calls=reads_with_calls,
        modification_types={
            config.MOD_NAMES.get(c, c): n for c, n in mods_seen.most_common()
        },
        modification_types_excluded={
            m: n for m, n in mods_skipped.most_common()
        }
        or None,
        summary={
            mod: {
                "sites": len(fr),
                "mean_fraction": round(statistics.mean(fr), 3),
                "median_fraction": round(statistics.median(fr), 3),
                "sites_above_50pct": sum(1 for f in fr if f >= 0.5),
            }
            for mod, fr in by_mod.items()
        },
    )
    if len(rows) <= MAX_ROWS:
        out["sites"] = rows
    else:
        step = len(rows) // MAX_ROWS + 1
        out["sites"] = rows[::step]
        out["note"] = (
            f"{len(rows):,} sites reduced to {len(out['sites']):,} evenly spaced "
            "samples; narrow the region for every site"
        )
    return _envelope(DERIVED, **out)


# --------------------------------------------------------------------------
# 6. phase_region
# --------------------------------------------------------------------------

MIN_HET_DEPTH = 10
MIN_ALLELE_FRACTION = 0.25
MIN_LINKING_READS = 5
MIN_AGREEMENT = 0.80
MAX_HET_SITES = 200


def phase_region(locus: str) -> dict:
    """Read-backed phasing: which variants sit on the same physical molecule.

    This BAM has no HP tags, so phasing is done here from the reads. Long reads
    make it tractable — a 55 kb read links dozens of heterozygous sites directly,
    with no statistical imputation.

    Deliberately simple: candidate heterozygous sites from the pileup, then a
    greedy two-colouring of reads by allele agreement. It is not a substitute for
    longphase or WhatsHap, and says so in `method`.
    """
    loc = _as_locus(locus)
    reads = Reads.fetch(loc)
    if len(reads) < MIN_HET_DEPTH:
        return _envelope(
            DERIVED,
            locus=loc.compact,
            phased=False,
            reason=f"only {len(reads)} reads here; need at least {MIN_HET_DEPTH}",
        )

    # Pass 1 — allele at each reference position, per read.
    per_read: dict[str, dict[int, str]] = {}
    counts: dict[int, Counter] = defaultdict(Counter)
    for read in reads:
        if not read.query_sequence:
            continue
        seq = read.query_sequence
        quals = read.query_qualities
        alleles: dict[int, str] = {}
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            if rpos is None or not (loc.start - 1 <= rpos < loc.end):
                continue
            if quals is not None and quals[qpos] < 10:
                continue
            base = seq[qpos].upper()
            if base not in "ACGT":
                continue
            alleles[rpos] = base
            counts[rpos][base] += 1
        if alleles:
            per_read[read.query_name] = alleles

    # Candidate heterozygous sites.
    hets: list[int] = []
    for pos, c in counts.items():
        total = sum(c.values())
        if total < MIN_HET_DEPTH:
            continue
        top = c.most_common(2)
        if len(top) < 2:
            continue
        if top[1][1] / total >= MIN_ALLELE_FRACTION:
            hets.append(pos)
    hets.sort()
    if len(hets) > MAX_HET_SITES:
        step = len(hets) // MAX_HET_SITES + 1
        hets = hets[::step]

    if len(hets) < 2:
        return _envelope(
            DERIVED,
            locus=loc.compact,
            phased=False,
            heterozygous_sites=len(hets),
            reason=(
                "fewer than two heterozygous sites here — nothing to phase. "
                "This region may simply be homozygous."
            ),
            method="read-backed, greedy two-colouring",
        )

    site_alleles = {p: [a for a, _ in counts[p].most_common(2)] for p in hets}

    # Pass 2 — greedy phasing, extending a block while reads keep agreeing.
    assignment: dict[str, int] = {}  # read -> 0 or 1
    blocks: list[dict] = []
    current: list[int] = []
    confidences: list[float] = []

    def close_block():
        if len(current) >= 2:
            blocks.append(
                {
                    "start": current[0] + 1,
                    "end": current[-1] + 1,
                    "n_het_sites": len(current),
                    "span_bp": current[-1] - current[0] + 1,
                    "mean_agreement": round(statistics.mean(confidences), 3)
                    if confidences
                    else None,
                }
            )
        current.clear()
        confidences.clear()

    for pos in hets:
        a0, a1 = site_alleles[pos]
        carriers = {
            rid: al.get(pos) for rid, al in per_read.items() if pos in al
        }
        carriers = {r: b for r, b in carriers.items() if b in (a0, a1)}
        if not current:
            for rid, base in carriers.items():
                assignment[rid] = 0 if base == a0 else 1
            current.append(pos)
            continue

        linking = {r: b for r, b in carriers.items() if r in assignment}
        if len(linking) < MIN_LINKING_READS:
            close_block()
            for rid, base in carriers.items():
                assignment[rid] = 0 if base == a0 else 1
            current.append(pos)
            continue

        same = sum(
            1
            for r, b in linking.items()
            if (assignment[r] == 0) == (b == a0)
        )
        agreement = max(same, len(linking) - same) / len(linking)
        if agreement < MIN_AGREEMENT:
            close_block()
            for rid, base in carriers.items():
                assignment[rid] = 0 if base == a0 else 1
            current.append(pos)
            continue

        flip = same < len(linking) - same
        for rid, base in carriers.items():
            if rid not in assignment:
                hap = 0 if base == a0 else 1
                assignment[rid] = 1 - hap if flip else hap
        current.append(pos)
        confidences.append(agreement)

    close_block()

    hap_counts = Counter(assignment.values())
    return _envelope(
        DERIVED,
        locus=loc.compact,
        phased=bool(blocks),
        heterozygous_sites=len(hets),
        n_blocks=len(blocks),
        blocks=blocks[:MAX_ROWS],
        largest_block_bp=max((b["span_bp"] for b in blocks), default=0),
        reads_assigned=len(assignment),
        reads_total=len(reads),
        haplotype_read_counts={
            "hap1": hap_counts.get(0, 0),
            "hap2": hap_counts.get(1, 0),
        },
        method=(
            "read-backed greedy two-colouring over pileup heterozygous sites; "
            "not a substitute for longphase/WhatsHap — use those for anything "
            "that matters"
        ),
        thresholds={
            "min_het_depth": MIN_HET_DEPTH,
            "min_allele_fraction": MIN_ALLELE_FRACTION,
            "min_linking_reads": MIN_LINKING_READS,
            "min_agreement": MIN_AGREEMENT,
        },
    )


TOOLS = {
    "resolve_locus": resolve_locus,
    "region_summary": region_summary,
    "coverage_profile": coverage_profile,
    "mappability": mappability,
    "methylation_profile": methylation_profile,
    "phase_region": phase_region,
}
