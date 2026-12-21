"""The Phase 1 tools.

Each returns a plain dict carrying a privacy class (`_class`), so the policy gateway
can decide what may leave the device without inspecting values. Classes:

    public      gene names, coordinates, database facts
    derived     counts, depths, fractions, classifications
    identifying genotypes, sequence, read-level detail  -- never crosses the gateway

Nothing here calls a language model. Every number is computed from the reads
(spec §1, principle 2).

A blind test of this catalogue (evals/blind-test-report.md) found three ways the
tools could be confidently wrong. All three are fixed here and the fixes are
commented where they live, because each one was a case of a plausible-looking
number with a wrong method behind it — the failure mode this engine exists to
avoid.
"""

from __future__ import annotations

import statistics
from collections import Counter, defaultdict
from typing import Callable

from . import annotation, config, reference
from .bam import Locus, Reads, RegionError, parse_locus, resolve_bounds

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


def _region(locus: str | Locus) -> tuple[Locus, dict]:
    """Parse a locus and check it against the BAM header before reading anything.

    Returns the locus to actually use plus any fields the caller must surface —
    a clamped region announces itself rather than quietly answering a different
    question than the one asked.
    """
    loc = locus if isinstance(locus, Locus) else parse_locus(locus)
    loc, note = resolve_bounds(loc)
    return loc, ({"clamped": note} if note else {})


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


def _quantiles(values: list[float], qs=(0.05, 0.25, 0.75, 0.95)) -> dict:
    """Nearest-rank quantiles. 0.5 is deliberately absent: `median` is reported
    separately by `statistics.median`, and having both produced two slightly
    different values for the same quantity."""
    if not values:
        return {}
    s = sorted(values)
    out = {}
    for q in qs:
        idx = min(int(q * (len(s) - 1)), len(s) - 1)
        out[f"p{int(q * 100)}"] = round(s[idx], 2)
    return out


# MAPQ below this counts as "could be somewhere else". Exactly 0 is not enough:
# minimap2 assigns MAPQ 1-3 to a read with a near-tied secondary alignment, so a
# region where every read is ambiguous can show 0% MAPQ-0. Measured on
# chr1:123,000,000-123,010,000 (alpha satellite): 177 reads at MAPQ 1, none at 0.
MAPQ_AMBIGUOUS = 10


def _mapq_stats(mapqs: list[int]) -> dict:
    """Mean, median, and the shape of the distribution.

    The histogram exists because mean/median/fraction-at-zero can all look
    acceptable while every read in the region sits at MAPQ 1.
    """
    if not mapqs:
        return {}
    n = len(mapqs)
    buckets = Counter()
    for q in mapqs:
        if q == 0:
            buckets["0"] += 1
        elif q < 10:
            buckets["1-9"] += 1
        elif q < 30:
            buckets["10-29"] += 1
        elif q < 60:
            buckets["30-59"] += 1
        else:
            buckets["60"] += 1
    return {
        "mean": round(statistics.mean(mapqs), 1),
        "median": statistics.median(mapqs),
        "fraction_mapq0": round(sum(1 for q in mapqs if q == 0) / n, 4),
        "fraction_below_10": round(
            sum(1 for q in mapqs if q < MAPQ_AMBIGUOUS) / n, 4
        ),
        "histogram": {k: buckets.get(k, 0) for k in ("0", "1-9", "10-29", "30-59", "60")},
    }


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
        loc, extra = _region(region)
        return _envelope(
            PUBLIC,
            locus=loc.compact,
            pretty=str(loc),
            length_bp=loc.length,
            resolved_from="region string",
            **extra,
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
    loc, extra = _region(locus)
    reads = Reads.fetch(loc)
    if not reads:
        return _envelope(
            DERIVED,
            locus=loc.compact,
            read_count=0,
            mean_depth=0.0,
            note=(
                "no reads overlap this region. The coordinates are valid, so "
                "this is a real absence of coverage rather than a bad request — "
                "but absence of reads is not by itself evidence of a deletion. "
                "Call reference_composition on this locus before saying what it "
                "means: if GRCh38 carries an assembly gap here, no read could "
                "have aligned and the absence says nothing about this person."
            ),
            **extra,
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
        # Same statistics mappability judges, so the two tools cannot disagree.
        mapping_quality=_mapq_stats(mapqs),
        strand_balance=round(forward / len(reads), 3),
        depth_note=(
            "min_depth and max_depth are per-base. coverage_profile reports "
            "window means, which smooth single-base dips — the two will differ "
            "and both are correct at their own resolution."
        ),
        **extra,
    )


# --------------------------------------------------------------------------
# 3. coverage_profile
# --------------------------------------------------------------------------

def coverage_profile(locus: str, window: int = 100) -> dict:
    """Depth in windows across a region — where coverage dips or piles up."""
    loc, extra = _region(locus)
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
        cv_note=(
            f"CV is computed over {window:,} bp windows and is not comparable "
            "across calls with different window sizes — a smaller window always "
            "gives a larger CV."
        ),
        zero_coverage_windows=sum(1 for b in bins if b == 0),
    )
    if len(bins) <= MAX_ROWS:
        out["rows_are_adjacent"] = True
        out["row_stride_bp"] = window
        out["windows"] = [{"start": p, "depth": d} for p, d in zip(pos, bins)]
    else:
        step = len(bins) // MAX_ROWS + 1
        out["windows"] = [
            {"start": pos[i], "depth": bins[i]} for i in range(0, len(bins), step)
        ]
        # Stride belongs in the payload, not only in prose: anything that plots
        # these rows would otherwise treat a 1-in-N sample as a continuous profile.
        out["rows_are_adjacent"] = False
        out["row_stride_bp"] = window * step
        out["note"] = (
            f"{len(bins):,} windows reduced to {len(out['windows']):,} samples "
            f"spaced {window * step:,} bp apart — rows are NOT adjacent. Ask for "
            "a smaller region or larger window for every value."
        )
    return _envelope(DERIVED, **out, **extra)


# --------------------------------------------------------------------------
# 4. mappability
# --------------------------------------------------------------------------

def mappability(locus: str) -> dict:
    """Can this region be trusted at all?

    Measured from the person's own reads rather than a generic reference track:
    ambiguous read placement, clipping, supplementary alignments, coverage
    evenness, depth against the genome baseline. That is more honest for a
    BAM-first engine — it reports what *this* data can resolve, not what an
    average genome could.

    What it cannot know is reported too, in `cannot_distinguish`. The flags are
    observations; the causes are the narrator's to weigh. An earlier version
    asserted mechanisms ("the hallmark of collapsed repeats") that were simply
    wrong on chrM and chrY, where high and low depth are ordinary biology.

    A reference mappability track (Umap/Bismap) is a Phase 2 addition and would
    let this distinguish "repetitive in the reference" from "poorly sequenced here".
    """
    loc, extra = _region(locus)
    reads = Reads.fetch(loc, primary_only=False)
    if not reads:
        return _envelope(
            DERIVED,
            locus=loc.compact,
            verdict="no_data",
            reason="no reads overlap this region",
            trustworthy=False,
            **extra,
        )

    primary = [r for r in reads if not (r.is_secondary or r.is_supplementary)]
    supp = sum(1 for r in reads if r.is_supplementary)
    mapqs = [r.mapping_quality for r in primary]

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

    mq = _mapq_stats(mapqs)
    # The gate is "could be somewhere else", not "is formally unplaceable".
    ambiguous_frac = mq.get("fraction_below_10", 1.0) if primary else 1.0
    mapq0_frac = mq.get("fraction_mapq0", 1.0) if primary else 1.0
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

    check("ambiguous_placement", ambiguous_frac,
          "{:.1%} of reads have MAPQ below 10",
          T["mapq_lt10_caution"], T["mapq_lt10_strong"],
          " — the aligner could not place them confidently (baseline here is 0%)")
    check("clipping", clip_frac, "{:.1%} of aligned bases are soft-clipped",
          T["clip_caution"], T["clip_strong"],
          " — the reads and the reference do not agree over those bases "
          "(baseline ~2%)")
    check("coverage_evenness", cv, "per-base coverage is uneven (CV {:.2f})",
          T["cv_caution"], T["cv_strong"], " — baseline ~0.05")
    check("supplementary", supp_frac, "{:.1%} of alignments are supplementary",
          T["supp_caution"], T["supp_strong"], " — reads align in more than one piece")

    if depth_ratio >= T["depth_excess_strong"]:
        flags.append({"level": "strong", "metric": "depth_excess",
                      "note": f"depth is {depth_ratio:.1f}x the genome baseline"})
    elif depth_ratio >= T["depth_excess_caution"]:
        flags.append({"level": "caution", "metric": "depth_excess",
                      "note": f"depth is {depth_ratio:.1f}x the genome baseline"})
    elif depth_ratio <= T["depth_low_strong"]:
        flags.append({"level": "strong", "metric": "depth_low",
                      "note": f"depth is {depth_ratio:.1f}x the genome baseline"})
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

    # Context this tool has no model for. Named explicitly so a narrator can
    # override a flag instead of repeating a false cause.
    cannot = [
        "whether unusual depth is a collapsed repeat, a copy-number difference "
        "in this person, or the normal copy number of this sequence",
        "ploidy — one copy is expected on chrX and chrY in a male sample, so "
        "'depth_low' there is not a defect",
        "organelle copy number — chrM carries hundreds of copies per cell, so "
        "high depth there is expected",
        "whether clipping means a structural difference, a mapping artefact, or "
        "an artificial breakpoint such as the linearisation of the circular "
        "mitochondrial genome",
    ]
    if loc.chrom in ("chrM", "chrMT", "MT", "M"):
        cannot.insert(0, "NOTE: this is the mitochondrial genome — high depth "
                         "and end-clipping are expected here and the flags above "
                         "should not be read as mapping defects")
    if loc.chrom in ("chrX", "chrY", "X", "Y"):
        cannot.insert(0, f"NOTE: this is {loc.chrom} — in a male sample one copy "
                         "is expected, so roughly half the autosomal depth is "
                         "normal, not a defect")

    # Some of what this tool cannot work out from reads alone, the reference can
    # answer outright. Where it does, say so and drop the corresponding
    # disclaimer — an honest "cannot distinguish" becomes evasive once the
    # information is actually available.
    ref_context = None
    explains: list[str] = []
    if reference.available():
        comp = reference.summary(loc)
        gap_f = comp["assembly_gap"]["fraction"]
        cent_f = comp["centromere"]["fraction"]
        sd_f = comp["segmental_duplication"]["fraction"]
        sd_max = comp["segmental_duplication"]["max_identity"]
        ref_context = {
            "assembly_gap_fraction": gap_f,
            "centromere_fraction": cent_f,
            "segmental_duplication_fraction": sd_f,
            "max_paralogue_identity": sd_max,
            "closest_paralogue": (
                comp["segmental_duplication"]["paralogues"][0]["partner"]
                if comp["segmental_duplication"]["paralogues"]
                else None
            ),
        }
        if sd_f > 0.5 and sd_max:
            explains.append(
                f"{sd_f:.0%} of this window is segmental duplication at up to "
                f"{sd_max:.1%} identity to "
                f"{ref_context['closest_paralogue']}. Low MAPQ here is the "
                "aligner choosing between near-identical copies in the "
                "reference, and excess depth is those copies collapsed — both "
                "are properties of GRCh38, not of this sequencing run."
            )
            cannot = [
                c for c in cannot
                if not c.startswith("whether unusual depth is a collapsed repeat")
            ]
        if cent_f > 0.5:
            explains.append(
                f"{cent_f:.0%} of this window is centromere model sequence. It "
                "is modelled rather than resolved in GRCh38, so poor alignment "
                "is expected by construction. T2T-CHM13 resolves it (D-002)."
            )
        if gap_f > 0.01:
            explains.append(
                f"{gap_f:.0%} of this window is assembly gap, where no read can "
                "align at all. Metrics above describe only the "
                f"{comp['resolvable_bp']:,} bp that are not gap."
            )

    return _envelope(
        DERIVED,
        locus=loc.compact,
        verdict=verdict,
        trustworthy=verdict == "reliable",
        reasons=[f["note"] for f in flags]
        or ["no red flags in read placement, clipping, evenness or depth"],
        flags=flags,
        fraction_mapq_below_10=round(ambiguous_frac, 4),
        fraction_mapq0=round(mapq0_frac, 4),
        mapq_histogram=mq.get("histogram", {}),
        fraction_clipped_bases=round(clip_frac, 4),
        fraction_supplementary=round(supp_frac, 4),
        coverage_cv=round(cv, 3),
        mean_depth=round(mean, 2),
        depth_vs_genome_baseline=round(depth_ratio, 2),
        reference_context=ref_context,
        reference_explains=explains or None,
        cannot_distinguish=cannot,
        method=(
            "empirical, from this sample's own reads, with thresholds calibrated "
            "on control regions; not a reference mappability track. The placement "
            "metric counts MAPQ < 10 rather than MAPQ 0, because minimap2 gives "
            "1-3 to near-tied alignments. A Umap/Bismap track in Phase 2 would "
            "separate 'repetitive in the reference' from 'poorly sequenced in "
            "this sample'."
        ),
        **extra,
    )


# --------------------------------------------------------------------------
# 5. methylation_profile
# --------------------------------------------------------------------------

# How a modification call is turned into a site, and why each step is needed.
#
# 1. pysam reports modification positions in the coordinates of the *stored*
#    read sequence, which is reference-oriented. On a reverse-strand read the
#    called cytosine therefore appears as a G at that position (verified against
#    these reads: 30/30 sampled calls on reverse reads sit on a G, 30/30 on
#    forward reads sit on a C).
# 2. A modified C on a reverse read belongs to the forward-strand C of the same
#    CpG dyad, one base earlier. Hence the -1 reference shift, for cytosine only
#    — an adenine modification has no dyad partner.
# 3. CpG context is then a property of the molecule: the dyad's C must be
#    followed by a G. On a forward read that is seq[q+1] == "G"; on a reverse
#    read the dyad's C is seq[q-1] and the test is seq[q-1] == "C".
#
# Step 3 is the fix for the blind test's most dangerous finding. These reads
# carry an all-context cytosine model (MM:Z:C+m, not CG+m), so filtering by
# canonical base alone returns every cytosine in the window — about one per
# 2.8 bp, three to six times real CpG density — and dilutes any CpG-island
# measurement across cytosines that are never methylated in somatic DNA.

_CYTOSINE_CONTEXTS = {"cpg", "cg"}
_ALL_CYTOSINE = {"c", "cytosine", "5mc", "methylation", "any_c"}
_ADENINE = {"6ma", "a", "adenine"}
_EVERYTHING = {"all", "any", "*"}


def _parse_context(context: str) -> tuple[set[str], bool, str]:
    """-> (canonical bases to keep, restrict to CpG dyads, label)"""
    want = (context or "CpG").strip().lower()
    if want in _CYTOSINE_CONTEXTS:
        return {"C"}, True, "CpG"
    if want in _ALL_CYTOSINE:
        return {"C"}, False, "any_C"
    if want in _ADENINE:
        return {"A"}, False, "6mA"
    if want in _EVERYTHING:
        return {"A", "C", "G", "T"}, False, "all"
    raise RegionError(
        f"unknown context {context!r}. Use 'CpG' (cytosines in a CG "
        "dinucleotide — what people usually mean by methylation), 'any_C' "
        "(every cytosine, all-context), '6mA', or 'all'."
    )


def _is_cpg(seq: str, q: int, reverse: bool) -> bool:
    """Is this call's cytosine followed by a G on the molecule itself?"""
    if reverse:
        return q > 0 and seq[q] == "G" and seq[q - 1] == "C"
    return q + 1 < len(seq) and seq[q] == "C" and seq[q + 1] == "G"


def _collect_calls(
    reads: list,
    loc: Locus,
    bases: set[str],
    cpg_only: bool,
    group_of: Callable[[object], str | None] | None = None,
) -> dict:
    """Walk the MM/ML tags once and bin the calls by group and site.

    `group_of` lets a caller split the same pass by haplotype; reads it returns
    None for are dropped. Counts are region-scoped throughout: an earlier version
    tallied `modification_types` across each whole ~23 kb read while reporting
    sites for the window only, which produced 198,745 "5mC calls" in a 101 bp
    window.
    """
    groups: dict[str, dict[int, dict[tuple[str, str], list[float]]]] = defaultdict(
        lambda: defaultdict(lambda: defaultdict(list))
    )
    mods_seen: Counter = Counter()
    mods_skipped: Counter = Counter()
    non_cpg_dropped = 0
    reads_with_calls = 0
    group_reads: Counter = Counter()

    for read in reads:
        mod = read.modified_bases
        if not mod:
            continue
        seq = read.query_sequence
        if not seq:
            continue
        group = "" if group_of is None else group_of(read)
        if group is None:
            continue
        reads_with_calls += 1
        group_reads[group] += 1
        q2r = {q: r for q, r in read.get_aligned_pairs(matches_only=True)}
        for key, calls in mod.items():
            canonical = str(key[0])
            reverse = key[1] == 1
            code = key[2]
            code = chr(code) if isinstance(code, int) else str(code)
            name = config.MOD_NAMES.get(code, code)
            keep_base = canonical in bases
            shift = -1 if (reverse and canonical == "C") else 0
            for qpos, qual in calls:
                ref = q2r.get(qpos)
                if ref is None:
                    continue
                site = ref + shift + 1  # to 1-based
                if not (loc.start <= site <= loc.end):
                    continue
                if not keep_base:
                    mods_skipped[name] += 1
                    continue
                if cpg_only and canonical == "C" and not _is_cpg(seq, qpos, reverse):
                    non_cpg_dropped += 1
                    continue
                mods_seen[code] += 1
                groups[group][site][(canonical, code)].append((qual + 0.5) / 256.0)

    return {
        "groups": groups,
        "mods_seen": mods_seen,
        "mods_skipped": mods_skipped,
        "non_cpg_dropped": non_cpg_dropped,
        "reads_with_calls": reads_with_calls,
        "group_reads": group_reads,
    }


def _rows_for(sites: dict, min_depth: int) -> list[dict]:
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
    return rows


def _summarise(rows: list[dict]) -> dict:
    by_mod: dict[str, list[float]] = defaultdict(list)
    for r in rows:
        by_mod[r["mod"]].append(r["fraction"])
    return {
        mod: {
            "sites": len(fr),
            "mean_fraction": round(statistics.mean(fr), 3),
            "median_fraction": round(statistics.median(fr), 3),
            "sites_above_50pct": sum(1 for f in fr if f >= 0.5),
        }
        for mod, fr in by_mod.items()
    }


def _6ma_caveat(summary: dict) -> str | None:
    """6mA is reported because it is in the data, but it is almost certainly not
    a measurement. The read group declares a 5mC/5hmC model only, and genomic 6mA
    in humans is vanishingly rare; most reported signal is artefact."""
    if "6mA" not in summary:
        return None
    return (
        "6mA calls are present in the MM tags even though this BAM's read group "
        f"declares only {config.MANIFEST['modbase_model']}, which does not produce "
        "them. Human genomic 6mA is vanishingly rare and most reported signal is "
        "artefact or cross-talk from the cytosine model. Treat these fractions as "
        "unexplained provenance, not as a measurement, until reconciled against "
        "modkit and the basecaller's actual configuration."
    )


def methylation_profile(
    locus: str,
    context: str = "CpG",
    min_depth: int = 5,
    summary_only: bool = False,
) -> dict:
    """Modification fractions per site, from the MM/ML tags in the reads.

    Nanopore calls these during basecalling, so they cost nothing extra and exist
    at every covered site, not only where a variant was called. This is the part
    a variant-list platform structurally cannot offer.

    `context` defaults to 'CpG', which now means what it says: cytosines sitting
    in a CG dinucleotide on the molecule itself. Pass 'any_C' for the
    all-context cytosine calls the basecaller actually emits, '6mA', or 'all'.
    CpG context is read from the reads, not from a reference FASTA, so a site is
    judged by the sequence of the molecules that cover it — which also means
    this cannot report CpGs with no coverage. A local reference in Phase 2 would
    give the denominator for those.
    """
    loc, extra = _region(locus)
    reads = Reads.fetch(loc)
    bases, cpg_only, label = _parse_context(context)

    got = _collect_calls(reads, loc, bases, cpg_only)
    sites = got["groups"].get("", {})

    if not sites:
        return _envelope(
            DERIVED,
            locus=loc.compact,
            context=label,
            distinct_positions=0,
            n_rows=0,
            reads_examined=len(reads),
            non_cpg_calls_excluded=got["non_cpg_dropped"] or None,
            note=(
                "no modification calls matching this context — either no "
                "coverage, no MM/ML tags, or no site here matches the requested "
                "context"
            ),
            **extra,
        )

    rows = _rows_for(sites, min_depth)
    summary = _summarise(rows)

    out = dict(
        locus=loc.compact,
        context=label,
        context_definition=(
            "cytosines in a CG dinucleotide, read from the aligned molecules"
            if cpg_only
            else f"all calls on canonical base(s) {''.join(sorted(bases))}, "
            "with no sequence-context restriction"
        ),
        distinct_positions=len({r["pos"] for r in rows}),
        n_rows=len(rows),
        min_depth=min_depth,
        reads_examined=len(reads),
        reads_with_modification_calls=got["reads_with_calls"],
        modification_types={
            config.MOD_NAMES.get(c, c): n for c, n in got["mods_seen"].most_common()
        },
        modification_types_excluded={
            m: n for m, n in got["mods_skipped"].most_common()
        }
        or None,
        counts_are_region_scoped=True,
        summary=summary,
    )
    if cpg_only:
        out["non_cpg_calls_excluded"] = got["non_cpg_dropped"]
        total_c = got["non_cpg_dropped"] + sum(got["mods_seen"].values())
        out["cpg_share_of_cytosine_calls"] = (
            round(sum(got["mods_seen"].values()) / total_c, 4) if total_c else None
        )
    caveat = _6ma_caveat(summary)
    if caveat:
        out["provenance_warning"] = caveat

    if summary_only:
        out["sites_omitted"] = (
            f"{len(rows):,} rows withheld; summary_only was set"
        )
    elif len(rows) <= MAX_ROWS:
        out["sites"] = rows
    else:
        step = len(rows) // MAX_ROWS + 1
        out["sites"] = rows[::step]
        out["note"] = (
            f"{len(rows):,} sites reduced to {len(out['sites']):,} evenly spaced "
            "samples; narrow the region, or pass summary_only=true if the "
            "per-site table is not needed"
        )
    return _envelope(DERIVED, **out, **extra)


# --------------------------------------------------------------------------
# 6. phase_region
# --------------------------------------------------------------------------

MIN_HET_DEPTH = 10
MIN_ALLELE_FRACTION = 0.25
MIN_LINKING_READS = 5
MIN_AGREEMENT = 0.80
MAX_HET_SITES = 200

PHASE_METHOD = (
    "read-backed greedy two-colouring over pileup heterozygous sites; "
    "not a substitute for longphase/WhatsHap — use those for anything that matters"
)
PHASE_THRESHOLDS = {
    "min_het_depth": MIN_HET_DEPTH,
    "min_allele_fraction": MIN_ALLELE_FRACTION,
    "min_linking_reads": MIN_LINKING_READS,
    "min_agreement": MIN_AGREEMENT,
}


def _phase(loc: Locus, reads: list) -> dict:
    """Assign reads to one of two haplotypes.

    Returns the block structure and the read-name -> haplotype map. The map is
    `identifying` (read names plus genotypes) and never leaves this module; tools
    expose counts and per-haplotype aggregates built from it.
    """
    if len(reads) < MIN_HET_DEPTH:
        return {
            "phased": False,
            "reason": f"only {len(reads)} reads here; need at least {MIN_HET_DEPTH}",
            "assignment": {},
            "blocks": [],
            "hets": [],
        }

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
        return {
            "phased": False,
            "reason": (
                "fewer than two heterozygous sites here — nothing to phase. "
                "This region may simply be homozygous."
            ),
            "assignment": {},
            "blocks": [],
            "hets": hets,
        }

    site_alleles = {p: [a for a, _ in counts[p].most_common(2)] for p in hets}

    assignment: dict[str, int] = {}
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
        carriers = {rid: al.get(pos) for rid, al in per_read.items() if pos in al}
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
            1 for r, b in linking.items() if (assignment[r] == 0) == (b == a0)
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
    return {
        "phased": bool(blocks),
        "reason": None,
        "assignment": assignment,
        "blocks": blocks,
        "hets": hets,
    }


def phase_region(locus: str) -> dict:
    """Read-backed phasing: which variants sit on the same physical molecule.

    This BAM has no HP tags, so phasing is done here from the reads. Long reads
    make it tractable — a 55 kb read links dozens of heterozygous sites directly,
    with no statistical imputation.

    Deliberately simple: candidate heterozygous sites from the pileup, then a
    greedy two-colouring of reads by allele agreement. It is not a substitute for
    longphase or WhatsHap, and says so in `method`.
    """
    loc, extra = _region(locus)
    reads = Reads.fetch(loc)
    ph = _phase(loc, reads)

    if not ph["blocks"]:
        return _envelope(
            DERIVED,
            locus=loc.compact,
            phased=False,
            heterozygous_sites=len(ph["hets"]),
            reason=ph["reason"],
            method=PHASE_METHOD,
            **extra,
        )

    hap_counts = Counter(ph["assignment"].values())
    return _envelope(
        DERIVED,
        locus=loc.compact,
        phased=True,
        heterozygous_sites=len(ph["hets"]),
        n_blocks=len(ph["blocks"]),
        blocks=ph["blocks"][:MAX_ROWS],
        largest_block_bp=max((b["span_bp"] for b in ph["blocks"]), default=0),
        reads_assigned=len(ph["assignment"]),
        reads_total=len(reads),
        haplotype_read_counts={
            "hap1": hap_counts.get(0, 0),
            "hap2": hap_counts.get(1, 0),
        },
        haplotype_labels=(
            "hap1 and hap2 are arbitrary labels for the two molecules. Without "
            "parental data they cannot be assigned to a parent, and the labels "
            "are not stable between calls or between blocks."
        ),
        method=PHASE_METHOD,
        thresholds=PHASE_THRESHOLDS,
        **extra,
    )


# --------------------------------------------------------------------------
# 7. allele_specific_methylation
# --------------------------------------------------------------------------

def allele_specific_methylation(
    locus: str,
    context: str = "CpG",
    min_depth: int = 5,
    max_sites: int = MAX_ROWS,
) -> dict:
    """Methylation on each haplotype separately — the imprinting question.

    Phasing and methylation both come from the same reads, but the join between
    them is by read name, which is `identifying`. So the join happens here, in
    one pass over one read set, and only per-haplotype aggregates come out. There
    is deliberately no tool that emits read-name -> haplotype.

    This is the clearest thing a BAM-first engine can do that a variant list
    cannot: at an imprinted locus the two alleles carry different methylation,
    and no genotype table can show that.

    It reports a difference, not a parent of origin. Assigning hap1/hap2 to
    mother or father needs trio data (HG003/HG004 are available for this sample
    — Phase 2) or an imprinting-control-region prior.
    """
    loc, extra = _region(locus)
    reads = Reads.fetch(loc)
    bases, cpg_only, label = _parse_context(context)

    ph = _phase(loc, reads)
    if not ph["blocks"]:
        return _envelope(
            DERIVED,
            locus=loc.compact,
            context=label,
            phased=False,
            reason=(
                (ph["reason"] or "could not phase this region")
                + " Without two distinguishable haplotypes there is nothing to "
                "compare, so no allele-specific statement can be made here — "
                "which is not evidence that the two alleles are the same."
            ),
            heterozygous_sites=len(ph["hets"]),
            method=PHASE_METHOD,
            **extra,
        )

    assignment = ph["assignment"]

    def group_of(read):
        hap = assignment.get(read.query_name)
        return None if hap is None else f"hap{hap + 1}"

    got = _collect_calls(reads, loc, bases, cpg_only, group_of=group_of)
    groups = got["groups"]

    per_hap = {}
    rows_by_hap = {}
    for hap in ("hap1", "hap2"):
        rows = _rows_for(groups.get(hap, {}), min_depth)
        rows_by_hap[hap] = {r["pos"]: r for r in rows if r["mod"] == "5mC"}
        per_hap[hap] = {
            "reads": got["group_reads"].get(hap, 0),
            "sites": len({r["pos"] for r in rows}),
            "summary": _summarise(rows),
        }

    # Sites measured on both haplotypes, so the difference means something.
    shared = sorted(set(rows_by_hap["hap1"]) & set(rows_by_hap["hap2"]))
    paired = []
    for pos in shared:
        f1 = rows_by_hap["hap1"][pos]["fraction"]
        f2 = rows_by_hap["hap2"][pos]["fraction"]
        paired.append(
            {
                "pos": pos,
                "hap1_fraction": f1,
                "hap2_fraction": f2,
                "difference": round(f1 - f2, 3),
                "hap1_calls": rows_by_hap["hap1"][pos]["calls"],
                "hap2_calls": rows_by_hap["hap2"][pos]["calls"],
            }
        )

    diffs = [abs(p["difference"]) for p in paired]
    signed = [p["difference"] for p in paired]
    asm = {
        "comparable_sites": len(paired),
        "mean_absolute_difference": round(statistics.mean(diffs), 3) if diffs else None,
        "median_absolute_difference": round(statistics.median(diffs), 3) if diffs else None,
        "mean_signed_difference": round(statistics.mean(signed), 3) if signed else None,
        "sites_differing_over_50pct": sum(1 for d in diffs if d > 0.5),
        "sites_differing_over_30pct": sum(1 for d in diffs if d > 0.3),
        "fraction_of_sites_differing_over_50pct": (
            round(sum(1 for d in diffs if d > 0.5) / len(diffs), 3) if diffs else None
        ),
    }

    # An imprinted locus looks like one haplotype near-fully methylated and the
    # other near-zero, consistently across the island — not a scattering of
    # differing sites. Stated as a pattern to check, not as a verdict.
    interpretation = (
        "The signature of imprinting is a consistent, near-complete split — one "
        "haplotype methylated and the other not, across most comparable sites in "
        "the island. Scattered differences at a minority of sites are more often "
        "phasing noise or low per-site depth. Judge by "
        "fraction_of_sites_differing_over_50pct together with the per-haplotype "
        "mean_fraction, not by a handful of extreme sites."
    )

    out = dict(
        locus=loc.compact,
        context=label,
        phased=True,
        n_blocks=len(ph["blocks"]),
        largest_block_bp=max((b["span_bp"] for b in ph["blocks"]), default=0),
        heterozygous_sites=len(ph["hets"]),
        reads_total=len(reads),
        reads_assigned_to_a_haplotype=len(assignment),
        per_haplotype=per_hap,
        allele_specific_methylation=asm,
        how_to_read=interpretation,
        haplotype_labels=(
            "hap1 and hap2 are arbitrary. This reports that the two alleles "
            "differ, not which parent each came from — that needs trio data or "
            "an imprinting-control-region prior."
        ),
        caveats=[
            "Only reads assigned to a haplotype contribute; unassigned reads are "
            "dropped, so per-haplotype depth is lower than region depth.",
            "If the region spans more than one phase block, haplotype labels are "
            "not consistent between blocks and the comparison mixes them. Check "
            "n_blocks is 1 before trusting a whole-region difference.",
            "Phasing here is greedy two-colouring, not longphase/WhatsHap.",
        ],
        method=(
            "read-backed phasing and MM/ML modification calls joined on read "
            "name in a single pass; read names are not emitted"
        ),
        thresholds=PHASE_THRESHOLDS,
    )
    if len(ph["blocks"]) > 1:
        out["warning"] = (
            f"this region contains {len(ph['blocks'])} phase blocks — haplotype "
            "labels do not carry across block boundaries, so the whole-region "
            "comparison is not meaningful. Ask for a single block's coordinates "
            "instead (see phase_region)."
        )
    caveat = _6ma_caveat(per_hap["hap1"]["summary"]) or _6ma_caveat(
        per_hap["hap2"]["summary"]
    )
    if caveat:
        out["provenance_warning"] = caveat
    out["sites"] = paired[:max_sites]
    if len(paired) > max_sites:
        out["sites_note"] = (
            f"{len(paired):,} comparable sites, first {max_sites:,} shown"
        )
    return _envelope(DERIVED, **out, **extra)



# --------------------------------------------------------------------------
# 8. reference_composition
# --------------------------------------------------------------------------

def reference_composition(locus: str) -> dict:
    """What GRCh38 itself is made of here — gaps, centromere, paralogues.

    This is the tool that makes "no reads cover this" interpretable. Absent
    coverage over an assembly gap is the reference's doing and says nothing
    about the person; absent coverage over ordinary sequence is a finding about
    the person. Without this distinction the engine was presenting both in the
    same shape, and under principle 5 ("absence is a result") a reader had every
    reason to take a reference gap for a homozygous deletion.

    Everything here is a public fact about the assembly. Nothing is derived from
    this person's reads, which is why the class is `public` and not `derived`.
    """
    loc, extra = _region(locus)
    comp = reference.summary(loc)

    gap_f = comp["assembly_gap"]["fraction"]
    cent_f = comp["centromere"]["fraction"]
    sd_f = comp["segmental_duplication"]["fraction"]
    sd_max = comp["segmental_duplication"]["max_identity"]

    # What absent reads would mean here. The point of the whole tool.
    if gap_f >= 0.99:
        meaning = (
            "NOTHING about this person. This window is entirely assembly gap — "
            f"runs of N of type {', '.join(comp['assembly_gap']['types'])}. No "
            "read can align here, so zero coverage is certain in advance and is "
            "not evidence of a deletion."
        )
    elif gap_f > 0.01:
        meaning = (
            f"{gap_f:.1%} of this window is assembly gap, so that much of any "
            "zero-coverage run is the reference rather than the person. Judge a "
            "deletion only from the remaining "
            f"{comp['resolvable_bp']:,} resolvable bp."
        )
    else:
        meaning = (
            "This window carries no assembly gap, so absent reads would be a "
            "finding about this person rather than about GRCh38 — subject to "
            "mappability, which is a separate question."
        )

    notes = []
    if cent_f > 0.01:
        notes.append(
            f"{cent_f:.1%} of this window is centromere model sequence "
            f"({', '.join(comp['centromere']['models'][:3])}). It is present as "
            "sequence but largely modelled rather than resolved, so alignment "
            "here is unreliable by construction and not because of data quality. "
            "T2T-CHM13 resolves these (decisions.md D-002)."
        )
    if sd_f > 0.01 and sd_max:
        top = comp["segmental_duplication"]["paralogues"][:1]
        partner = top[0]["partner"] if top else "elsewhere"
        notes.append(
            f"{sd_f:.1%} of this window is segmental duplication, the closest "
            f"paralogue being {partner} at {sd_max:.1%} identity. An aligner must "
            "choose between near-identical copies here, which is the mechanism "
            "behind low MAPQ and behind depth piling up if the copies are "
            "collapsed in the assembly. This is a property of the reference, not "
            "of the sequencing."
        )
    if not notes:
        notes.append(
            "no centromere model and no segmental duplication — ordinary "
            "reference sequence"
        )

    return _envelope(
        PUBLIC,
        locus=loc.compact,
        **comp,
        zero_coverage_would_mean=meaning,
        notes=notes,
        source=(
            "UCSC hg38 gap, centromeres and genomicSuperDups tracks, held "
            "locally; no per-query lookup leaves the device"
        ),
        **extra,
    )


# --------------------------------------------------------------------------
# 9. unmapped_summary
# --------------------------------------------------------------------------

# Reading every unmapped record means streaming them all over HTTPS. A bounded
# sample plus the exact total from the index answers the question at a fraction
# of the cost, as long as the sampling is declared.
UNMAPPED_SAMPLE = 5_000
UNMAPPED_SAMPLE_MAX = 50_000

# A read too short to place is unremarkable. A long read that will not align is
# the interesting case: novel sequence, a region absent from the reference, or a
# chimera. This is where that line is drawn.
UNMAPPED_LONG_BP = 10_000


def unmapped_summary(sample_size: int = UNMAPPED_SAMPLE) -> dict:
    """The reads that did not align anywhere.

    A variant-first platform cannot see these at all, and a BAM-first engine
    that cannot either has no claim to completeness. The counts are exact, taken
    from the index; the length distribution is from a bounded sample of the
    unplaced records, because reading all of them means streaming the tail of a
    160 GB file over range requests.

    What it cannot do yet: say what the unmapped sequence *is*. That needs either
    a local assembly of the unmapped set or a pangenome, both Phase 2.
    """
    if sample_size < 1:
        raise RegionError("sample_size must be at least 1")
    sample_size = min(sample_size, UNMAPPED_SAMPLE_MAX)

    counts = Reads.counts()
    mapped, unmapped, nocoord = (
        counts["mapped"], counts["unmapped"], counts["unplaced"]
    )
    total = mapped + unmapped

    lengths: list[int] = []
    with_mods = 0
    seen = 0
    truncated = False
    try:
        sampled = Reads.unplaced(sample_size)
        seen = len(sampled)
        truncated = unmapped > seen
        for read in sampled:
            if read.query_length:
                lengths.append(read.query_length)
            if read.has_tag("MM"):
                with_mods += 1
    except (ValueError, OSError) as exc:
        return _envelope(
            DERIVED,
            read_counts={
                "mapped": mapped,
                "unmapped": unmapped,
                "unplaced": nocoord,
                "total": total,
                "fraction_unmapped": round(unmapped / total, 5) if total else None,
            },
            sampling_failed=(
                f"counts above are exact, from the index. The unplaced records "
                f"themselves could not be read ({type(exc).__name__}: {exc}), so "
                "there is no length distribution in this answer."
            ),
        )

    out: dict = {
        "read_counts": {
            "mapped": mapped,
            "unmapped": unmapped,
            "unplaced": nocoord,
            "total": total,
            "fraction_unmapped": round(unmapped / total, 5) if total else None,
        },
        "counts_are": "exact, from the BAM index — not sampled",
    }

    if lengths:
        srt = sorted(lengths)
        long_reads = [x for x in lengths if x >= UNMAPPED_LONG_BP]
        out["sample"] = {
            "reads_examined": seen,
            "is_a_sample": truncated,
            "of_total_unmapped": unmapped,
            "fraction_of_unmapped_examined": round(seen / unmapped, 4)
            if unmapped
            else None,
        }
        out["unmapped_read_length"] = {
            "mean": round(statistics.mean(lengths), 1),
            "median": statistics.median(lengths),
            "min": srt[0],
            "max": srt[-1],
            **_quantiles([float(x) for x in lengths]),
            "total_bp_in_sample": sum(lengths),
        }
        out["long_unmapped_reads"] = {
            "threshold_bp": UNMAPPED_LONG_BP,
            "count_in_sample": len(long_reads),
            "fraction_of_sample": round(len(long_reads) / len(lengths), 4),
            "longest_bp": srt[-1],
            "note": (
                "A short read often has too little sequence to place and is "
                "unremarkable. A long read that will not align is the "
                "interesting case — novel insertion, sequence absent from "
                "GRCh38, or a chimeric molecule. These are the reads a "
                "pangenome or a local assembly would resolve."
            ),
        }
        out["carry_modification_calls"] = {
            "count_in_sample": with_mods,
            "fraction_of_sample": round(with_mods / seen, 4) if seen else None,
        }

    out["cannot_say"] = [
        "what the unmapped sequence is — that needs local assembly of the "
        "unmapped set, or alignment to a pangenome (both Phase 2)",
        "whether an unmapped read belongs to a specific locus; by definition it "
        "has no coordinate",
        "whether the length distribution above holds across all "
        f"{unmapped:,} unmapped reads — only the first {seen:,} were read, and "
        "they are in file order, not a random sample",
    ]
    out["method"] = (
        "counts from the .bai index; length distribution from an ordered "
        "traversal of the unplaced records via region '*'"
    )
    return _envelope(DERIVED, **out)


TOOLS = {
    "resolve_locus": resolve_locus,
    "region_summary": region_summary,
    "coverage_profile": coverage_profile,
    "mappability": mappability,
    "methylation_profile": methylation_profile,
    "phase_region": phase_region,
    "allele_specific_methylation": allele_specific_methylation,
    "reference_composition": reference_composition,
    "unmapped_summary": unmapped_summary,
}
