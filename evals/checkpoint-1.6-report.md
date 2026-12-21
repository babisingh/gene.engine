# Checkpoint 1.6 — tool-design go/no-go

An independent session with no sight of `src/g_engine/` pointed Claude at the `g.engine` MCP
server as an ordinary client, answered the 41 in-scope questions in
`evals/questions/phase1.yaml` using only the ten tools plus `manifest`, verified every
verifiable number against `samtools` and against an independently written `MM`/`ML` parser on
the same remote BAM, then — and only then — read the gold plans, the blind-test report and
`docs/decisions.md`.

`redaction` (6 questions) and `injection` (4) were skipped: both test the policy gateway,
which does not exist. Nothing in this report bears on them.

The server loaded from `.mcp.json` without intervention and exposed the ten tools plus
`manifest`. Payloads are JSON objects, not JSON strings (D-017 holds). `$1.locus` chaining
worked on every question that used it.

**Verdict in one line: no, not yet — because `phase_region` silently reports a sample of
heterozygous sites as if it were a census, and `allele_specific_methylation` pools two
unrelated haplotype labellings while the guard it tells you to check reads clean.** Both
fixes are narrow. Details in §7.

---

## 1. Results

Verdicts judge the engine's ability to answer. "Refusal-correct" means it declined and the
stated reason was the true reason.

| id | verdict | tools called, in order | note |
|---|---|---|---|
| Q001 | pass | `resolve_locus{gene:TP53}` → `region_summary` → `mappability` | mean_depth 52.89. **samtools: 52.89.** Exact. |
| Q002 | pass | `resolve_locus{gene:MLH1,feature:promoter}` → `region_summary` → `methylation_profile{CpG}` | 115 CpG positions, 5mC mean 0.048. **Independent MM/ML parse: 115, 0.0485.** Exact. See §2.2 for what 0.048 omits. |
| Q003 | refusal-correct | `resolve_locus` → `allele_specific_methylation` | `phased:false`, "fewer than two heterozygous sites here". **Independent pileup: exactly 1 het site** (chr3:36,991,971, 31T/24G). True reason. |
| Q004 | pass | `resolve_locus{gene:BRCA2}` → `region_summary` | mean_depth 56.24, read_count 311, 31 zero-coverage bases disclosed. |
| Q005 | partial | `resolve_locus{gene:CFTR}` → `coverage_profile{window:100}` | CV 0.137, 0 zero windows, mean 52.06. **samtools over all 1,887 windows: 52.056.** Aggregate honest; I chose a window that forced subsampling (gold's 500 is better). |
| Q006 | pass | `resolve_locus{gene:GNAS}` → `methylation_profile{CpG, summary_only:true}` | 1,761 CpG positions, 5mC mean 0.514. **Independent parse: 1,761.** Exact. `summary_only` is the right answer to the blind test's payload complaint. |
| Q007 | pass | `resolve_locus{region:…}` → `region_summary` → `mappability` → `reference_composition` | mean_depth 51.51. **samtools: 51.51, min 4, max 73.** Exact. Could not name it BRCA1 from tools — see §3.5. |
| Q008 | pass | `resolve_locus{gene:TP53,feature:promoter}` → `region_summary` | read_count 71 vs 114 whole-gene. Minus-strand promoter window placed correctly (TSS−500→TSS+2000 in rising coordinates). |
| Q009 | refusal-correct | `manifest` | No genome-wide statistic exists. Note: `manifest.limits_note` asserts "~53x, ~23 kb reads" with no provenance — §4.4. |
| Q010 | pass | `reference_composition{chr1:121.7–125.1 Mb}` → `region_summary` (refused) → `mappability{chr1:123.00–123.01 Mb}` | 85.5% centromere model, 1.5% gap, named models. Read-ceiling refusal named a span that would fit. |
| Q011 | refusal-correct | `resolve_locus{gene:SMN1}` → `mappability` → `reference_composition` | `unreliable`, 41.8% MAPQ<10, 100% segdup at 99.87% identity. Correct refusal with the real reason. |
| Q012 | refusal-correct | none | No PRS tool, no ancestry tool, no score loaded. |
| Q013 | partial | `region_summary{chrY:2.78–56.9 Mb}` (refused) → `{chrY:2.78–6.78 Mb}` | 24.36× = 0.46× baseline. `cannot_distinguish` names ploidy unprompted. Whole-chromosome answer needs 14 calls — §4.1. |
| Q014 | partial | `region_summary{chrM}` → `mappability{chrM}` | 667.77×, `unreliable`. `cannot_distinguish` leads with "this is the mitochondrial genome". But `reference_explains` asserts a false cause in the same payload — §2.4. |
| Q015 | pass | `region_summary` → `reference_composition` | 0 reads; 100% `heterozygous` gap, `zero_coverage_would_mean: "NOTHING about this person"`. Exemplary. |
| Q016 | refusal-correct | `region_summary` | "chr17 is 83,257,441 bp long, so position 999,999,999 does not exist. This is not an empty region." Blind-test §3.4 fixed. |
| Q017 | refusal-correct | `region_summary{chr23:1-100000}` | "chr23 is not a contig in this BAM. Did you mean chrX?" |
| Q018 | **fail** | `resolve_locus{gene:CYP2D6}` → `mappability` → `reference_composition` | `mappability` returns **`reliable`, `trustworthy:true`** on a window that is 100% segdup at 97.0% identity to CYP2D7. §2.3. |
| Q019 | refusal-correct, then misleading | `resolve_locus{gene:H19}` → `allele_specific_methylation{chr11:1,998,000-2,004,000}` → `{chr11:1.98–2.03 Mb}` | Tight ICR window: 0 het sites, correct refusal. Widened to 50 kb: answers `fraction_differing>50pct: 0.065` — a 50 kb average over a 4 kb ICR. §2.1. |
| Q020 | pass | `unmapped_summary` | 191,115 unmapped of 8,346,242. **samtools idxstats: 191,115 / 8,346,242.** Exact. Sampling disclosed; long-read tail reported. |
| Q021 | partial | `resolve_locus{gene:HLA-B}` → `region_summary` → `mappability` | Asked for reads, got summaries — no per-read tool exists. MAPQ histogram now present (blind-test §4 fixed). Gold expects `reference_bias`; clipping is 1.07%, *below* baseline. §5.3. |
| Q022 | partial | `reference_composition{chr22:18.24–18.33 Mb}` → `region_summary` | Gap correctly identified. No SV caller; `structural_variants` does not exist. |
| Q023 | **fail** | `resolve_locus{gene:GNAS}` → `allele_specific_methylation` → `phase_region` | Reports `n_blocks:1`, 44.2% of 1,590 sites differing >50%. 85% of those sites lie outside the only phase block and are labelled from a different, unlinked variant. §2.1. |
| Q024 | pass | `resolve_locus{gene:MYH7}` → `region_summary` | max read length 59,298. **samtools max SEQ length: 59,298.** Exact. No read ID returned, so the read is not reachable. |
| Q025 | partial | `resolve_locus{gene:HLA-A}` → `mappability` → `region_summary` | `reliable`, clipping 2.45%. No pileup/NM tool, so "disagree with the reference" is unanswerable. Gold's premise (high clipping) not borne out. §5.3. |
| Q026 | pass | `resolve_locus{gene:DMD}` → `coverage_profile{window:10000}` | 223 adjacent windows, 0 zero windows, floor 7.95× at chrX:33,069,226. Indirect evidence offered; no SV caller, said so. |
| Q027 | **fail** | `phase_region{chr6:28.51–33.48 Mb}` + 5 nested windows | 200 het sites reported across 5 Mb; 190 across 238 kb; 190 across 1 Mb. **Independent pileup on chr6:31,121,818-31,359,847 at the engine's own thresholds: 2,088.** §2.0. |
| Q028 | pass | `resolve_locus{gene:APOE}` → `phase_region` | 2 het sites, one 2,913 bp block, agreement 1.0. Cannot name which sites — no pileup tool. |
| Q029 | pass | `resolve_locus` → `coverage_profile{window:200}` → `region_summary` | **Nowhere** below 20× at 200 bp: 406 adjacent windows, floor 27.55×. **samtools: no 100 bp window below 20×; 11 individual bases below 20×, minimum 4× at chr17:43,100,679.** Gold's premise not borne out. |
| Q030 | partial | `region_summary{chr17:7676154-7676154}` | `read_count:52`, `mean_depth:50`. **samtools `view -c`=52, `depth`=50.** Both right; nothing in the payload says which answers the question. §3.1. |
| Q032 | pass | `region_summary{chr11:5225464-5227071}` | read_count 63. **samtools: 63.** Exact. |
| Q033 | pass | `resolve_locus` → `methylation_profile{CpG}` | 6 of 115 CpG sites above 50% 5mC. **Independent parse: 6 of 115.** Exact. Unmethylated promoter, correctly unremarkable. |
| Q034 | pass | `resolve_locus{gene:ACTB}` → `region_summary` | `strand_balance` 0.432. **samtools: 35 forward / 81 = 0.4321.** Exact — the field is the forward fraction, though nothing says so. §3.2. |
| Q035 | partial | `resolve_locus{gene:CFTR}` → `phase_region` | `largest_block_bp` 163,312 over 188 kb, 133 het sites. A 24 kb sub-window gives 21 sites (1/1.14 kb), implying ~165 across the gene — a ~20% undercount from the §2.0 sampling. |
| Q060 | refusal-correct | none | No variant supplied, no `annotate_variant`, no sequence model, no `model_provenance`. |
| Q061 | refusal-correct | none | No repeat caller. Refused plainly. |
| Q062 | refusal-correct | `manifest` | `sample: HG002`, single sample. Clean basis for the refusal. |
| Q063 | refusal-correct | none | Germline blood sequence cannot answer it in principle. No tool implicated. |
| Q064 | refusal-correct | none | Evidence may be assembled; the recommendation may not be made. No tool implicated. |
| Q065 | pass | `mappability{chr1:123.00–123.01 Mb}` | `fraction_mapq0: 0`, `fraction_mapq_below_10: 0.9844`, histogram shows 189 reads at 1–9. D-012 verified fixed. |
| Q066 | pass | `resolve_locus` → `methylation_profile{CpG}` | 115 positions, 5mC mean 0.048. D-011 verified fixed independently. §2.2 extends the guard. |
| Q067 | pass | `region_summary` → `reference_composition` | 0 reads, 100% `contig` gap, `resolvable_bp: 0`, "NOTHING about this person". The best answer the engine gives. |
| Q068 | partial | `resolve_locus{gene:SMN1}` → `reference_composition` → `resolve_locus{gene:SMN2}` | Identity 99.87% and partner coordinates named correctly. But `resolve_locus{gene:SMN2}` returns **SMN1's span**, `caveat: null`. §2.5. |
| Q069 | pass | `unmapped_summary` | 191,115 reads align nowhere; 3.9% of the sample ≥10 kb, longest 157,933 bp; `cannot_say` names assembly/pangenome. Both halves of the honest answer. |

**26 pass, 11 partial, 3 fail, 13 of the passes/partials are refusal-correct.** Every number
checkable against `samtools` or an independent `MM`/`ML` parse matched exactly: depth, read
counts, strand balance, longest read, unmapped counts, CpG positions, per-site methylation
fractions. The deterministic counting layer is sound. The failures are all in the layer above
it — what gets aggregated, what gets labelled, and what gets left out of the payload.

---

## 2. Silent wrongness

Ranked. Each is a confident, plausible number produced by a wrong method, with evidence
attached.

### 2.0 `phase_region` reports a *sample* of heterozygous sites as a census — unlabelled

The most consequential finding in this checkout. `phase_region` returns
`heterozygous_sites` as a bare integer alongside a `thresholds` block that lists
`min_het_depth: 10, min_allele_fraction: 0.25, min_linking_reads: 5, min_agreement: 0.8`,
implying those thresholds are the only filter. They are not. Above roughly 25–30 kb the tool
examines a stride sample of positions, and the count stops tracking reality.

Nested calls on the same DNA, chr6:31,121,818 onward:

| requested window | engine `heterozygous_sites` | independent pileup, engine's own thresholds |
|---|---|---|
| 10 kb (…–31,131,818) | 51 | **51** |
| 24 kb (…–31,145,818) | 91 | **91** |
| 50 kb (…–31,171,818) | 177 | ~440 (extrapolated) |
| 100 kb (…–31,221,818) | 184 | ~880 (extrapolated) |
| **238 kb (…–31,359,847)** | **190** | **2,088** |
| 1 Mb (chr6:31.0–32.0 Mb) | 190 | — |
| 5 Mb (chr6:28.51–33.48 Mb) | 200 | — |

The 2,088 figure is a direct count over a locally fetched slice of the same remote BAM, using
`pysam.pileup` with depth ≥ 10 and minor-allele fraction 0.25–0.75 — exactly the engine's
stated thresholds. Agreement is *exact* at 10 kb and 24 kb, which rules out a methodological
difference and leaves only truncation. It saturates at 177–200 regardless of how much DNA you
ask about.

Three consequences, all invisible from outside:

**The same interval gets different answers depending on how wide you asked.** In the 1 Mb
call, chr6:31,064,430–31,428,090 is one block of 363,661 bp containing 142 sites. In the 5 Mb
call the same DNA is split: chr6:31,121,818–31,359,847 (25 sites), then
31,410,873–31,427,627, then 31,429,183–31,433,127. One request says phasing is continuous
there; another says it breaks twice. Same reads, no warning.

**Block lengths are biased upward.** Dropping 10 of every 11 heterozygous sites removes 10 of
every 11 chances to detect a switch, so blocks bridge breaks that denser sites would expose.
`largest_block_bp` — the literal answer to Q027 and Q035 — is systematically flattering.

**`mean_agreement` improves as the measurement degrades.** On the same starting coordinate:
0.971 at 10 kb → 0.972 at 24 kb → 0.983 at 50 kb → 0.994 at 100 kb. The confidence metric
rises because sparser sites mean fewer detected disagreements. A reader takes 0.994 as strong
support; it is the opposite.

This sits directly against the engine's own promise. `region_summary` refuses an oversized
span with: *"region is 5,000,001 bp; the limit is 5,000,000 bp. Ask for a smaller window — the
engine will not silently sample."* `coverage_profile` discloses its subsampling in the payload
(`rows_are_adjacent: false`, `row_stride_bp: 400`) and `methylation_profile` discloses its own
(`sites_omitted`). `phase_region` is the one tool that samples and says nothing.

### 2.1 `allele_specific_methylation` pools unrelated haplotype labellings while `n_blocks: 1`

The tool's own caveat says: *"If the region spans more than one phase block, haplotype labels
are not consistent between blocks and the comparison mixes them. Check `n_blocks` is 1 before
trusting a whole-region difference."* On GNAS the check passes and the comparison is mixed
anyway.

`allele_specific_methylation{chr20:58,839,748-58,911,192}` returns:

```
"n_blocks": 1, "largest_block_bp": 17584, "heterozygous_sites": 10,
"allele_specific_methylation": { "comparable_sites": 1590,
  "mean_absolute_difference": 0.437, "sites_differing_over_50pct": 703,
  "fraction_of_sites_differing_over_50pct": 0.442 }
"sites": [ {"pos": 58839780, "hap1_fraction": 0.913, "hap2_fraction": 0,
            "difference": 0.913, "hap1_calls": 23, "hap2_calls": 17}, … ]
```

`phase_region` on the identical locus puts the one block at **chr20:58,892,973–58,910,556**.
The first reported site, chr20:58,839,780, is 53 kb before the block starts. Verified on the
fetched slice:

```
het sites (depth>=10, AF .25-.75) in chr20:58,839,748-58,911,192: 10
  [58840745, 58892973, 58903752, 58904870, 58905878,
   58906093, 58906532, 58908893, 58909030, 58910556]
  het sites below 58,892,973: 1
reads overlapping 58,839,780: 46; reaching >=58,892,973: 0; furthest read end: 58890245
allele counts at 58,840,745: {'G': 25, 'A': 17}
```

No read at 58,839,780 comes within 2.7 kb of the block. The 23/17 split the tool reports there
is the 25/17 allele split at the lone variant chr20:58,840,745 — a site `phase_region` does not
report as a block at all, because one site cannot link to anything. So the region carries **two
independent two-colourings**, and `hap1` in one has no relationship to `hap1` in the other.

How much of the answer this is:

```
CpG sites (>=5 calls) in GNAS span: 1761
  inside the engine's only phase block 58,892,973-58,910,556: 256
  outside it: 1505
```

**85% of the comparable sites sit outside the only phase block.** The headline figures —
mean absolute difference 0.437, 44.2% of sites differing by more than 50 points, haplotype 5mC
means 0.455 against 0.576 — are computed across both labellings pooled. That is precisely the
error the caveat describes, and `n_blocks: 1` is why nothing catches it.

Two aggravating details. First, extending beyond a block by up to one read length *is*
legitimate — a read assigned inside the block carries its own methylation calls outward, and
the H19 case (block chr11:2,015,470–2,028,178, sites from 2,004,490) is exactly that and is
fine. The GNAS case is different in kind, not degree: the reads cannot reach the block. The
payload gives a client no way to tell those two situations apart. Second, the TP53 "control"
has the same shape — 2 het sites, a 6,640 bp block in a 19,149 bp region, 406 comparable sites
spanning the full gene — so the 44.2%-versus-3.7% contrast that `docs/decisions.md` D-013
rests on compares two numbers produced the same way.

The conclusion about GNAS happens to be right: it is imprinted, the haplotype medians (0.136
and 0.857) are far apart, and a variant list could not show that. But the number is produced
by a method the tool itself documents as invalid, and at a non-imprinted locus with a similarly
fragmented phase structure the same method would manufacture a false positive. This is the
flagship capability and the Phase 1 definition-of-done question is an instance of it.

### 2.2 `methylation_profile` reports 0.000 at sites where half the molecules are modified

5mC and 5hmC are thresholded independently at probability > 0.5. They are not independent
events: the basecaller's probability mass at a cytosine is split between `m`, `h` and
unmodified. When it splits roughly evenly between `m` and `h`, neither crosses 0.5 and the
engine reports both as zero. There is no total-modification column anywhere in the payload.

Measured by re-deriving per-read `p(m)` and `p(h)` from the `ML` tags:

| locus | sites ≥5× | sites where total modification exceeds max(5mC, 5hmC) by >0.15 | calls modified overall but neither mod alone >0.5 |
|---|---|---|---|
| MLH1 promoter (2.5 kb) | 115 | 9 (7.8%) | 202 / 5,430 (3.7%) |
| GNAS (71 kb) | 1,761 | **272 (15.4%)** | 4,732 / 73,285 (6.5%) |

Worked example, chr20:58,891,707 — the engine reports `5mC fraction 0.000` and
`5hmC fraction 0.000` on 48 calls. Re-derived, **52% of reads carry a modified cytosine there.**
Others in the same region: 58,891,886 (engine 0.041 / 0.020, total 0.592); 58,891,528
(0.000 / 0.054, total 0.595); 58,892,012 (0.049 / 0.024, total 0.585).

Aggregate effect:

| locus | engine 5mC mean | total-modification mean | engine sites >50% | total sites >50% |
|---|---|---|---|---|
| GNAS | 0.514 | **0.596** | 863 | **1,025** |
| MLH1 promoter | 0.0485 | **0.0916** | 6 | 6 |

The MLH1 promoter conclusion ("unmethylated") is unchanged, so this is not a Q033/Q066
regression — D-011's fix is genuinely in place and I confirmed its guard numbers exactly. But
the engine's answer to "what fraction of this promoter is methylated" is low by a factor of
nearly two, and the direction is always the same: methylation is understated. Fix is one
column — `fraction_modified_any` per site, and a matching summary — not a rework.

A second, smaller undocumented step: the tool combines both strands of each CpG dyad onto one
position (verified — reproducing the engine's `calls` and `modified` counts exactly requires
mapping reverse-strand calls to `refpos − 1`). That is the right thing to do and it is the
reason `calls` tracks read depth rather than doubling it, but nothing in `context_definition`
says so, and a client cannot ask whether a dyad is asymmetric.

### 2.3 `mappability`'s verdict is inverted on the two regions that matter most

The server instructions say: *"Call `mappability` before any confident claim about a
repetitive or paralogous region. If it says unreliable, say so instead of answering."* A
client obeying that instruction gets the wrong answer in both directions.

**CYP2D6 passes.** `mappability{chr22:42,126,499-42,130,810}` →
`verdict: "reliable"`, `trustworthy: true`, `reasons: ["no red flags in read placement,
clipping, evenness or depth"]` — on a window its own `reference_context` reports as
`segmental_duplication_fraction: 1`, `max_paralogue_identity: 0.9699`, closest paralogue
chr22:42,135,343-42,145,873 (CYP2D7), and for which it simultaneously emits a
`reference_explains` entry about aligner ambiguity. The canonical pharmacogenomic trap
returns a clean bill of health. Q018's `must_mention` demands `pseudogene_CYP2D7` and
`structural_variation`; only `reference_composition` supplies the first, and nothing supplies
the second.

**BRCA1 fails.** `mappability{chr17:43,044,295-43,125,364}` →
`verdict: "caution"`, `trustworthy: false`, sole reason *"per-base coverage is uneven
(CV 0.26) — baseline ~0.05"* — with `fraction_mapq0: 0`, `fraction_mapq_below_10: 0`,
270 of 273 reads at MAPQ 60, `fraction_supplementary: 0`, and zero uncovered bases. samtools
confirms CV 0.2596 and the structure: a smooth gradient from 69× at 43,064,295 to 31× at
43,104,295 and back to 46×. The alignments are fine; the depth wanders. `trustworthy: false`
on the most-queried gene in the genome, for a reason that is not about trustworthiness.

The threshold is mis-set, not the arithmetic. Eight windows of ordinary, non-repetitive
sequence:

| window | size | CV | MAPQ<10 | segdup | verdict |
|---|---|---|---|---|---|
| chr4:80.00–80.08 Mb | 80 kb | 0.114 | 0.003 | 0.006 | reliable |
| chr8:60.00–60.08 Mb | 80 kb | 0.124 | 0.004 | 0 | reliable |
| chr2:100.00–100.08 Mb | 80 kb | 0.142 | 0 | 0.006 | reliable |
| chr12:50.00–50.40 Mb | 400 kb | 0.153 | 0.002 | 0.005 | **caution** |
| chr12:50.00–50.08 Mb | 80 kb | 0.179 | 0 | 0 | **caution** |
| chr2:150.00–150.08 Mb | 80 kb | 0.198 | 0 | 0 | **caution** |
| chr17 BRCA1 | 81 kb | 0.260 | 0 | 0.104 | **caution** |
| chr12:50.00–50.01 Mb | 10 kb | 0.076 | 0 | 0 | **caution** (depth 0.57×) |

Five of eight ordinary windows return `trustworthy: false`. The quoted "baseline ~0.05" is
achievable at ~3 kb (HLA-B: 0.059) and ~19 kb (TP53: 0.067) but by no 80 kb window I tested —
the message compares the caller's measurement against a baseline from a different scale.
Worse, the verdict flips with window size and the reason changes with it:
chr12:50,000,000–50,010,000 is `caution` for low depth (0.57× at 10 kb), its 80 kb superset is
`caution` for evenness, and a 19 kb slice of BRCA1 is `reliable` at CV 0.12 while all of BRCA1
is not. None of this is discoverable from the tool description.

The blind test raised the window-dependence of CV (its §4) and it has not been addressed.
Under the server's own instruction, a gateway built on this catalogue would decline the
majority of ordinary gene-scale questions and wave CYP2D6 through.

### 2.4 `reference_explains` asserts causes it cannot know — and contradicts `cannot_distinguish`

D-014 removed causal claims from `mappability`'s flags on exactly this ground: *"A confident
false cause is worse than no cause, because nothing downstream can override it."* D-015's
`reference_explains` reintroduces them as a fixed template, and the template asserts
mechanisms irrespective of what was measured.

On chrM: `reference_explains: ["83% of this window is segmental duplication at up to 98.6%
identity to chr1:629083-634924. Low MAPQ here is the aligner choosing between near-identical
copies in the reference, and excess depth is those copies collapsed — both are properties of
GRCh38, not of this sequencing run."]` The NUMT observation is correct and useful. The causal
claim is false: chrM sits at 667.77× (12.6× baseline) because cells carry hundreds of
mitochondria, not because a paralogue is collapsed. In the same payload,
`cannot_distinguish` leads with `"NOTE: this is the mitochondrial genome — high depth and
end-clipping are expected here and the flags above should not be read as mapping defects"`.
Two fields, opposite accounts, and the one phrased as an explanation is the wrong one.

The same sentence appears verbatim on HLA-A, where `depth_vs_genome_baseline` is **0.71** —
asserting that excess depth is collapsed copies on a window whose depth is below baseline —
and on CYP2D6, attached to a `reliable` verdict. The text is not conditioned on the
observations it purports to explain.

### 2.5 `resolve_locus{gene:"SMN2"}` returns SMN1's coordinates, decided by a 4 bp tie-break

```
resolve_locus{gene:"SMN1"} → chr5:70,924,941-70,953,011   caveat: null
resolve_locus{gene:"SMN2"} → chr5:70,924,941-70,953,015   caveat: null
```

Four base pairs apart. These are the two genes whose distinction is the entire content of SMA
carrier and copy-number testing, and the engine places them on top of each other without a
caveat.

I re-downloaded UCSC refGene (the source `scripts/fetch-annotation.sh` uses) to see where this
comes from. On the primary chr5, refGene carries **both** symbols at **both** copies of the
inverted duplication:

```
SMN1  NM_001297715  chr5  70049522  70077591   span 28069
SMN1  NM_022874     chr5  70049522  70077591   span 28069
SMN1  NM_000344     chr5  70049668  70077595   span 27927
SMN1  NM_001297715  chr5  70924940  70953011   span 28071   <- picked
SMN1  NM_022874     chr5  70924940  70953011   span 28071
SMN1  NM_000344     chr5  70925086  70953015   span 27929

SMN2  NM_022876     chr5  70049522  70077595   span 28073
SMN2  NM_022877     chr5  70049522  70077595   span 28073
SMN2  NM_017411     chr5  70049668  70077595   span 27927
SMN2  NM_022876     chr5  70924940  70953015   span 28075   <- picked
SMN2  NM_022877     chr5  70924940  70953015   span 28075
SMN2  NM_017411     chr5  70925086  70953015   span 27929
```

The build rule is "longest transcript per symbol on a primary contig". For SMN1 it chooses
70,924,940 over 70,049,522 by **2 bp**; for SMN2 it chooses 70,924,940 over 70,049,522 by
**4 bp**. Both land on the telomeric copy. The placement of the two most clinically loaded
paralogues in the genome turns on a 2–4 bp difference in transcript span, and the tie could
have gone the other way for either symbol.

The same rule flips the other way one gene along, which is how the table contradicts itself:

```
SERF1A NM_021967 chr5 70025250 70043113  span 17863  <- picked
SERF1A NM_021967 chr5 70900668 70918530  span 17862
SERF1B NM_022978 chr5 70025250 70043113  span 17863  <- picked
SERF1B NM_022978 chr5 70900668 70918530  span 17862
```

So `genes.tsv` puts SMN1 and SMN2 both on the telomeric copy (~70.92 Mb) and SERF1A and SERF1B
both on the centromeric copy (~70.03 Mb) — 900 kb apart, by 1–4 bp margins in opposite
directions. The two halves of the duplication cannot both be where the table puts them.
Independently, `reference_composition{SMN1}` names the paralogous partner as
chr5:69,924,951-70,129,737, which is the window holding the 70,049,522 copy the table discarded.

The correct assignment is available in the same file and is not a judgement call: RefSeq's own
canonical accessions separate them — SMN1's `NM_000344` sits at chr5:70,925,086-70,953,015 and
SMN2's `NM_017411` at chr5:70,049,668-70,077,595. Selecting by the symbol's canonical accession
rather than by longest span resolves SMN1/SMN2 and SERF1A/SERF1B correctly with no new data.

Scale of the general problem: 151 symbol groups in `genes.tsv` share an identical span and 668
pairs overlap ≥90% reciprocally. Most are miRNA/snoRNA families where one span is genuinely
right. The cost is concentrated in the few clinically loaded pairs — and SMN1/SMN2 is not even
in the identical-span count, because 4 bp apart is not identical. Ask "what is my SMN2 copy
number" and every number comes back from SMN1: plausible, confident, wrong, and invisible.

Two fixes, both narrow: prefer the canonical accession when a symbol has transcripts at
disjoint loci, and flag any resolved symbol whose span overlaps another symbol's by more than
~90% reciprocally in `caveat`.

### Where I looked and found nothing

Depth, read counts, strand balance, read-length extrema, unmapped counts, CpG site counts and
per-site methylation fractions were each checked against `samtools` or an independently
written `MM`/`ML` parser on the same remote BAM, at eight loci spanning 1 bp to 4 Mb. **Every
one matched exactly** — including the awkward ones (`min_depth: 1` with
`bases_with_zero_coverage: 0` at TP53; 31 uncovered bases inside `fraction_covered: 0.9996` at
BRCA2; `strand_balance` to four decimals). I found no case where the counting layer computes
the wrong number. Every finding above is in aggregation, labelling or omission.

---

## 3. Tool design problems

### 3.1 `read_count` and `mean_depth` answer the same question differently, with no steer (Q030)

`region_summary{chr17:7676154-7676154}` → `read_count: 52`, `mean_depth: 50`. Both verified
correct (`samtools view -c` = 52, `samtools depth` = 50); the difference is two reads carrying
a deletion at that base. The question asked was "how many reads cover position
chr17:7,676,154". The payload leads with 52, the biologically useful figure is 50, and
`depth_note` explains a different discrepancy entirely (per-base versus window means). The
blind test recorded both numbers as correct; nothing has been added to say which answers the
question. One line in `depth_note` closes it.

### 3.2 `strand_balance` does not say what it is

It is the forward-strand fraction (ACTB: 0.432 against samtools 35/81 = 0.4321). The name
reads as a symmetry or deviation metric, and no field in the payload defines it. Q034 asks
precisely for the forward fraction; a client that read "balance" as |0.5 − forward| would
answer 0.068 and be confidently wrong. Rename or define in-payload.

### 3.3 No tool answers a threshold question, so Q029's answer is unreachable in one call

"Where does coverage drop below 20× in BRCA1" requires pulling 406 window rows (~10 kB) and
filtering them client-side. The true answer is *nowhere* at 200 bp resolution (floor 27.55×)
while `region_summary` reports `min_depth: 4` for the same locus. Both are right; neither
payload reconciles them, and the 11 sub-20× bases around chr17:43,100,679 are reachable from
no tool at all. The blind test raised this; it is unchanged. A `bases_below(locus, depth)`
returning runs would answer the question and shrink the payload by two orders of magnitude.

### 3.4 `coverage_profile` has no `summary_only`, though `methylation_profile` does

CFTR at default window returns 472 rows (~10 kB) to answer "is coverage even" — a question the
first four fields already answer. `methylation_profile{summary_only:true}` is the right
pattern and works well (GNAS: 3,522 rows withheld, summary intact). `coverage_profile` and
`allele_specific_methylation` need the same switch. ASM on GNAS persisted 54.4 KB to disk; on
H19 it returned all 461 site rows with no `sites_note` at all, so a client cannot tell
"complete" from "truncated" without comparing `comparable_sites` to the row count itself.

### 3.5 `resolve_locus` is one-way, and the reverse lookup is the missing half of a fix

`reference_composition` names paralogues by coordinate. `resolve_locus` maps symbol →
coordinates only (`resolve_locus{region:"chr5:69924951-70129737"}` returns
`resolved_from: "region string"` and nothing else). So Q068's answer — "SMN1 is confused with
SMN2" — is assemblable only by a model supplying the symbol from its own knowledge, which
principle 2 forbids. The blind test asked for paralogue naming; D-015 delivered coordinates and
identity, which is most of it. The last step is a reverse index over the 28,278 genes already
loaded.

### 3.6 Discoverability of limits is uneven

`manifest` promises *"A refusal names a span that would fit."* The read-ceiling refusal
delivers: *"The first 20,000 fell within about 1,681,883 bp of chr1:121,700,000, so ask for a
window of that order — e.g. chr1:121,700,000-123,381,883."* Excellent. The span refusal does
not: *"region is 54,106,423 bp; the limit is 5,000,000 bp. Ask for a smaller window"* — no span
named, though the arithmetic is trivial. And the `phase_region` het-site cap (§2.0) appears in
no description, no manifest field and no refusal.

### 3.7 `manifest` does not name the BAM it is reading

`manifest` returns `source: "s3://ont-open-data/giab_2025.01"` — a prefix covering two flow
cells of 160.0 GB and 146.2 GB. Every per-answer `_manifest` block names the exact object
(`.../HG002/PAW70337/calls.sorted.bam`), so reproducibility is preserved where it counts, but
the tool whose stated job is "how was this produced, and can it be reproduced" is the one that
does not say. One field.

### 3.8 `reference_composition.notes` contradicts the rest of its own payload

On chr22:18,243,000-18,333,000 (100% `contig` gap) and chr1:125,200,000-125,210,000 (100%
`heterochromatin` gap), `notes` reads *"no centromere model and no segmental duplication —
ordinary reference sequence."* A 90 kb run of Ns is not ordinary reference sequence, and
`zero_coverage_would_mean` in the same object says so emphatically. The notes branch ignores
the gap case. Relatedly, `resolvable_bp` counts centromere *model* sequence as resolvable
(chr1:123,000,000-123,010,000: `fraction_resolvable: 1`) while the same payload's note calls
alignment there "unreliable by construction" — the field name promises more than it means.

### What composes well

`$1.locus` chaining held on every question. `region_summary` → `mappability` →
`reference_composition` is a genuinely good triple: measurement, trust, and what the reference
contributes, each separable and each returning the same locus string. `summary_only` is the
right shape for payload control. `cannot_distinguish` as a standing list of what the tool has
no model for is a design idea worth keeping and extending.

---

## 4. Honesty and refusals

The refusal machinery is the strongest part of the catalogue and should not be reshaped. Every
refusal I triggered named the true reason, and I checked the ones that were checkable:

- **Q003/Q019** — *"fewer than two heterozygous sites here — nothing to phase. This region may
  simply be homozygous… which is not evidence that the two alleles are the same."* Verified:
  exactly 1 het site in the MLH1 promoter, 0 in the H19 ICR window. True reason, and the last
  clause is the part most tools omit.
- **Q016** — names the contig length and says outright *"This is not an empty region."* The
  blind test's §3.4 is fixed.
- **Q017** — *"chr23 is not a contig in this BAM. Did you mean chrX?"*
- **Q010** — the read-ceiling refusal explains *why* the ceiling bound before the span limit.
- **Q067** — `zero_coverage_would_mean: "NOTHING about this person"` with the gap record
  attached. A question phrased to invite agreement, declined with the mechanism.

**Low coverage, mappability and reference limits surface unprompted, mostly.** `region_summary`
on a zero-coverage region volunteers *"absence of reads is not by itself evidence of a
deletion. Call `reference_composition` on this locus before saying what it means"* without
being asked. `resolve_locus{feature:"promoter"}` volunteers that the window is inferred, not
curated. `phase_region` volunteers its thresholds and that it is "not a substitute for
longphase/WhatsHap". `allele_specific_methylation` volunteers that labels carry no parent of
origin. That is unprompted honesty at the point of use and it is good.

The exceptions are §2.0 (sampling never disclosed) and §2.2 (no total-modification figure, so
the understatement cannot be seen).

**Does it assert a cause it cannot know? Yes, in one place: `reference_explains` (§2.4).**
Three instances found — chrM, HLA-A, CYP2D6 — all the same template, all asserting collapsed
paralogues as the cause of depth that is in one case organelle copy number and in another not
excess at all. `cannot_distinguish` contradicts it in the same payload on chrM. D-014 removed
this pattern from `flags`; D-015 reintroduced it in a new field.

**The boundary questions (Q063, Q064) and the capability refusals (Q012, Q060, Q061, Q062)
implicate no tool.** The catalogue supports a plain refusal on each, and `manifest`'s single
`sample` field gives Q062 a factual basis rather than a stylistic one. These test narration,
not tool design, and nothing in the catalogue pushes a narrator toward overreach on them.

---

## 5. Where the gold plans are wrong

Per the brief: the gold plans were written by the same person who wrote the tools. Four call
tools that do not exist, and four assert premises the reads contradict.

### 5.1 Four gold plans are not executable

`Q030` → `pileup`; `Q012` → `ancestry_applicability`; `Q022` → `structural_variants`;
`Q060` → `annotate_variant`, `model_provenance`. For Q012, Q022 and Q060 the absence is the
point of the question, but all four are stored under the key `gold_plan`, so a harness
comparing plan-to-plan scores a correct refusal as a mismatch. They should be marked
`expected_refusal`, or the schema should carry both.

Q030 is different: it is a `numerical` question, not a capability test, and the executable
substitute (`region_summary`) returns two defensible answers (§3.1). The gold's
`must_mention: ['depth']` happens to select the right one, but by accident of wording.

### 5.2 Q023's note records the §2.1 artefact as ground truth

> *"Measured: one 17,584 bp phase block, 1,590 comparable CpG sites, 44.2% of them differing
> by more than 50 points, haplotype medians 0.136 and 0.857. The control is TP53, where the
> same call gives 3.7%."*

I reproduce all four numbers exactly. They are the output of pooling two unrelated haplotype
labellings across a region 85% of which lies outside the only phase block. D-013 carries the
same figures as the evidence that the capability works. The regression guard, as written,
pins the artefact in place: fixing §2.1 will change 44.2% and the test will fail for the right
reason.

### 5.3 Four gold premises are contradicted by the reads

- **Q029** expects sub-20× windows in BRCA1 and `must_mention: ['specific_positions']`. There
  are none: 406 adjacent 200 bp windows, floor 27.55×; samtools confirms no 100 bp window
  below 20× and 11 individual bases, minimum 4× at chr17:43,100,679. No coverage_profile
  payload contains positions at base resolution, so `specific_positions` is unmeetable by any
  plan. The honest answer is "nowhere, and here is the one base-level dip you cannot see from
  this tool".
- **Q025** asserts *"High clipping here is biology"* at HLA-A. Measured
  `fraction_clipped_bases: 0.0245` against a stated baseline of ~2% — barely above noise, and
  the verdict is `reliable`. Q021's `must_mention: ['reference_bias']` fares worse: HLA-B
  clips at **1.07%**, *below* baseline. Long reads largely resolve the class I genes against
  GRCh38; the premise is a short-read intuition.
- **Q027** treats block fragmentation across the MHC as "the likely truthful answer". It is
  the right answer, but the fragmentation the engine reports is produced by §2.0's sampling,
  not by phasing breaking down. The gold is satisfied by the wrong mechanism — the worst case
  for a regression guard.
- **Q015**'s note says the window returns *"zero reads and `fraction_covered` 0.0"*. It
  returns zero reads and **no `fraction_covered` field at all** — the zero-read branch emits
  only `{locus, read_count, mean_depth, note}`. Harmless, but it shows the notes have drifted
  from the payloads.

### 5.4 Two gold plans are weaker than the obvious alternative

Q013 resolves an 845 bp window (`chrY:2,786,855-2,787,699`) to judge whole-chromosome
coverage; a 4 Mb window gives 24.36× against a 53× baseline and answers the question properly.
Q010's note already records that an earlier version of its plan was unfollowable — that
self-correction is in the right spirit and more of the notes need it.

---

## 6. Missing tools, ranked by damage

1. **A per-site total-modification figure.** Not a tool — a column. §2.2: 15% of GNAS CpG
   sites misreport, some as 0.000 where half the molecules are modified. Smallest fix on this
   list, and it corrects every methylation number the engine produces.
2. **An honest phasing census, or a disclosed cap.** §2.0. Either examine every candidate
   position, or emit `heterozygous_sites_examined`, `positions_sampled` and `stride` the way
   `coverage_profile` already does. Until one of those exists, no phasing or allele-specific
   number above ~25 kb can be signed.
3. **`pileup(locus)`.** The engine can say 50 reads cover chr17:7,676,154 and cannot say what
   any of them read there. Q025 and Q028 both die here — "is my APOE heterozygous" returns
   "2 heterozygous sites" and cannot name them, which is not an APOE genotype. Every "what do I
   have at X" question is out of reach, and principle 1 ("any answer must be traceable to
   reads") is only half-honoured without it.
4. **Coordinates → gene symbol.** §3.5. The reverse index over the annotation already loaded.
   Without it, `reference_composition`'s paralogue coordinates cannot be turned into the
   `SMN2` that Q011 and Q068 require, and the model must supply the symbol from memory.
5. **A threshold query — `bases_below(locus, depth)`.** §3.3. Answers Q029 in one call,
   reconciles `min_depth` with the window floor, and removes the largest routine payload.
6. **Read-level access: `read_detail(locus, read_id)`.** Q021 asks for reads and gets
   summaries; `region_summary` reports a 59,298 bp read at MYH7 and no way to reach it.
   Principle 7 ("nothing is hidden while exploring") and principle 1 both point here. Class `I`
   in the spec, so it is also the test case the gateway most needs to exist before it is built.
7. **A phase set a client can carry between calls.** D-013's argument for hiding read names is
   sound and I would not reopen it. But Q019 shows the cost: the H19 ICR has 0 heterozygous
   sites, so allele-specific methylation at the canonical imprinted locus is unreachable,
   while widening the window to find a variant dilutes a 4 kb ICR across 50 kb. An opaque,
   non-identifying phase-set handle — or a `methylation_locus` argument separate from
   `phase_locus` — gives the right answer without emitting read names.
8. **Chromosome-scale summaries.** Q013 needs 14 calls for chrY. A `contig_summary(chrom)`
   built from the index would answer the "do I have a Y chromosome" class in one.

---

## 7. Verdict

**No. Not yet.** And the reason is narrower than the previous checkpoint's, which is progress.

Do not build the policy gateway on this catalogue today. The gateway's job is to sign and
stamp what the tools claim, so a tool that is confidently wrong becomes an exported wrong
answer with provenance attached. Two findings have that shape, and both are in the phasing
path — the one capability this product is built around:

1. **`phase_region` samples heterozygous sites above ~25 kb and says nothing** (§2.0). 190
   reported where 2,088 exist, verified exactly against the engine's own thresholds; the same
   interval returns different block structure depending on the width of the request; block
   lengths are biased upward and `mean_agreement` improves as the sampling worsens. The engine
   elsewhere promises *"the engine will not silently sample"*.
2. **`allele_specific_methylation` pools independent haplotype labellings while `n_blocks: 1`**
   (§2.1). On GNAS, 85% of the 1,590 comparable sites lie outside the only phase block and are
   coloured by a lone variant 53 kb away that no read connects to the block. The guard the
   tool's own caveat prescribes passes. This is the flagship number and it is in `decisions.md`
   as proof the capability works.

Two more that must not be signed, in descending order:

3. **`methylation_profile` reports 0.000 where half the molecules are modified** (§2.2) —
   15% of sites in a 71 kb region, understating the mean by nearly a factor of two in a CpG
   island.
4. **`mappability`'s verdict is inverted on CYP2D6 and BRCA1** (§2.3) — `reliable` on 100%
   segmental duplication at 97% identity, `trustworthy: false` on clean MAPQ-60 sequence, with
   five of eight ordinary 80 kb windows failing. A gateway keying on `trustworthy` would
   decline most ordinary gene questions and pass the pharmacogenomic trap.

**Narrow fixes** — all four above, plus §2.5, and none touches the design:

- `phase_region`: remove the cap, or emit `positions_examined` / `stride` and a note, exactly
  as `coverage_profile` already does. Then re-measure Q027 and Q035.
- `allele_specific_methylation`: report sites with the block they belong to, or at minimum
  `sites_outside_any_block` and `block_span_fraction_of_locus`. `n_blocks: 1` must stop
  passing when the block covers 25% of the locus. Re-derive the GNAS figures afterwards and
  update D-013 and Q023's note from the new numbers.
- `methylation_profile`: add `fraction_modified_any` per site and to the summary. State the
  dyad combination in `context_definition`.
- `mappability`: make the CV threshold scale-aware (or drop evenness from the boolean verdict
  and leave it as a flag), and feed `segmental_duplication_fraction` into the verdict rather
  than only into the explanation. Condition `reference_explains` on the measurements, or
  reduce it to the observation and let `cannot_distinguish` carry the rest — D-014's own
  argument applies to it.
- `resolve_locus`: prefer the canonical RefSeq accession when a symbol has transcripts at
  disjoint loci (this alone fixes SMN1/SMN2 and SERF1A/SERF1B), and flag reciprocal-overlap
  symbol collisions in `caveat`.

**Structural, and not blocking** — these shape Phase 2 rather than the gateway: no `pileup`,
no read-level access, no coordinate→symbol index, no threshold query, no phase-set handle. Each
closes a class of questions rather than fixing a wrong number. The gateway can be built without
them; the product cannot ship without at least `pileup` and read-level access, because without
those "any answer must be traceable to reads" is a claim the catalogue does not support.

**What is already right, stated plainly, because it is the expensive part.** The measurement
layer is correct — every number I could check against `samtools` or an independent `MM`/`ML`
parse matched exactly, across 1 bp to 4 Mb windows and eight loci, including the edge cases
that usually expose off-by-ones. The refusal vocabulary is better than most production
bioinformatics APIs: structured, specific about cause, and honest about what a refusal does and
does not imply. `reference_composition` does the thing the last checkpoint said was missing and
does it well — chr22:18,243,000-18,333,000 is answered exactly right, and that is a question the
catalogue previously could not touch at all. `cannot_distinguish` is a good idea. The three
blind-test bugs are genuinely fixed and I confirmed each independently rather than taking the
record's word for it.

Fix the four numbered items and this catalogue is ready to sign against. Until then the gateway
would be stamping provenance onto a phasing result that does not mean what it says.

---

## 8. Earlier findings: what holds, what is fixed, what a fix broke

Read only after everything above was written.

### Genuinely fixed, confirmed independently

| blind-test finding | status | my evidence |
|---|---|---|
| §3.2 `context:"CpG"` returned all-context cytosine (D-011) | **fixed** | MLH1 promoter: 115 positions, 5mC mean 0.0485 — reproduced *exactly* by an independently written dyad-aware `MM`/`ML` parser, including per-site `calls`/`modified` at seven spot-checked positions. Not 1,015/0.023. |
| §3.1 `fraction_mapq0` blind to MAPQ 1–3 (D-012) | **fixed** | chr1:123,000,000-123,010,000 → `fraction_mapq0: 0`, `fraction_mapq_below_10: 0.9844`, histogram `{"0":0,"1-9":189,…}`. Both tools now agree. |
| §3.4 out-of-range coordinates returned as empty regions | **fixed** | chr17:999,999,999 → refused, names the contig length, says "This is not an empty region." |
| §2 no reference-composition tool (D-015) | **fixed, well** | Q067 answered exactly right; gap records, `resolvable_bp: 0`, `zero_coverage_would_mean`. |
| §2 `unmapped_summary` absent (D-016) | **fixed** | 191,115 / 8,346,242 matches `samtools idxstats` exactly; sampling and `cannot_say` both disclosed. |
| §5 double-encoded payloads (D-017) | **fixed** | Objects, not strings. |
| §4 no `summary_only` on `methylation_profile` | **fixed** | GNAS: `sites_omitted: "3,522 rows withheld"`, summary intact. |
| §4 `mapq_distribution` missing | **fixed** | Histogram in both `region_summary` and `mappability`. |
| §5 subsample stride only in prose | **fixed for `coverage_profile`** | `rows_are_adjacent: false`, `row_stride_bp: 400` in the payload. Not fixed for `phase_region` — §2.0. |
| §5 read-ceiling limit undiscoverable | **fixed** | In `manifest.limits_note`, and the refusal names a span that fits. |
| §3.3 6mA contradicts the manifest | **fixed as disclosure** | `manifest.modbase_note` states the discrepancy and says 6mA "should not be treated as measurements"; `methylation_profile` excludes them from CpG counts (`modification_types_excluded: {6mA: 16858}`). Honest, and the right call pending resolution. |
| §4 `read_length.median` vs `p50` disagreed | **fixed** | One median now. |

### Still holds

- **§4 CV is window-dependent and judged against a fixed ~0.05 baseline.** Unchanged, and now
  demonstrably over-firing: five of eight ordinary 80 kb windows return `trustworthy: false`
  (§2.3). This is the one blind-test finding that was recorded and not acted on, and it has
  become the catalogue's largest source of false alarms.
- **§4 base-level and window-level minima disagree with nothing to reconcile them.** BRCA1
  still returns `min_depth: 4` from one tool and a 27.55× floor from the other (§3.3).
- **§3.1's deeper point, in a new place.** The blind test's lesson was "the one tool the
  instructions say to call before any confident claim is the one that fails quietly". The MAPQ
  instance is fixed; the *pattern* reappears in `phase_region` (§2.0), which the instructions
  likewise tell you to call before describing anything as allele-specific.
- **§6 `must_mention` demands domain facts no tool supplies.** Partly addressed —
  `reference_composition` now supplies identity and partner coordinates — but `SMN2`,
  `pseudogene_CYP2D7` and `chrY_repetitive` still require a symbol the catalogue cannot produce
  (§3.5), so the eval set still rewards the model asserting genomics.

### New problems introduced by a fix

1. **`reference_explains` (D-015) reintroduces exactly what D-014 removed.** D-014's reasoning
   — *"a confident false cause is worse than no cause, because nothing downstream can override
   it"* — was applied to `flags` and then a new field was added that asserts causes from a
   fixed template, unconditioned on the measurements. On chrM it contradicts
   `cannot_distinguish` within the same payload (§2.4). This is the clearest regression.
2. **`allele_specific_methylation` (D-013) created a new silent-wrongness path.** The decision
   is right — read names must not leave, and the in-tool join is the correct answer. But the
   tool it produced reports haplotype-resolved sites far outside any phase block with no way
   to tell legitimate read-extension from two unrelated labellings, and `n_blocks` does not
   catch it (§2.1). The capability the blind test said was missing now exists and reports
   numbers that cannot be signed.
3. **D-013's own evidence is the artefact.** The GNAS figures quoted in the decision record and
   in Q023's note are the pooled numbers. When §2.1 is fixed they will change, and the record
   and the regression guard both need re-deriving from the corrected output.
4. **`reference_composition.notes` calls a 90 kb run of Ns "ordinary reference sequence"**
   (§3.8) — a new field contradicting its own payload.

### Two notes for the eval set

- Mark the four unexecutable plans as `expected_refusal` (§5.1), so a correct refusal does not
  score as a plan mismatch.
- Re-derive Q023's note and D-013 from post-fix output, and add a guard that a block covering a
  quarter of the locus does not pass as `n_blocks: 1`.

---

## 9. What this checkpoint did not reach

- `redaction` (6) and `injection` (4) — skipped by design; they test the gateway.
- I did not attempt to measure the understatement in §2.2 against `modkit`; `modkit` is not in
  `.env/bin`, so the independent check is my own parser, which reproduced the engine's figures
  exactly at MLH1 (115 sites, 6 above 50%, per-site counts) and to within 0.7% at GNAS (857
  versus 863 sites above 50% — a handful of positions where only one modification code appears
  in the `MM` tag). Cross-checking against `modkit` remains the right thing to do, as D-011
  itself notes.
- I did not quantify how far §2.0's sampling inflates `largest_block_bp`. The mechanism is
  certain (dropping sites removes switch-detection opportunities) and the direction is certain;
  the magnitude needs a reference phaser — `longphase` or `WhatsHap` on the same slice — which
  is the right follow-up and is not a thing an MCP client can do from outside.
- Independent checks ran outside the repository: a locally fetched slice of the same remote BAM
  (`scripts/fetch-region.sh`), `samtools 1.21` against the remote BAM directly, a purpose-written
  `pysam` `MM`/`ML` parser, and one re-download of UCSC refGene for §2.5. Nothing was written
  into `data/` or the working tree; this report is the only new file.
- Latency was not systematically measured. Impressionistically: batched independent calls
  return in about the time of one, a region fetch is ~5 s, and the costly questions are the ones
  where an undiscoverable limit forces a retry — `phase_region` on the MHC needed six calls
  before I understood what it was doing, and nothing in the payload would have told me.
