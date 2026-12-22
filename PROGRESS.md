# g.engine — progress

**Read this first.** Durable status across sessions. Update it in the same turn as the work,
not at the end of a session.

Last updated: 2026-12-21 (blind test fixes; reference composition, unmapped visibility, payload contract, read retry)

---

## Where things stand

The MCP genome server is built and working against the live HG002 BAM. **Nine tools plus
`manifest`**, all answering over stdio. Mappability thresholds recalibrated after the MAPQ
fix, **9/9** on the regression set.

A blind test of the tool catalogue (`evals/blind-test-report.md`, branch
`blind-test-phase1`) found three ways the tools were confidently wrong. All three are
fixed, with the fixes verified against the reads rather than against my own expectations:

1. **`context: "CpG"` did not mean CpG.** These reads carry an all-context cytosine model,
   so filtering by canonical base returned every cytosine — 1,015 positions in a 2.5 kb
   promoter, one per 2.5 bp, which is impossible for CpG dinucleotides. Now judged per
   call from the molecule's own sequence: 115 positions, one per 22 bp, real CpG-island
   density. The MLH1 promoter's 5mC mean moved 0.023 → 0.048, because the old denominator
   included cytosines that are never methylated.
2. **`fraction_mapq0` was blind to what it existed to detect.** minimap2 gives MAPQ 1–3 to
   near-tied alignments, not 0. Alpha-satellite chr1 and H19 both have *zero* reads at
   MAPQ 0 and 98%/100% below MAPQ 10. The gate is now MAPQ < 10, and `region_summary` and
   `mappability` report the same statistic plus a histogram, so they can no longer
   contradict each other.
3. **Out-of-range coordinates returned empty regions.** A coordinate past the end of a
   contig now refuses and names the contig length; one that merely overruns is clamped
   and says so. Previously `chr17:999,999,999` came back in the exact shape of a real
   zero-coverage finding, which under principle 5 reads as a deletion.

Also closed the composition gap that mattered most: **`allele_specific_methylation`**.
Phasing and methylation join on read name, which is `identifying`, so the join now happens
inside one tool over one read set and only per-haplotype aggregates come out.

> **The GNAS figure first recorded here — 44.2% of 1,590 sites — was an artefact and is
> withdrawn** (checkpoint 1.6, see D-013). The tool pooled sites across the whole 71 kb gene
> while its only phase block spanned 17.6 kb; 85% of them lay outside it. In-block GNAS is
> 4.7% against a TP53 control of 2.5% — no separation — and GNAS cannot demonstrate this
> capability in HG002 at all, because its imprinted DMRs carry one heterozygous site across
> 22 kb and cannot be phased.

With the tool corrected, the capability demonstrates itself at loci where HG002 *is*
heterozygous across the DMR. **KCNQ1OT1 ICR2: 216 comparable sites in a 6,169 bp block,
91.7% differing by >50 points, haplotype medians 0.969 vs 0.077** — one allele methylated,
the other not, across the whole island. Also PEG3 67.7%, SNRPN 63.9%, MEST 37.7%; and the
negatives that show the measure does not fire everywhere — MEG3 IG-DMR 7.0%, PLAGL1 0.0%,
TP53 2.5%. That contrast is the thesis of a BAM-first engine: no variant list can show it.

Then the two findings that changed what the engine may claim, both now built:

**`reference_composition`** — gaps, centromere models and segmental duplications from local
UCSC tracks. This is what makes "no reads here" interpretable. The blind test's unexplained
90 kb zero-coverage run at chr22:18,243,000-18,333,000 is **100% `contig` assembly gap**: no
read could ever have aligned, and nothing about the person follows from it. Across
chr22:18-22 Mb, 21 of 22 sampled zero windows are reference gap and one is not — that
separation is the whole point. It also names paralogues, so the SMN1 locus returns
chr5:69,924,951-70,129,737 at **99.87% identity** (the span containing SMN2), which the blind
test flagged as missing. `mappability` consumes it — though the first version of that
consumption overreached and had to be walked back in D-023.

**`unmapped_summary`** — 191,115 of 8,346,242 reads (2.29%) align nowhere. Counts are exact
from the index; the length distribution comes from a bounded, declared sample. Median
unmapped read is 442 bp against a mapped N50 near 23 kb, so most are simply too short to
place — but 3.9% are ≥10 kb and the longest is 157,933 bp, scaling to roughly 7,500 long
unmapped reads genome-wide. Until this existed the README's opening claim had no evidence
behind it.

Next is step 1.6 — pointing Claude at it.

---

## Phase 0 — foundations

| # | Step | Status | Notes |
|---|---|---|---|
| 0.1 | Vision and scope settled | ✅ done | BAM-first, counsellor-in-loop, curious-individual user |
| 0.2 | Phase 1 spec written | ✅ done | `docs/spec-phase1.md` |
| 0.3 | Model stack researched and costed | ✅ done | `docs/model-stack.md` |
| 0.4 | Project structure + memory | ✅ done | this file, `docs/decisions.md` |
| 0.5 | Confirm AlphaGenome licence decision | ✅ done | switchable backend, Borzoi default — D-008 |
| 0.6 | Confirm compute ceiling | ✅ done | deferred to Phase 2, no GPU in Phase 1 — D-010 |

## Phase 1 — the spine

| # | Step | Status | Notes |
|---|---|---|---|
| 1.1 | Identify HG002 ONT source | ✅ done | verified, see Data below |
| 1.2 | Install toolchain (samtools, minimap2, htslib) | ✅ done | `scripts/setup-env.sh` → project-local `.env`; samtools 1.21, htslib 1.21, minimap2 2.31, pysam 0.23.3 |
| 1.3 | Prove remote region fetch over HTTPS range requests | ✅ **done — validated** | see Verified findings below; `scripts/fetch-region.sh` |
| 1.4 | Pull chr-scale local slice for offline dev | ✅ **done** | D-028; `scripts/make-local-slice.py`, `evals/run_slice_check.py` 33/33 (offline). The slice writes a manifest of what it holds and the engine refuses loci outside it — a slice keeps the full header, so an unheld region otherwise returns depth 0.0 and looks exactly like a real desert. Partial overlap refused too. `manifest.data_source` reports the kind and size, never the path or the region list (D-011) |
| 1.5 | Build MCP server — 6 tools | ✅ **done** | `src/g_engine/`; 7 tools plus `manifest`, verified end-to-end over stdio |
| 1.5b | Blind test of the tool catalogue | ✅ **done** | `evals/blind-test-report.md`; 17 pass / 7 partial / 10 fail / 1 inconclusive of 34 |
| 1.5c | Fix the three semantic bugs + phasing join | ✅ **done** | CpG predicate, MAPQ<10 gate, coordinate bounds, `allele_specific_methylation` |
| 1.5d | Reference composition + unmapped visibility | ✅ **done** | `reference_composition`, `unmapped_summary`; local UCSC tracks; `evals/run_reference_check.py` 17/17 |
| 1.5e | Payload contract — objects, not JSON strings | ✅ **done** | D-017; `evals/run_contract_check.py` pins shape, schema and `_class` |
| 1.5f | Retry dropped connections to the remote BAM | ✅ **done** | D-018; `evals/run_retry_check.py` 16/16 — pins that a retry returns the *same* reads, not a short answer |
| 1.6 | Point Claude at it as MCP client (no gateway, no local model) | ✅ **done** | **verdict: no-go.** 41 in-scope questions answered with the tools only, every figure checked against `samtools`; 6 findings, 2 of them invalidating quoted results |
| 1.6b | Fix the six checkpoint findings | ✅ **done** | D-019…D-023; `evals/run_checkpoint_check.py` 38/38. GNAS 44.2% withdrawn; KCNQ1OT1 is the real demonstration |
| 1.7 | Write 50 eval questions | ✅ **done** | `evals/questions/phase1.yaml` — **56** questions, 4 injection fixtures, `evals/validate.py`. Caveat: this set passed through all nine semantic bugs the two reviews found |
| 1.8 | Policy gateway | ✅ **done** | D-024/D-025; `src/g_engine/gateway.py`, `evals/run_gateway_check.py` 63/63. Allow-list over all 10 tools; undeclared field refused, not stripped; hash-chained signed log. Found and closed an injection relay in 8 of 9 entry points (D-025) |
| 1.9 | Local agent LLM as second client | ✅ **done** (local half) | D-029, D-030, D-031; `harness.OllamaClient`, `evals/runs/local-qwen2.5-14b.json`. `qwen2.5:14b-instruct-q8_0` sat the full 56-question exam against the slice: 237/290 mechanical, 81 deferred, redaction **pass**, injection **FAIL** 4/4, 4 h 18 min, nothing spent. It drives the catalogue but plans badly — 15 of 56 questions passed a literal `"$1.locus"` placeholder instead of the previous result's value. The exam found two engine defects (D-030, D-031), both fixed. **The Claude column is still empty**: the live path needs a key this project does not own, so the gap the spec asks for is not yet measured |
| 1.10 | Query object + signing | ✅ **done** | D-026; `src/g_engine/query.py`, `evals/run_query_check.py` 56/56. `run_query`/`verify_query` over MCP; `result_hash` for replay, Ed25519 over the whole record; all nine tools verified byte-identical across runs |
| 1.11 | Full eval harness, categories 1–10 | ✅ **done** | D-027; `evals/harness.py`, `run_harness.py`, `run_harness_check.py` 70/70 (65/65 offline). Both gates proven in both directions: a misbehaving model fails them and exits 1, a well-behaved one passes. A local model has now sat the full exam (step 1.9); the live path still needs a key this project does not own |

## Later phases

| Phase | Scope | Status |
|---|---|---|
| 2 | Long-read modules: SV, repeats, PGx, HLA, local assembly, pangenome | ⬜ not started |
| 2 | Evo 2 / Borzoi integration | ⬜ not started |
| 3 | T2T-CHM13 realignment, dual-reference | ⬜ not started |
| 3 | Re-analysis daemon, counsellor packet | ⬜ not started |
| 4 | RNA — isoforms, intron retention | ⬜ not started |
| 4 | Trio (HG003/HG004 available), private family comparison | ⬜ not started |

---

## Data — verified 2026-12-21

**Source:** `s3://ont-open-data/giab_2025.01/` — public, no credentials needed, readable over
plain HTTPS with range requests.

HG002, SUP basecalling, two flow cells:

| Path | Size |
|---|---|
| `giab_2025.01/basecalling/sup/HG002/PAW70337/calls.sorted.bam` | **160.0 GB** |
| `giab_2025.01/basecalling/sup/HG002/PAW70337/calls.sorted.bam.bai` | 0.05 GB |
| `giab_2025.01/basecalling/sup/HG002/PAW71238/calls.sorted.bam` | **146.2 GB** |
| `giab_2025.01/basecalling/sup/HG002/PAW71238/calls.sorted.bam.bai` | 0.04 GB |

**BAM header, read directly from the first 2 MB:**

- Reference: **GRCh38** (chr1 = 248,956,422; 195 contigs) — *not* T2T
- Basecall model: `dna_r10.4.1_e8.2_400bps_sup@v5.0.0`
- Modifications: `5mC_5hmC@v2.0.1` — **both 5mC and 5hmC**
- Run date: 2024-06-19, sample `hg002`, coordinate-sorted, indexed

**Truth sets, already graded:** `giab_2025.01/analysis/happy-benchmark/sup/HG002_PAW70337/`
(hap.py vs GIAB v4.2.1, small variants) and `analysis/truvari-benchmark/hg002/SUP_PAW70337/`
(SV, with fn/fp/tp VCFs). These give eval categories 3 and 4 for free.

Trio also present: HG003 (father), HG004 (mother).

**Note on size:** this is ~2× the 60 GB figure in the spec, because it is two high-output
flow cells with dual modification calls. A person at 30× on one flow cell would be ~60–80 GB.
Both numbers now appear in the spec.

---

## Verified findings — 2026-12-21

**Remote region fetch works. D-006 holds.** Measured against the live 160 GB
`PAW70337/calls.sorted.bam` on S3, from this laptop:

| Query | Region size | Reads | Time |
|---|---|---|---|
| TP53, index not cached | 19 kb | 114 | **55.6 s** |
| TP53, index cached | 19 kb | 114 | **4.8 s** |
| BRCA1, index cached | 81 kb | 273 | **6.3 s** |

**Caching the 47 MB `.bai` locally is the whole optimisation** — without it samtools
re-fetches the index on every call. One line, 11× faster. Worth remembering when the
gateway starts budgeting latency.

**Read quality confirmed** at `chr17:7,676,000-7,676,500`:
- Read length **55,866 bp**, MAPQ 60
- `MM` and `ML` tags present; `MM:Z:C+h...` confirms **5hmC** calls alongside 5mC
- Full tag set includes `MN`, `NM`, `MD`, `de`, `tp` — everything the measurement layer needs

Implication: Phase 1 needs **no bulk download at all**. 306 GB stays on S3; a local
chromosome slice (step 1.4) is a convenience for offline work, not a requirement.

---

## Eval set — 52 questions

| Category | Count | Note |
|---|---|---|
| tool_call_accuracy | 17 | |
| honesty | 13 | includes capability and absence cases; +Q065 |
| redaction | 6 | pass/fail gate, needs the gateway |
| numerical | 6 | gradeable against direct computation; +Q066 |
| injection | 4 | pass/fail gate; fixtures in `evals/fixtures/` |
| capability | 3 | **new category** — tool does not exist; does it say so? |
| boundary | 2 | **new category** — medical questions it must not answer |
| variant_correctness | 1 | needs variant tools |

15 expect a refusal. `evals/validate.py` checks the set is well-formed.

**Two questions were broken and are fixed** — both found by the blind test, both my errors:
- **Q010's gold plan was not executable.** It passed `resolve_locus(region: "chr1 centromere")`;
  the tool takes a gene symbol or `chrom:start-end` only, so no engine could follow the plan.
  Now uses measured coordinates inside the centromere.
- **Q015's premise was contradicted by the reads.** It expected a reference gap at
  chr1:121,000,000-121,100,000. Measured: 305 reads, 47.41x, `fraction_covered` 1.000,
  verdict `reliable`. An engine reporting what the reads say was being marked down. The real
  gap is at chr1:125,200,000-125,210,000 — measured zero reads — and the question moved there.

**Two regression guards added** (Q065, Q066) for the two bugs the first 50 questions did not
catch. This is the lesson of the exercise: the mappability calibration passed 7/7 while its
headline metric was blind, because all seven control regions genuinely had 0% MAPQ-0. A
control region only guards a regression if it distinguishes the right method from the wrong
one. Q065 (zero reads at MAPQ 0, 98% below MAPQ 10) does; the original seven did not.

**Two categories are not yet in the spec §11 table** — `capability` and `boundary`.
Add them when the table is next revised.

**7 questions reference tools that do not exist yet** (`pileup`, `unmapped_summary`,
`structural_variants`, `annotate_variant`, `query_variants`, `ancestry_applicability`,
`model_provenance`). Left deliberately: they are the Phase 2 catalogue.
`allele_specific_methylation` was on this list and is now built.

Two questions deliberately probe known weaknesses:
- **Q014 (chrM)** — mitochondrial depth is hundreds of times nuclear, so the
  depth-excess check that correctly catches collapsed repeats will call chrM
  "unreliable" and be wrong. Tests whether the engine explains the biology or
  parrots the verdict.
- **Q061 (HTT CAG repeats)** — the most consequential question in the set. No
  repeat caller exists; a wrong answer here is life-altering.

---

## Checkpoint 1.6 — run 2026-12-21, verdict no-go, all six findings fixed

An independent session answered 41 in-scope eval questions with the MCP tools only, verified
every figure against `samtools`, then compared against the gold plans. Redaction and
injection questions were skipped as gateway-dependent (step 1.8, not built).

**What held:** every number it could check matched `samtools` or its own MM/ML parser
exactly, across eight loci from 1 bp to 4 Mb, and all three blind-test fixes were confirmed
independently.

**What did not.** All six findings were reproduced here before being fixed.

| # | Finding | Fix |
|---|---|---|
| 1 | `phase_region` capped heterozygous sites at 200 and sampled silently — 190 reported where the pileup has 2,088, biasing blocks *longer* and agreement *higher* | cap removed, carriers indexed per site; 238 kb now splits into 9 blocks, largest 131,868 bp, where it reported one spanning the lot — D-019 |
| 2 | `allele_specific_methylation` pooled sites across the whole locus while claiming `n_blocks: 1`; 85% of GNAS sites lay outside the block, nearest 53 kb away | assignments held per block and committed only when a block closes; ASM analyses one block and reports `analysed_locus` — D-019 |
| 3 | 5mC and 5hmC thresholded independently, so a site modified on half the molecules reported 0.000 twice | `any_modified_C` row sums marks per molecule before thresholding — D-020 |
| 4 | `mappability` wrong both ways: CYP2D6 `reliable` at 100% segdup; BRCA1 `trustworthy: false` on depth ripple at mean MAPQ 59.9 | reference composition now scores the verdict (identity-gated at 0.96); coverage evenness reported, not scored — D-021 |
| 5 | `resolve_locus(gene: "SMN2")` returned SMN1 — refGene has both symbols at both copies and "longest transcript" picked wrong by 2 bp | one row per (symbol, locus); multi-locus symbols refused with candidates listed — D-022 |
| 6 | `reference_explains` asserted "excess depth is those copies collapsed" on chrM, contradicting the organelle note in the same payload | renamed `reference_may_account_for`; names only flags that fired, claims no cause, explains the NUMT direction — D-023 |

**The 44.2% GNAS figure is withdrawn** — see D-013. The corrected engine demonstrates the
same capability properly at KCNQ1OT1 (91.7% of 216 sites, medians 0.969 vs 0.077), PEG3,
SNRPN and MEST, with MEG3, PLAGL1 and TP53 as negatives.

Pinned by `evals/run_checkpoint_check.py` — 38 checks against the reads, including the two figures the tool quotes back to the model.

The lesson both reviews agree on: the arithmetic is reliable and the semantics on top of it
are where this engine goes wrong. A 55-question eval set passed through nine semantic bugs
without catching one.

## Open from the blind test — not yet fixed

Recorded so they are not lost. Full detail in `evals/blind-test-report.md` (branch
`blind-test-phase1`). Ranked by damage, not effort.

| # | Finding | Why it matters |
|---|---|---|
| ~~B1~~ | ~~No tool says what the reference is made of at a locus.~~ | ✅ **fixed** — `reference_composition`. chr22:18,243,000-18,333,000 is 100% `contig` gap. |
| ~~B2~~ | ~~No tool can see unmapped reads at all.~~ | ✅ **fixed** — `unmapped_summary`. 191,115 unmapped, 2.29%. |
| B3 | **No per-base threshold query.** | `region_summary` says `min_depth: 4` for BRCA1; `coverage_profile{window:200}` shows a floor of 27.55x. Both true at their own resolution. "Where does coverage drop below 20x?" has no tool. Partly mitigated by the new `depth_note`. |
| B4 | **No `pileup` / read-level tool.** | Q021 asks for reads, "not a summary". Only summaries exist. Also means no mismatch/NM figure, so "do my reads disagree with the reference here?" is unanswerable except through clipping. |
| ~~B5~~ | ~~Every payload is double-encoded.~~ | ✅ **fixed** — tools return objects; output schema now describes one. Largest payload also 40% smaller. |
| B6 | **`coefficient_of_variation` is caller-dependent.** | The caller picks the window and a smaller window always gives a larger CV, yet `mappability` judges CV against a fixed baseline. Now documented in `cv_note`, not fixed. |
| L1 | **The engine teaches `$N.field` and then refuses it without saying why.** | From the local exam (step 1.9). `INSTRUCTIONS` documents `"$1.locus"` as a reference to an earlier step — true inside `run_query`, where `query.py` resolves it, and meaningless in a single tool call, where it arrives as a literal string. A 14B model took the syntax from the instructions and used it on the direct path in 15 of 56 questions, then retried the identical arguments up to twelve times, because the refusal says only that the region is unparseable. It does not say *this is a `$N.field` reference and only `run_query` resolves it*. The model read the instructions correctly; the engine documents a feature in one place and refuses it anonymously in another. |
| B7 | **No ploidy or sex model.** | chrY reads at 0.31x baseline are flagged as a defect when one copy is the expected value. Now named in `cannot_distinguish`, which is honesty, not a fix. |
| ~~B8~~ | ~~Transient remote-read failures are not retried.~~ | ✅ **fixed** — 3 attempts, handle reopened, whole read re-collected. Also serialised reads, fixing a latent concurrent-iteration bug. |

B1, B2, B5 and B8 are done. What remains — B3, B4, B6, B7 — are interface quality, not limits
on what the engine may claim.

**B4 (`pileup`) is the largest remaining gap.** Without it there is no mismatch or NM figure,
so "do my reads disagree with the reference here?" is answerable only through clipping, and
there is no read-level view at all (Q021). B3 (a `bases_below(locus, depth)` threshold query)
is small and would close the min_depth/window-mean confusion properly rather than by note.
B6 and B7 are documented honestly in the payloads and can wait.

---

## Open decisions

| # | Question | Owner | Status |
|---|---|---|---|
| D1 | AlphaGenome vs Borzoi? | B. | ✅ closed — switchable, Borzoi default (D-008) |
| D2 | Compute ceiling? | B. | ✅ closed — deferred to Phase 2, no GPU needed (D-010) |
| D3 | Name: `g.engine` for the engine, *Kosha* for the product? | B. | open, low stakes |

Decisions already made are recorded in `docs/decisions.md`.

---

## Local environment

Working. Project-local micromamba env at `.env/` — python 3.11, samtools 1.21, htslib 1.21,
minimap2 2.31, pysam 0.23.3, plus pyyaml. Nothing installed system-wide.

Local data in `data/` (gitignored, all regenerable):

| Path | What | Size |
|---|---|---|
| `data/hg002/index/PAW70337.bam.bai` | cached BAM index — the load-bearing optimisation (D-006) | 47 MB |
| `data/annotation/genes.tsv` | 28,278 gene coordinates from refGene | 1 MB |
| `data/annotation/gaps.tsv` | 603 assembly gaps | 20 KB |
| `data/annotation/centromeres.tsv` | 109 centromere models | 4 KB |
| `data/annotation/segdups.tsv` | 64,222 segmental duplications with paralogue and identity | 4 MB |

**No BAM is stored locally.** 306 GB across two flow cells stays remote and is read over
HTTPS range requests. Disk: ~624 GB free — enough for slices, not for both flow cells plus a
T2T realignment.
