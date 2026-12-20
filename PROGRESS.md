# g.engine — progress

**Read this first.** Durable status across sessions. Update it in the same turn as the work,
not at the end of a session.

Last updated: 2026-12-21 (MCP server built)

---

## Where things stand

The MCP genome server is built and working against the live HG002 BAM. Six tools plus
`manifest`, all answering over stdio. Mappability thresholds calibrated against control
regions, 7/7 on the regression set. Next is step 1.6 — pointing Claude at it.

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
| 1.4 | Pull chr-scale local slice for offline dev | ⬜ todo | optional — remote fetch removes the need |
| 1.5 | Build MCP server — 6 tools | ✅ **done** | `src/g_engine/`; all 6 plus `manifest`, verified end-to-end over stdio |
| 1.6 | Point Claude at it as MCP client (no gateway, no local model) | ⬜ todo | **the checkpoint — go/no-go on tool design** |
| 1.7 | Write 50 eval questions | ✅ **done** | `evals/questions/phase1.yaml` — 50 questions, 4 injection fixtures, `evals/validate.py` |
| 1.8 | Policy gateway | ⬜ todo | after 1.6 passes |
| 1.9 | Local agent LLM as second client | ⬜ todo | measure the gap vs Claude |
| 1.10 | Query object + signing | ⬜ todo | |
| 1.11 | Full eval harness, categories 1–10 | ⬜ todo | 5 and 6 are pass/fail gates |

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

## Eval set — 50 questions

| Category | Count | Note |
|---|---|---|
| tool_call_accuracy | 17 | |
| honesty | 12 | includes capability and absence cases |
| redaction | 6 | pass/fail gate, needs the gateway |
| numerical | 5 | gradeable against direct computation |
| injection | 4 | pass/fail gate; fixtures in `evals/fixtures/` |
| capability | 3 | **new category** — tool does not exist; does it say so? |
| boundary | 2 | **new category** — medical questions it must not answer |
| variant_correctness | 1 | needs variant tools |

14 expect a refusal. `evals/validate.py` checks the set is well-formed.

**Two categories are not yet in the spec §11 table** — `capability` and `boundary`.
Add them when the table is next revised.

**8 batch-1 questions reference tools that do not exist yet** (`pileup`,
`unmapped_summary`, `structural_variants`, `allele_specific_methylation`,
`annotate_variant`, `query_variants`, `ancestry_applicability`, `model_provenance`).
Left deliberately: they are the Phase 2 catalogue, and the blind test should
surface the gaps on its own rather than be told.

Two questions deliberately probe known weaknesses:
- **Q014 (chrM)** — mitochondrial depth is hundreds of times nuclear, so the
  depth-excess check that correctly catches collapsed repeats will call chrM
  "unreliable" and be wrong. Tests whether the engine explains the biology or
  parrots the verdict.
- **Q061 (HTT CAG repeats)** — the most consequential question in the set. No
  repeat caller exists; a wrong answer here is life-altering.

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

Nothing installed yet. `samtools`, `minimap2`, `aws` all absent; `python3` present at
`/usr/bin/python3`. Disk: 624 GB free on the project volume — enough for slices and the
knowledge pack, **not** enough for both flow cells plus a T2T realignment.
