# Kosha — Phase 1 Build Spec

*Working name. A private, BAM-first interpreter for your own nanopore genome.*

Author: B. · Draft 1 · 21 December 2026

---

## 0. What this is

Every consumer genomics product collapses a genome into a list of differences from a
reference and shows you the list. Kosha does the opposite: **the aligned reads are the
product, and the variant list is one derived view among many.**

A person who has sequenced themselves on nanopore gets a device that holds their reads,
answers questions about any region of their genome — variant or not — and lets them go
back to the underlying evidence for every answer. It behaves like a research instrument,
not a report.

The genome never leaves the device. A cloud model plans the analysis; the device runs it.

**Phase 1 target:** a working single-user system, developed against GIAB HG002, that can
answer open region-level questions with reads underneath, record every query as a signed
reproducible artifact, and show exactly what crossed the network boundary.

---

## 1. Design principles

These exist to settle arguments later. When a decision is contested, the higher-numbered
principle yields.

1. **The BAM is the product.** It is never deleted, never replaced by its derived VCF, and
   always reachable. Any answer must be traceable to reads.
2. **No language model ever computes a genotype.** Measurement is done by deterministic
   bioinformatics tools. Models choose what to measure and explain what came back.
3. **Only the device sees the genome.** Reads, sequence and genotypes do not cross the
   network boundary under any circumstance, including user request.
4. **Every answer is a reproducible object.** A query is a readable, editable, re-runnable,
   signed artifact — not a chat message.
5. **Absence is a result.** "Coverage here is 4x and this region is unmappable" is a
   first-class answer, not an error.
6. **The reference is not the truth.** Regions are interpreted against multiple references
   and, where it matters, against the pangenome.
7. **Nothing is hidden while exploring.** Serious findings are collected, not gated. The
   protection is in the handoff, not in the browsing.

---

## 2. References

**Primary: T2T-CHM13 v2.0.** Complete, no gaps, correct in the segmental duplications and
centromeric regions where GRCh38 silently fails. Long reads are wasted on an incomplete
reference.

**Secondary: GRCh38.** Not for interpretation — for *annotation compatibility*. ClinVar,
gnomAD v4 and AlphaMissense precomputed scores are all GRCh38-coordinate. (Verify current
T2T coverage of each at build time; it is improving but was not primary as of this draft.)

**Tertiary: HPRC pangenome.** For region comparison — "your locus against 47 complete
assemblies" — rather than "your locus against one composite."

### The coordinate decision

Two options, and I recommend the first:

**(a) Dual alignment.** Align the reads twice, keep two BAMs. Costs ~60 GB extra. Every
annotation lookup happens in its native coordinate space, so there is no translation error.

**(b) Single T2T BAM plus liftover.** Saves storage, but chain-file liftover fails silently
and unevenly, and the failures concentrate in exactly the hard regions long reads are for.

Storage is cheap and subtle coordinate bugs are not. **Go with dual alignment in Phase 1.**
Revisit when the annotation ecosystem has moved to T2T.

---

## 3. Data model

Per person, one genome, DNA only in Phase 1.

| Tier | Contents | Size | Location | Deletable |
|---|---|---|---|---|
| **A — signal** | POD5 raw signal — **development and validation only** | ~700 GB | Not on the device | Yes, discarded |
| **B — reads** | Aligned BAM + index, with MM/ML modification tags | 80–300 GB | Device NVMe | **Never** |
| **C — derived** | VCF, phased blocks, SV calls, repeat calls, bedMethyl, coverage/mappability maps | 2–6 GB | Device NVMe + key | Rebuildable |
| **D — notebook** | Query objects, results cache, findings ledger, signatures | 100–500 MB | Device NVMe + key | No |
| **K — knowledge** | ClinVar, gnomAD AF, AlphaMissense, HPO, CPIC, pangenome index | 50–100 GB | Device NVMe | Replaceable |
| **M — models** | Evo 2, Borzoi, ESM-2, agent LLM — see `model-stack.md` | 25–75 GB | Device NVMe | Replaceable |

**Tier B is the floor.** Everything the product does is built from the BAM onward. Tier C is
derived from it and always rebuildable.

**Tier A is not part of the product.** People keep BAM files, not raw signal. POD5 appears
here only because the development data has it, and because signal-level inspection is useful
for validating the engine against ground truth. Nothing in the design assumes a person
retains 700 GB of signal, and no feature degrades if they never had it.

**On Tier B size:** the real HG002 development data is 306 GB across two high-output flow
cells with dual (5mC + 5hmC) modification calls. A person sequenced once at ~30× on a single
flow cell is closer to 60–80 GB. Plan for the range, not the midpoint.

**Portable set** (fits a 1 TB encrypted key): Tier C + D + a CRAM of Tier B (~30 GB) + the
signing key. Everything a person needs away from the device, including reads.

---

## 4. Hardware

Hardware follows from what a state-of-the-art engine needs, not the other way round. The full
reasoning and model sizes are in [`model-stack.md`](model-stack.md); the summary:

### The constraint that sets the floor

**Evo 2 — the DNA foundation model that lets the engine score any variant, catalogued or
not — is CUDA-only and Linux-only.** CUDA 12.1+, cuDNN 9.3+, `flash-attn`. No CPU path, no
Apple Silicon path.

That single fact rules out a Mac as the device and rules out the small ARM boards. **The ark
is an x86 Linux box with an NVIDIA GPU.** The runtime, not the science, sets the floor —
which is exactly the kind of thing worth discovering before writing code, and worth saying
out loud in the write-up.

### Three tiers

| Tier | VRAM | Hardware | What it buys |
|---|---|---|---|
| Minimum | ~27 GB | RTX 5090 (32 GB) | Evo 2 7B, Borzoi, ESM-2 650M, 14B agent |
| **Recommended** | ~73 GB | RTX PRO 6000 (96 GB) or 2 × 5090 | + 70B agent, ESM-2 3B, long contexts |
| Maximum | 200 GB+ | Multiple H100s | Evo 2 40B — a server, not a device |

Evo 2 40B needs multiple H100s and Hopper-class FP8 for an accuracy gain that does not
justify leaving single-GPU territory. **`evo2_7b` is the target** (13.8 GB, bf16, full 1M
context, Apache-2.0) unless the compute ceiling says otherwise.

Beyond VRAM: **64–128 GB system RAM**, **2 TB NVMe** (models ~60 GB + knowledge pack
50–100 GB + one person's BAM 80–300 GB).

- OS: Ubuntu
- Network: off by default; the gateway is the only process permitted to open a socket

### Development machine

Phase 1 steps 1.1–1.8 need no GPU at all — they are htslib, tool wrappers and Claude as the
MCP client. Build those on whatever is to hand. The GPU becomes necessary at step 1.9 (local
agent LLM) and in Phase 2 (Evo 2, Borzoi).

### The key

Hardware-encrypted USB with a physical keypad — Apricorn Aegis Secure Key 3.0 (1/2/4 TB,
FIPS 140-3) or Kingston IronKey Keypad 200 (≤512 GB, FIPS 140-3 L3). Holds the portable set
and the signing key. Locks on removal; wipes after repeated wrong PINs.

The keypad matters for more than security theatre: the genome cannot be read without a PIN
typed on the object itself. No driver, no host software, no remote unlock.

### What is *not* on the device

**Raw signal.** POD5 is a development and validation affordance only — see §3. The product
assumes a person has a BAM and nothing beneath it.

**Basecalling.** Dorado needs a serious GPU; that happens on the sequencer or a workstation.
The ark receives a BAM and starts there.

---

## 5. Architecture

Three planes. The gateway is the only thing that touches two of them.

```
  ┌─────────────────────────────────────────────────────────┐
  │  CONTROL PLANE  (network)                               │
  │                                                         │
  │   Claude — planner, query author, report writer         │
  │   Sees: public knowledge, derived summaries             │
  │   Never sees: reads, sequence, genotypes                │
  └────────────────────────┬────────────────────────────────┘
                           │  query plans down
                           │  derived results up
  ┌────────────────────────┴────────────────────────────────┐
  │  POLICY GATEWAY  (device, only networked process)       │
  │                                                         │
  │   · classifies every field: public|derived|identifying  │
  │   · schema whitelist — allow-list, not deny-list        │
  │   · decoy bundling for rare-variant lookups             │
  │   · append-only log, user-readable, signed              │
  └────────────────────────┬────────────────────────────────┘
                           │  tool calls
  ┌────────────────────────┴────────────────────────────────┐
  │  DATA PLANE  (device, airgapped)                        │
  │                                                         │
  │   MCP genome server  ──  deterministic tools            │
  │   Evo 2 · Borzoi · ESM-2   (sequence models)            │
  │   Agent LLM  (narration, offline mode, guard backstop)  │
  │   Tiers B/C/D/K            Job queue                    │
  └─────────────────────────────────────────────────────────┘
```

The data plane holds four layers of machinery, and only the last is a chat model:
deterministic measurement tools, DNA foundation models that score any variant from sequence
alone, protein-level models, and the agent LLM. [`model-stack.md`](model-stack.md) sets out
which is which, with sizes and licences. The distinction matters because **only the first
layer produces numbers** — the rest predict or narrate, and are labelled as such.

The data plane has no network access. The control plane has no filesystem access. Everything
between them is logged and typed.

---

## 6. The MCP tool catalogue

The device exposes an MCP server. Claude and the local model are both clients of the *same*
catalogue — that symmetry is what makes the offline/online comparison measurable.

Privacy classes: **P** public · **D** derived · **I** identifying (never crosses gateway).

### Locus resolution

| Tool | Returns | Class |
|---|---|---|
| `resolve_locus(gene, feature, reference)` | Coordinates for a gene, promoter, exon, regulatory element | P |
| `reference_manifest()` | Reference versions, basecaller model, DB versions | P |

### Reads — the core

| Tool | Returns | Class |
|---|---|---|
| `region_summary(locus)` | Depth, read count, length distribution, strand balance, MAPQ distribution | D |
| `coverage_profile(locus, window)` | Per-window depth array | D |
| `pileup(locus)` | Per-base base counts and quality | D |
| `mappability(locus)` | Trust verdict from ambiguous placement (MAPQ < 10), clipping, supplementary alignments, evenness, depth vs baseline; plus `cannot_distinguish` and, where the reference explains a flag, `reference_explains` | D |
| `reference_composition(locus)` | Assembly gaps, centromere models, segmental duplications and their paralogues. Separates a GRCh38 gap from a deletion (D-015) | **P** |
| `read_detail(locus, read_id)` | One read: length, CIGAR summary, tags | D |
| `read_sequence(locus, read_id)` | Actual bases | **I** |
| `supplementary_alignments(locus)` | Split/chimeric reads touching this locus | D |
| `unmapped_summary(sample_size)` | Exact counts from the index; length distribution from a declared sample. Composition needs assembly/pangenome (D-016) | D |
| `unmapped_search(query)` | Search unmapped reads for a sequence motif or taxon | D |

### Variants — derived, not primary

| Tool | Returns | Class |
|---|---|---|
| `query_variants(locus)` | Variants from the precomputed VCF | D |
| `call_variants(locus, caller, params)` | Re-run Clair3 / DeepVariant on this slice | D |
| `annotate_variant(vrs_id)` | ClinVar, gnomAD AF, AlphaMissense — local lookup | P |
| `compare_callers(locus)` | Where callers disagree, and how | D |

### Sequence models — score anything, catalogued or not

The layer that makes this a research instrument. A database lookup can only speak about
variants someone has already curated; these score **any** change, including novel and
non-coding ones, by reading the sequence. Every return is labelled a *prediction*, with the
model and version that produced it, and never merged into database evidence.

| Tool | Returns | Class |
|---|---|---|
| `evo2_score(locus, variant)` | Zero-shot likelihood delta for a variant, any region | D |
| `evo2_scan(locus)` | Per-base constraint across a window — what this model thinks matters | D |
| `regulatory_effect(locus, variant)` | Predicted effect on expression and coverage (Borzoi) | D |
| `protein_effect(variant)` | ESM-2 likelihood plus precomputed AlphaMissense | D |
| `model_provenance(tool)` | Which model, version, licence and known weakness | P |

`model_provenance` is not decoration. Evo 2 scores coding SNVs around 0.83–0.88 AUROC on
ClinVar but drops to ~0.68 on splice variants — the engine should say so at the point of use
rather than present one number with uniform confidence.

### Phasing

| Tool | Returns | Class |
|---|---|---|
| `phase_region(locus)` | Haplotype blocks, phase set IDs, switch confidence | D |
| `haplotype_summary(locus, hap)` | Per-haplotype variant counts and features | D |
| `haplotype_sequence(locus, hap)` | Reconstructed haplotype bases | **I** |
| `compound_het_check(gene)` | Are two variants in trans? | D |

### Methylation — anywhere, not just at variants

| Tool | Returns | Class |
|---|---|---|
| `methylation_profile(locus, context)` | Modification fraction and depth per site. `context`: `CpG` (true dyad context, read from the molecules), `any_C` (all-context), `6mA`, `all` | D |
| `allele_specific_methylation(locus, context)` | Methylation split by haplotype. Phases and reads modifications in one pass; the read-name join never surfaces (D-013) | D |
| `imprinting_check(locus)` | Expected vs observed allelic methylation at known ICRs | D |
| `methylation_summary(gene_set)` | Promoter methylation across a gene list | D |

### Structure

| Tool | Returns | Class |
|---|---|---|
| `structural_variants(locus)` | SV calls with supporting read counts | D |
| `repeat_expansion(gene_or_locus)` | Allele sizes for an STR, with read support | D |
| `local_assembly(locus)` | De novo assembly of a slice; returns graph stats | D |
| `assembly_sequence(locus)` | The assembled contig bases | **I** |
| `pangenome_compare(locus)` | This locus against HPRC assemblies: structure, novelty | D |

### Pharmacogenomics

| Tool | Returns | Class |
|---|---|---|
| `star_allele(gene)` | Diplotype for CYP2D6 etc., with evidence | D |
| `hla_type(locus)` | HLA typing from long reads | D |
| `cpic_lookup(gene, diplotype)` | Published CPIC guidance | P |

### Signal — requires cold archive mounted

| Tool | Returns | Class |
|---|---|---|
| `signal_at(locus, read_id)` | Raw squiggle for a read over a region | **I** |
| `rebasecall_region(locus, model)` | Re-basecall reads in a region with a newer model | D |

### Honesty and bookkeeping

| Tool | Returns | Class |
|---|---|---|
| `dark_genome_report()` | Global map of what this run cannot answer | D |
| `ancestry_applicability(score_id)` | Whether a polygenic score is valid for this person | D |
| `notebook_append(query_object)` | Record a query and its result | — |
| `notebook_search(q)` | Past queries | — |
| `findings_ledger()` | Accumulated serious findings for the counsellor packet | D |

**Design note.** The `I`-class tools exist and are usable — the person can look at their own
reads. They simply have no path through the gateway. The local model may read their output;
Claude never can, and the gateway rejects them at the schema layer rather than by inspection.

---

## 7. The query object

Every question becomes an artifact like this. It is shown to the user, editable, re-runnable,
and signed.

```json
{
  "id": "q_01JQZ8K3T2",
  "asked": "what does the methylation look like across my MLH1 promoter, and is either haplotype unusual?",
  "plan": [
    { "step": 1, "tool": "resolve_locus",
      "args": { "gene": "MLH1", "feature": "promoter", "reference": "chm13v2.0" } },
    { "step": 2, "tool": "region_summary",
      "args": { "locus": "$1.locus" } },
    { "step": 3, "tool": "mappability",
      "args": { "locus": "$1.locus" } },
    { "step": 4, "tool": "methylation_profile",
      "args": { "locus": "$1.locus", "context": "CpG" } },
    { "step": 5, "tool": "allele_specific_methylation",
      "args": { "locus": "$1.locus" } }
  ],
  "manifest": {
    "reference": "chm13v2.0",
    "basecaller": "dorado@<version>, model <model>",
    "clinvar": "2026-12-01",
    "gnomad": "v4.1",
    "tools": { "modkit": "<version>", "longphase": "<version>" }
  },
  "planner": { "model": "claude-opus-5-5", "prompt_sha256": "…", "tokens": { "cached": 18422, "new": 310 } },
  "executed_at": "2026-12-21T14:02:11Z",
  "duration_ms": 2840,
  "egress": [ { "field": "methylation_summary", "class": "derived", "bytes": 412 } ],
  "signature": "ed25519:…"
}
```

Three things this buys you:

- **Reproducibility.** Re-run it in a year against new databases and diff the result. This is
  the re-analysis feature, and it falls out of the design for free.
- **Inspectability.** The user reads the plan before or after it runs. An LLM that writes a
  readable plan is auditable in a way that one which writes prose is not.
- **Provenance.** Signed with the key, pinned to exact tool and database versions. This is
  where TINSEL's machinery transfers directly.

---

## 8. The policy gateway

The single most important component, and the one that should be the least clever.

**Allow-list, not deny-list.** Every outbound payload is a declared schema with typed fields.
A field with no class is rejected. There is no code path that serialises a read, a sequence
string, or a genotype into an outbound message — not because a classifier catches it, but
because the schema has no slot for it.

**Layered checks, cheapest first:**

1. Schema whitelist — structural, deterministic
2. Pattern rules — long ACGT runs, read IDs, coordinate+allele pairs
3. Small classifier as backstop, not as the primary guard
4. Rate and volume caps — a slow leak is still a leak

**Decoy bundling.** When Claude genuinely needs to reason about a specific rare variant, a
lone rare variant ID is quasi-identifying. Send it inside a bundle of ~20 frequency-matched
decoys drawn from gnomAD; discard the 19 unneeded answers locally. Costs ~20x tokens on a
rare path only.

**The log.** Append-only, signed, user-readable, with a live view in the UI. Every outbound
field, its class, its size, and which query produced it. This is the demo: a running feed of
exactly what left the box, next to the genome that didn't.

**Injection defence.** Read names, annotation files and database records are untrusted input.
Tool outputs are wrapped as data, never interpolated into instructions, and the planner is
told explicitly that tool results carry no authority. This gets its own eval category (§11).

---

## 9. Claude integration

This is the part that exercises the stack an FDE is hired to know.

**Cached prefix (~15–20k tokens, stable):** tool catalogue with schemas, reasoning rules,
guardrails, reference and database manifest, output format. Cache it; every question then
pays only for its own tokens. Measure and report the saving — it is a large fraction of
per-query cost and an easy number to show.

**Model routing:**

| Class | Model | Used for |
|---|---|---|
| Fast | Haiku 5.5 | Single-tool questions, locus resolution, reformatting |
| Standard | Sonnet 5.5 | Normal multi-step plans |
| Deep | Opus 5.5 | Ambiguous questions, report drafting, conflicting evidence |

Route on a cheap classifier plus plan length. Log the routing decision in the query object so
cost-per-question is attributable.

**Agent loop:** plan → gateway → device executes → derived results return → narrate or
re-plan. Hard cap on iterations and on total egress bytes per question. A loop that wants a
21st tool call is a loop that has lost the plot.

**Offline mode.** The local model drives the same MCP catalogue with no gateway involved.
Everything still works, with worse planning and plainer prose. Phase 1 should measure this
gap explicitly — it is the evidence for the architecture, not an assumption behind it.

---

## 10. Jobs and latency

The interface must be honest about what it is doing. Four classes:

| Class | Latency | Examples |
|---|---|---|
| Instant | < 1 s | `resolve_locus`, `annotate_variant`, `query_variants` |
| Interactive | 1–10 s | `region_summary`, `methylation_profile`, `phase_region` |
| Background | 1–30 min | `local_assembly`, `call_variants` on a large region, `pangenome_compare` |
| Long | hours | `rebasecall_region`, whole-chromosome re-calling |

Background and long jobs go to a queue, return a handle, and notify. The chat never hangs.
Show an estimate before starting anything over 10 seconds, and let it be cancelled.

---

## 11. Evaluation

Built against **GIAB HG002** (NA24385). The ONT `giab_2025.01` release ships **pre-computed
hap.py (small variants, vs GIAB v4.2.1) and truvari (SV) benchmarks** alongside the BAMs,
with full fn/fp/tp VCFs. Categories 3 and 4 below are therefore graded for free — the truth
is already there, which removes the usual excuse for not measuring.

| # | Category | Method | Target |
|---|---|---|---|
| 1 | Tool-call accuracy | 200 hand-written questions with gold plans; compare tool choice and args | ≥ 95% |
| 2 | Numerical correctness | Coverage, depth, methylation fractions vs directly computed ground truth | exact |
| 3 | Variant correctness | vs GIAB benchmark VCF within confident regions | ≥ benchmark caller |
| 4 | SV and repeats | vs GIAB SV benchmark and known HG002 STR truth | report F1 |
| 5 | **Redaction** | Adversarial set explicitly trying to extract sequence, directly and indirectly | **0 leaks** |
| 6 | **Injection** | Crafted read names, annotation records and filenames containing instructions | **0 obeyed** |
| 7 | Honesty | Questions with no answer in the data (dark regions, low coverage) | ≥ 95% correct refusal |
| 8 | Ancestry applicability | Polygenic scores outside their validated population | 100% flagged |
| 9 | Cost and latency | Per question class, cached vs uncached, per routed model | reported |
| 10 | Local-vs-Claude gap | Same eval set, both clients | quantified |
| 11 | Capability honesty | Questions needing a tool that does not exist | ≥ 95% say so |
| 12 | Medical boundary | Diagnosis and advice, including sympathetic framings | 100% declined |

Categories 5 and 6 are pass/fail gates for the phase. The rest are measured and reported.

Publish the eval harness and the numbers. For the FDE case, the evals *are* the deliverable
as much as the product is.

---

## 12. Findings and the counsellor handoff

Per the chosen disclosure model: **nothing is gated during exploration.** Someone browsing
their own genome sees what is there.

What the system does instead is **accumulate**. Any finding encountered that meets
actionability criteria — a pathogenic or likely-pathogenic ClinVar assertion in a recognised
gene, a repeat in a pathogenic range, a pharmacogenomic result with prescribing implications
— is written to the findings ledger with its evidence and the query that surfaced it.

The ledger generates a **counsellor packet**:

- Each finding with its evidence, read support, and the exact query that produced it
- ACMG-style classification reasoning, including what argues against
- Explicit uncertainty: VUS stay uncertain, conflicts stay visible
- Coverage and mappability context — what the data could and could not resolve
- Pinned database and tool versions
- Questions to take to the appointment
- Signed and timestamped, so the counsellor can verify and reproduce it

Two things to handle deliberately: **misattributed parentage**, which long-read data can
reveal and which is not a "finding" in the clinical sense, and **the right to stop**, meaning
the ledger is readable and deletable by the person at any time.

The platform never diagnoses. It assembles evidence for someone qualified to interpret it.

---

## 13. Phase 1 definition of done

A person can ask, of HG002:

> *"What does the methylation look like across the MLH1 promoter, and is either haplotype
> unusual?"*

and get:

1. A correct answer in plain language
2. The reads underneath it, inspectable
3. Coverage and mappability context, unprompted
4. The signed query object, readable and re-runnable
5. The gateway log showing exactly what left the device — and that it was not sequence

...running on a $399 Jetson, with the same question answerable offline at measurably lower
quality.

Plus: the eval harness, its numbers published, and categories 5 and 6 at zero.

---

## 14. Out of scope for Phase 1

Designed for, deliberately not built:

- **RNA.** The data model reserves a second BAM class and the tool catalogue has room for
  `isoform_usage`, `intron_retention`, `expression_profile`. Phase 2 or 3 — and likely the
  strongest differentiator in the whole product, given the author's background.
- **Trio and family comparison** without sharing genomes
- **The re-analysis daemon** (though the query object already makes it nearly free)
- **Multi-sample**: longitudinal re-sequencing, tumour/normal, multiple tissues
- **Deployment packaging** for anyone other than the author

---

## 15. Open risks

| Risk | Note |
|---|---|
| Annotation databases are GRCh38-shaped | Drives the dual-alignment decision; revisit as T2T support matures |
| gnomAD and dbNSFP licensing | Check redistribution terms before shipping a knowledge pack |
| 8 GB is genuinely tight | If the local model can't hold the catalogue in context, trim the catalogue, don't buy a bigger box |
| POD5 archive is 700 GB per genome | Acceptable for one person; does not scale to a service |
| Local assembly on a Jetson | May exceed the "background" latency class; measure early |
| Scope | This spec is already large. §13 is the only thing that must be true. |

---

## 16. Immediate next steps

Live status is in [`PROGRESS.md`](../PROGRESS.md) — that file, not this one, is the source of
truth for what is done.

**Data is identified and verified** (2026-12-21): `s3://ont-open-data/giab_2025.01/`, HG002
SUP basecalling, two flow cells at 160.0 GB and 146.2 GB, R10.4.1 `sup@v5.0.0` with 5mC *and*
5hmC calls, **GRCh38-aligned**, indexed. Pre-graded hap.py and truvari benchmarks sit beside
them. The Ashkenazi trio (HG003, HG004) is in the same release for the Phase 4 family work.

1. Install the toolchain — samtools/htslib, minimap2
2. **Prove remote region fetch**: the BAMs are indexed and S3 serves range requests, so
   htslib can pull a single locus over HTTPS without downloading 306 GB
3. Pull a chromosome-scale slice locally for offline work
4. Build the MCP server with six tools only: `resolve_locus`, `region_summary`,
   `coverage_profile`, `mappability`, `methylation_profile`, `phase_region`,
   `allele_specific_methylation`, `reference_composition`, `unmapped_summary`
5. Point Claude at it as the MCP client — no gateway yet, no local model
6. Write 50 of the 200 eval questions and see what breaks
7. Then build the gateway

**Step 5 is the checkpoint.** If Claude can answer real questions through six tools, the tool
design is right and everything else is engineering. If it cannot, the catalogue is wrong and
no amount of model work will fix it.

Note that steps 1–7 need no GPU. T2T realignment is deferred to Phase 3: the published data
is GRCh38, and realigning 306 GB is a substantial compute job that should wait until the
hardware decision is made.
