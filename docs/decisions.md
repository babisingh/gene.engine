# Decisions

Settled questions and why. Do not reopen without a reason recorded here.

---

### D-001 · BAM-first, not variant-first
**2026-12-21 · settled by B.**

The aligned reads are the product. A person can fetch any region and inspect the reads,
whether or not a variant was called there. The VCF is one derived view among many.

*Why:* every consumer platform collapses a genome to a difference list, which discards the
reads, the 99% with no variants, methylation away from variant sites, coverage structure and
the evidence of absence. B. wants a research instrument, not a report.

*Consequence:* the BAM is never deleted or substituted. Every tool can reach back to reads.
No feature may depend on a VCF alone.

---

### D-002 · T2T-CHM13 primary, GRCh38 for annotation, dual alignment not liftover
**2026-12-21**

*Why:* GRCh38 is incomplete and wrong in exactly the segmental-duplication and centromeric
regions long reads exist to resolve. But ClinVar, gnomAD v4 and AlphaMissense are all
GRCh38-coordinate. Chain-file liftover fails silently and its failures concentrate in the
hard regions, so keeping two alignments (~+60 GB) is cheaper than a class of invisible bug.

*Revisit when:* the annotation ecosystem moves to T2T natively.

*Status note:* the HG002 development data is GRCh38-aligned as published. Realignment to T2T
is deferred to Phase 3 — it needs the full 306 GB and substantial compute.

---

### D-003 · Nothing gated while exploring; findings accumulate
**2026-12-21 · settled by B.**

No interstitials or category gating during free browsing. Serious findings are written to a
ledger and collected into a signed counsellor packet afterwards.

*Why:* gating contradicts the research-instrument premise. The protection belongs in the
handoff to a qualified person, not in blocking someone from their own data.

*Consequence:* misattributed parentage and incidental findings need deliberate handling in
the packet, not in the browser. The ledger is readable and deletable by the person.

---

### D-004 · POD5 is a testing affordance, not a product pillar
**2026-12-21 · settled by B.**

In the product, people keep BAM files, not raw signal. Development uses both because the test
data has both.

*Consequence:* the data model is built from the BAM onward. Signal-level tools (`signal_at`,
`rebasecall_region`) stay in the catalogue as validation affordances but nothing depends on
them, and storage planning does not assume 700 GB of POD5 per person.

---

### D-005 · Evo 2 7B, not 40B
**2026-12-21 · provisional, pending D2**

*Why:* `evo2_7b` is 13.8 GB, runs bf16 on a single ordinary CUDA GPU with no Transformer
Engine, and keeps the full 1M context. `evo2_40b` is 82.3 GB, needs multiple H100s and
Hopper-class FP8. The 20B also requires Hopper. The marginal accuracy does not justify
leaving single-GPU territory for a personal device.

*Revisit when:* B. answers D2 (compute ceiling).

---

### D-006 · Develop against the remote BAM over range requests
**2026-12-21**

The published BAMs are indexed and S3 serves HTTP range requests, so htslib can fetch single
regions over HTTPS without downloading 306 GB.

*Why:* it is the fastest route to a working region-fetch layer, it costs almost no disk, and
it exercises exactly the access pattern the product needs (and that GA4GH htsget standardises).

*Consequence:* step 1.3 proves remote fetch before any bulk download. A chromosome-scale local
slice follows for offline work.

---

### D-010 · GPU decision deferred to Phase 2; start with precomputed constraint scores
**2026-12-21 · settled by B.**

Phase 1 uses precomputed per-base constraint — CADD (all ~9 billion possible SNVs), phyloP,
GERP — plus AlphaMissense for missense. No GPU, no Evo 2, runs on a laptop.

*Why:* lookup tables cover a large fraction of what Evo 2 offers for single nucleotide
changes, at zero compute cost. Evo 2 is the sole reason the device would need CUDA, Linux
and an NVIDIA GPU; making the whole architecture depend on it before measuring its marginal
value would be backwards.

*What Evo 2 still earns its place for, in Phase 2:* precomputed tables score a position in
**reference context**. Evo 2 reads up to 1M bases of the person's **actual phased haplotype**
around the variant. That capability exists only where long reads, BAM-first access and a
sequence model meet, and no lookup table can imitate it. It also handles indels and arbitrary
sequence changes that tables cannot enumerate.

*Consequence:* Phase 2 opens with a measured comparison — Evo 2 7B against CADD/phyloP on the
project's own eval set — and the GPU is bought only if it wins. That measurement is itself a
deliverable.

---

### D-008 · Regulatory model is a switchable backend
**2026-12-21 · settled by B.**

The `regulatory_effect` tool defines an interface; Borzoi (Apache-2.0) is the default
backend, AlphaGenome (non-commercial) is enabled by flag.

*Why:* AlphaGenome recovers roughly twice as many real regulatory effects, but its weights
are non-commercial and the restriction is inherited by fine-tunes and distilled models.
Keeping it behind an interface means the licence decision never has to be made in code, and
g.engine itself stays unencumbered.

*Consequence:* no AlphaGenome output may be baked into a shipped artifact or training set.
`model_provenance` must report which backend produced a given score, and its licence.

---

### D-009 · Toolchain is a project-local conda environment
**2026-12-21 · settled by B.**

Micromamba/conda env inside the project rather than Homebrew. Reproducible, pinned, and does
not touch the rest of the machine.

---

### D-007 · Project layout
**2026-12-21**

```
g.engine/
  PROGRESS.md        durable status — read first
  docs/
    spec-phase1.md   the build spec
    model-stack.md   what "the local model" is, with sizes and licences
    decisions.md     this file
  data/hg002/        development data (gitignored)
  src/mcp_server/    the MCP genome server
  src/tools/         wrappers over the measurement layer
  evals/questions/   eval set
  scripts/           setup and data acquisition
```
