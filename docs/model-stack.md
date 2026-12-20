# The model stack

*What "the local model" actually is. Draft 1 — 21 December 2026.*

---

## The confusion, resolved

"The local model" is not one thing. Four distinct layers run on the device, and only the last
one is a chat model. Conflating them is why this felt unclear.

| Layer | What it is | Does it hallucinate? |
|---|---|---|
| 1. **Measurement** | Deterministic bioinformatics programs | No — arithmetic over reads |
| 2. **DNA foundation models** | Neural nets that read raw sequence | They predict; they don't invent facts about *your* reads |
| 3. **Protein / structure models** | Neural nets over amino acid sequence | Same |
| 4. **Agent LLM** | A chat model that chooses tools and writes prose | Yes — which is why it never touches measurement |

Layer 1 produces every number. Layers 2–3 produce *predictions* about sequence, clearly
labelled as predictions. Layer 4 decides what to run and explains the result.

---

## Layer 1 — measurement (no models)

Variant calling (Clair3, DeepVariant), phasing (longphase, WhatsHap), structural variants
(Sniffles2), repeats (Straglr, vamos), methylation (modkit), star alleles (PharmCAT, Cyrius),
HLA typing. Ordinary programs, a few GB of binaries and indexes.

**Rule: no language model ever computes a genotype.** These tools do.

---

## Layer 2 — DNA foundation models

This is what makes the engine research-grade rather than a database lookup. A conventional
platform can only tell you about variants *someone has already catalogued*. These models score
**any** variant, including one that has never been seen before, including non-coding, by
reading the sequence itself.

### Evo 2 — the core model

Trained on 9.3 trillion nucleotides across all domains of life. Zero-shot variant effect
prediction from likelihood scoring. **Apache-2.0 — fully open, commercial use permitted.**

| Checkpoint | Params | Context | Weights on disk | Hardware |
|---|---|---|---|---|
| `evo2_1b_base` | 1B | 8K | ~2 GB | FP8 required (Hopper) |
| `evo2_7b` | 7B | **1M** | **13.8 GB** (single `.pt`) | bf16, **any supported CUDA GPU**, no Transformer Engine |
| `evo2_20b` | 20B | 1M | ~40 GB | FP8 required (Hopper) |
| `evo2_40b` | 40B | 1M | **82.3 GB** (2 × 41.1 GB) | **multiple H100s**, FP8 required |

**Recommendation: `evo2_7b`.** It is the only checkpoint that runs on a single ordinary GPU
without Hopper-class FP8, and it carries the full 1M-token context. The 40B needs multiple
H100s, which takes it out of "device" territory entirely. The 20B claims 40B-level performance
at double the speed but still requires Hopper.

Reported ClinVar coding-SNV AUROC for 7B: ~0.83–0.88. Weaker on splice variants (~0.68) —
worth knowing, and worth saying out loud in the product.

### Regulatory effect — Borzoi or AlphaGenome

For "what does this non-coding region actually do," two options with very different licences:

| | **Borzoi** | **AlphaGenome** |
|---|---|---|
| Licence | **Apache-2.0** | custom `alphagenome` — **non-commercial only** |
| Commercial use | Yes | **No**, including fine-tunes and distilled models |
| Context | 524 kb, 32 bp resolution | 1 Mb |
| Stack | TensorFlow 2.15, Python 3.10 | JAX |
| Weights | Public `.h5` on GCS, 4 replicates | Gated on Hugging Face |
| Performance | Recovered ~19% of GTEx eQTLs at 90% sign accuracy | ~41% — roughly double |

AlphaGenome is clearly the better model and matched or beat external models on 25 of 26
variant-effect evaluations. But its parameters are non-commercial, the restriction is
inherited by derivatives, and the terms pages could not be resolved automatically — there is
an unresolved conflict between the Hugging Face card's blanket non-commercial restriction and
language in the API terms about "Permissive Use Downloadable Artifacts."

**This is a decision for B., not a technical one.** See open questions below.

### Protein-level — ESM-2

For coding variants. MIT licensed, 650M (~1.3 GB) or 3B (~6 GB). Pair with precomputed
AlphaMissense scores for all ~71M human missense variants — a lookup table, not inference.

---

## Layer 4 — the agent LLM

Open weights, 4-bit quantized, served by llama.cpp or vLLM. Its jobs: turn a question into
tool calls, narrate results, and act as the redaction backstop. **It does not need genomics
knowledge in its weights** — that lives in Layers 1–3 and in the databases.

| Tier | Model | Size @ 4-bit |
|---|---|---|
| Small | Qwen3 14B | ~9 GB |
| Mid | Qwen3 32B / Gemma 3 27B | ~20 GB |
| Large | Llama 3.3 70B | ~40 GB |

---

## The constraint that decides the hardware

**Evo 2 is CUDA-only and Linux-only.** The README specifies CUDA 12.1+, cuDNN 9.3+, Python
3.11/3.12, and `flash-attn`. There is no CPU path and no Apple Silicon path.

Consequences:

- **A Mac cannot be the device.** Excellent for the agent LLM via MLX, useless for Evo 2.
- **A Jetson Orin Nano is out.** 8 GB cannot hold a 13.8 GB checkpoint, and `flash-attn` on
  ARM is a fight.
- **The device is an x86 Linux box with an NVIDIA GPU.** That is simply what this stack needs.

This is worth stating plainly in the write-up: the licence and the runtime, not the science,
are what set the hardware floor. Discovering that early is the job.

---

## Budget scenarios

Assuming models resident simultaneously. Swapping in and out trades latency for VRAM.

### Minimum — research-grade, single consumer GPU

| Component | VRAM |
|---|---|
| Evo 2 7B (bf16) | 14 GB |
| Borzoi | ~2 GB |
| ESM-2 650M | 1.3 GB |
| Agent LLM 14B @ 4-bit | 9 GB |
| **Total** | **~27 GB** |

→ RTX 5090 (32 GB). Workable with headroom for short Evo 2 contexts.

### Recommended — state of the art without a server

| Component | VRAM |
|---|---|
| Evo 2 7B (bf16) + long-context activations | ~25 GB |
| Borzoi | 2 GB |
| ESM-2 3B | 6 GB |
| Agent LLM 70B @ 4-bit | 40 GB |
| **Total** | **~73 GB** |

→ RTX PRO 6000 Blackwell (96 GB), or 2 × RTX 5090 (64 GB) with model swapping.

### Maximum — no compromise

Evo 2 40B FP8 (82 GB, multi-H100) + AlphaGenome + Borzoi + ESM-2 15B + agent 70B @ 8-bit.
**200 GB+ across multiple Hopper GPUs.** This is a server. It is not a thing anyone puts in
their home, and the 40B's marginal gain over the 7B does not justify it for personal use.

### Beyond VRAM

- **System RAM:** 64–128 GB (knowledge pack, BAM indexes, tool working sets)
- **Disk:** models ~60 GB + knowledge pack 50–100 GB + one person's BAM 80–300 GB → **2 TB**

---

## Open questions for B.

1. **AlphaGenome licensing.** Its weights are non-commercial, inherited by derivatives. Fine
   for a research instrument and an FDE portfolio piece; fatal if g.engine ever ships
   commercially. Build Apache-only (Evo 2 + Borzoi), or accept the restriction for roughly
   double the regulatory-variant performance?
2. **Compute ceiling.** Owned hardware, or rented GPU for development with a smaller target
   device later? This decides whether the 7B is the ceiling or just the starting point.
