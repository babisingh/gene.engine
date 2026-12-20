# g.engine

A private, BAM-first interpretation engine for your own nanopore genome.

Every consumer genomics product collapses a genome into a list of differences from a
reference and shows you the list. g.engine does the opposite: **the aligned reads are the
product, and the variant list is one derived view among many.** You can ask about any region
— variant or not — and reach the reads behind every answer.

The genome never leaves the device. A cloud model plans the analysis; the device runs it.

---

## Start here

| File | What it is |
|---|---|
| [`PROGRESS.md`](PROGRESS.md) | **Read first.** What is done, what is next, what is blocked |
| [`docs/spec-phase1.md`](docs/spec-phase1.md) | The build spec: architecture, tool catalogue, evals |
| [`docs/model-stack.md`](docs/model-stack.md) | What "the local model" is — four layers, with sizes and licences |
| [`docs/decisions.md`](docs/decisions.md) | Settled questions and why. Do not reopen without a reason |

## Principles

1. The BAM is the product — never deleted, never replaced by its derived VCF
2. No language model ever computes a genotype
3. Only the device sees the genome
4. Every answer is a reproducible, signed object
5. Absence is a result
6. The reference is not the truth
7. Nothing is hidden while exploring

## Status

Pre-build. Spec and model stack done; data source verified; nothing implemented yet.

Development data: GIAB HG002 from `s3://ont-open-data/giab_2025.01/` — R10.4.1 SUP with 5mC
and 5hmC, GRCh38-aligned, indexed, with pre-graded hap.py and truvari benchmarks.

Part of [Genethropic](https://genethropic.com).
