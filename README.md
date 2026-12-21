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

### Running it

```bash
scripts/setup-env.sh              # project-local env at .env/ (samtools, htslib, pysam)
scripts/fetch-annotation.sh       # gene coordinates  -> data/annotation/genes.tsv
scripts/fetch-reference-tracks.sh # gaps, centromeres, segdups -> data/annotation/
.env/bin/python scripts/smoke-test.py   # list the tools and call a few
```

The annotation tables are downloaded once and held locally, never queried per request: a
per-query lookup would leak which regions a person is examining. No BAM download is needed —
the engine reads a remote indexed BAM over HTTPS range requests (D-006).

Checks:

```bash
PYTHONPATH=src .env/bin/python evals/validate.py             # eval set well-formed
PYTHONPATH=src .env/bin/python evals/run_reference_check.py  # track coordinates (offline)
PYTHONPATH=src .env/bin/python evals/run_calibration.py      # mappability, needs network
PYTHONPATH=src .env/bin/python evals/run_retry_check.py       # dropped-connection recovery
.env/bin/python evals/run_contract_check.py                  # payload shape over a live MCP session
```

## Principles

1. The BAM is the product — never deleted, never replaced by its derived VCF
2. No language model ever computes a genotype
3. Only the device sees the genome
4. Every answer is a reproducible, signed object
5. Absence is a result
6. The reference is not the truth
7. Nothing is hidden while exploring

## Status

**Phase 1 built.** Nine tools plus `manifest` over MCP, answering against the live HG002 BAM
with no local copy of it. Independently blind-tested, with the three semantic bugs that found
fixed and pinned by regression tests. Next is the step 1.6 checkpoint — pointing Claude at it
and judging the tool design.

What it can do that a variant list cannot: allele-specific methylation at imprinted loci,
methylation anywhere rather than only at called variants, read-backed phasing, and an honest
account of what the *reference* contributes to an answer — including telling a GRCh38
assembly gap from a deletion, which are otherwise indistinguishable.

Development data: GIAB HG002 from `s3://ont-open-data/giab_2025.01/` — R10.4.1 SUP with 5mC
and 5hmC, GRCh38-aligned, indexed, with pre-graded hap.py and truvari benchmarks.

Part of [Genethropic](https://genethropic.com).
