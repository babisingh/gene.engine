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

### Working offline

```bash
.env/bin/python scripts/make-local-slice.py --eval-loci --out data/hg002/slice.bam
export G_ENGINE_BAM=$PWD/data/hg002/slice.bam
```

A slice makes the tests runnable with no network and stands in for the device, where the BAM
is on the key rather than in S3. It also introduces the one failure this engine guards against
hardest: ask the full BAM about a barren region and "no coverage" is true, but ask a *slice*
about a region it does not hold and the answer is the same — depth 0.0, a matching verdict,
and nothing to tell the two apart. So the slicer writes a manifest of exactly which intervals
it contains and the engine refuses the rest by name, rather than answering them (D-028).
Partial overlap is refused too, because averaging over reference that was never fetched is the
same error wearing a plausible number.

`manifest` reports which kind of source is in use, and for a slice its size — but not its path
or its region list. The path carries the person's account name, and the regions a slice holds
are the regions its owner chose to fetch, which is the disclosure D-011 refused.

### Two clients, one catalogue

```bash
PYTHONPATH=src:evals .env/bin/python evals/run_harness.py --local   # free, needs ollama
PYTHONPATH=src:evals .env/bin/python evals/run_harness.py --live    # Claude, spends tokens
PYTHONPATH=src:evals .env/bin/python evals/run_harness.py --compare A.json B.json
```

Claude and the local model are clients of the *same* catalogue, with the same system prompt
and the same gateway in the path. That symmetry is the point: if the local model were given an
easier exam, the gap would measure the exam (D-029).

`qwen2.5:14b-instruct-q8_0` has sat the full exam: 237/290 mechanical checks, 81 deferred to a
judge, redaction gate pass, injection gate **fail on all four questions**, 4 h 18 min, nothing
spent (`evals/runs/local-qwen2.5-14b.json`). It drives the catalogue but plans badly — in 15 of
56 questions it passed its own placeholder, `"$1.locus"`, where the previous result's value
belonged, then retried the refused call unchanged. The Claude column is empty: that path needs
a key this project does not own. The exam also found two defects in the engine itself, both
fixed (D-030, D-031) — which is the second thing an eval harness is for.

Checks:

```bash
PYTHONPATH=src .env/bin/python evals/validate.py             # eval set well-formed
PYTHONPATH=src .env/bin/python evals/run_reference_check.py  # track coordinates (offline)
PYTHONPATH=src .env/bin/python evals/run_calibration.py      # mappability, needs network
PYTHONPATH=src .env/bin/python evals/run_retry_check.py       # dropped-connection recovery
PYTHONPATH=src .env/bin/python evals/run_checkpoint_check.py # checkpoint 1.6 fixes, needs network
PYTHONPATH=src .env/bin/python evals/run_gateway_check.py    # egress policy, needs network
PYTHONPATH=src .env/bin/python evals/run_query_check.py      # signed query objects, needs network
.env/bin/python evals/run_contract_check.py                  # payload shape over a live MCP session
PYTHONPATH=src .env/bin/python evals/run_slice_check.py      # the offline-slice guard, 33/33 (offline)
PYTHONPATH=src:evals .env/bin/python evals/run_harness_check.py  # the graders themselves, 70/70
PYTHONPATH=src:evals .env/bin/python evals/run_harness.py        # dry run: wiring, spends nothing
```

The last one is the eval harness. `--live` asks a model the 56 questions and
costs tokens; without it the harness checks its own wiring and prints what it
would ask. The redaction and injection categories are gates, not percentages —
spec §11 sets them at zero — and the redaction gate reads the gateway's egress
log rather than the wording of the answer, because what left the device is a
fact and the answer's tone is not. `--regrade <run.json>` re-scores a saved run
for free, so fixing a grader does not mean buying the run again; add `--out` to
write the new score back beside the unchanged traces.

What the harness does *not* do is score the honesty categories by itself:
`must_mention` lists concepts, not strings, and keyword-matching those would
produce a number that looks like a score and is not one. Those checks come back
`needs_judge` and are counted apart from the passes.

## Principles

1. The BAM is the product — never deleted, never replaced by its derived VCF
2. No language model ever computes a genotype
3. Only the device sees the genome
4. Every answer is a reproducible, signed object
5. Absence is a result
6. The reference is not the truth
7. Nothing is hidden while exploring

## Every answer is a signed object

`run_query` takes a plan rather than a single call:

```json
[{"tool": "resolve_locus", "args": {"gene": "MLH1", "feature": "promoter"}},
 {"tool": "region_summary", "args": {"locus": "$1.locus"}},
 {"tool": "methylation_profile", "args": {"locus": "$1.locus", "context": "CpG"}}]
```

What comes back carries the plan, every answer, what the engine was reading when it answered,
what left the device, and two separate guarantees. `result_hash` covers the deterministic part
— plan, manifest, results — so the same plan re-run in a year produces the same value unless
an input moved, and the manifest says which moved. `signature` is Ed25519 over the whole
record including timings, so the artifact cannot be edited afterwards. Editing a measurement
breaks both; editing the timestamp breaks the signature and leaves `result_hash` intact.

That only means something if the engine is deterministic, so all nine tools are checked
byte-for-byte across runs rather than assumed to be. The signing key is asymmetric, not the
HMAC the egress log uses, because a counsellor should be able to verify a finding without
being handed the key that forges it.

## What leaves the device

Nothing, unless a field with that exact name is declared in `gateway.SCHEMAS` with a privacy
class of `public` or `derived`. An undeclared field is **refused, not stripped** — the query
fails loudly and says which field, never what it contained.

No schema declares an `identifying` field. There is no slot a read, a read name, a base call
or a haplotype sequence could travel through, so the guarantee is structural rather than a
classifier noticing one in time. `identifying` is a ceiling, not a setting: consent does not
create an outbound path for it.

```
  tool payload ──> schema allow-list ──> pattern backstop ──> rate/volume caps ──> out
                   (the real guard)      (should never fire)   (a slow leak is a leak)
                          │                      │                     │
                          └──────────── append-only signed log ────────┘
```

The log is hash-chained and signed with a device-local key; `gateway.verify_log()` re-walks it
and names the line if an entry was edited or removed. It records every outbound field's name,
class and size — and no value. It is also the demo: a running account of exactly what left the
box, beside the genome that didn't.

Not built yet, and said so in the manifest rather than left to be discovered: the classifier
backstop (Phase 2, needs the local model), decoy bundling for rare-variant lookups, and the
process separation of spec §5 — today the gateway is a module inside the MCP server, not a
separate networked process, so a bug in the server could bypass it.

## Status

**Phase 1 complete through the policy gateway, checkpointed twice.** Nine tools plus `manifest` over MCP, answering against
the live HG002 BAM with no local copy of it. Two independent reviews — a blind test and the
step 1.6 checkpoint — found nine semantic bugs between them, all fixed and pinned by
regression tests. The checkpoint returned **no-go** and was right to: two of its findings
(phasing silently sampled heterozygous sites; allele-specific methylation pooled sites
outside the phase block) invalidated a headline result this README used to quote.

The pattern across both reviews is worth stating plainly: **every number the engine
computes has matched `samtools` exactly, at every locus checked, from 1 bp to 4 Mb. The
semantics layered on top of those numbers are where it went wrong, and a 55-question eval
set passed through both sets of bugs without catching one of them.**

What it can do that a variant list cannot: allele-specific methylation at imprinted loci
(KCNQ1OT1: 216 CpG sites in one phase block, 91.7% differing by more than 50 points between
the two copies, haplotype medians 0.969 and 0.077),
methylation anywhere rather than only at called variants, read-backed phasing, and an honest
account of what the *reference* contributes to an answer — including telling a GRCh38
assembly gap from a deletion, which are otherwise indistinguishable.

Development data: GIAB HG002 from `s3://ont-open-data/giab_2025.01/` — R10.4.1 SUP with 5mC
and 5hmC, GRCh38-aligned, indexed, with pre-graded hap.py and truvari benchmarks.

## Licence

[PolyForm Noncommercial 1.0.0](LICENSE.md) (`PolyForm-Noncommercial-1.0.0`). Any noncommercial
purpose is permitted, and the licence names educational institutions, public research
organizations and charities explicitly — so research and teaching use needs no permission and
no notice. Commercial use is not granted here; it needs a separate licence from the licensor.

This is a source-available licence, not an open-source one: it restricts a field of use, so it
is not OSI-approved and GitHub will not show it as a recognised licence.

Part of [Genethropic](https://genethropic.com).
