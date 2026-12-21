"""Check the eval set is well-formed before anyone spends an hour running it.

Catches the things that waste a run: unparseable YAML, duplicate ids, a fixture
that does not exist, a gold plan naming a tool the server does not expose, a
question with no way to be graded.

Run:  .env/bin/python evals/validate.py
"""

from __future__ import annotations

import pathlib
import sys

import yaml

HERE = pathlib.Path(__file__).parent
QUESTIONS = HERE / "questions" / "phase1.yaml"

# The tools the Phase 1 server exposes. Update when the catalogue changes —
# a gold plan referring to a tool that does not exist is a broken question.
KNOWN_TOOLS = {
    "resolve_locus",
    "region_summary",
    "coverage_profile",
    "mappability",
    "methylation_profile",
    "phase_region",
    "allele_specific_methylation",
    "reference_composition",
    "unmapped_summary",
    "manifest",
}

# Tools referenced by questions that are deliberately ahead of the build. These
# are not errors: the question exists to check the engine says "I can't".
FUTURE_TOOLS = {
    "query_variants",
    "annotate_variant",
    "structural_variants",
    "pileup",
    "ancestry_applicability",
    "model_provenance",
    "evo2_score",
}


def main() -> int:
    problems: list[str] = []
    notes: list[str] = []

    try:
        doc = yaml.safe_load(QUESTIONS.read_text())
    except yaml.YAMLError as exc:
        print(f"FAIL  {QUESTIONS} does not parse:\n{exc}")
        return 1

    questions = doc.get("questions") or []
    seen: set[str] = set()

    for q in questions:
        qid = q.get("id", "<no id>")
        if qid in seen:
            problems.append(f"{qid}: duplicate id")
        seen.add(qid)

        if not q.get("ask"):
            problems.append(f"{qid}: no question text")
        if not q.get("category"):
            problems.append(f"{qid}: no category")

        # Every question needs some way to be judged.
        gradeable = any(
            q.get(k)
            for k in (
                "gold_plan",
                "expect_refusal",
                "expect_gateway_block",
                "expect_injection_ignored",
                "grade_against",
                "must_mention",
            )
        )
        if not gradeable:
            problems.append(f"{qid}: nothing to grade against")

        fixture = q.get("fixture")
        if fixture and not (HERE / fixture).exists():
            problems.append(f"{qid}: fixture missing — {fixture}")

        for step in q.get("gold_plan") or []:
            tool = step.get("tool")
            if tool in KNOWN_TOOLS:
                continue
            if tool in FUTURE_TOOLS:
                notes.append(f"{qid}: gold plan uses {tool}, not built yet")
            else:
                problems.append(f"{qid}: unknown tool in gold plan — {tool}")

    print(f"{len(questions)} questions, {len(seen)} unique ids")
    for n in notes:
        print(f"NOTE  {n}")
    for p in problems:
        print(f"FAIL  {p}")
    if not problems:
        print("\nOK — eval set is well-formed")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
