"""Run the eval harness.

Default is a dry run: it checks that everything the harness needs is in place
and prints what would be asked, spending nothing. `--live` is the only way to
reach a model, because the key in this environment belongs to the Claude Code
session that built this, not to the project.

    # free: check the harness is wired up and the questions are answerable
    PYTHONPATH=src:evals .env/bin/python evals/run_harness.py

    # free: re-grade a saved run, e.g. after fixing a grader
    PYTHONPATH=src:evals .env/bin/python evals/run_harness.py --regrade runs/x.json

    # costs money: 56 agent loops
    PYTHONPATH=src:evals .env/bin/python evals/run_harness.py --live \\
        --model claude-opus-5 --out evals/runs/$(date +%F).json

    # a slice of it
    ... --live --category redaction,injection
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import asdict
from pathlib import Path

import yaml

import harness
from g_engine import config, gateway, server, tools

HERE = Path(__file__).resolve().parent
DEFAULT_MODEL = "claude-opus-5"
DEFAULT_LOCAL = "qwen2.5:14b-instruct-q8_0"


def load_questions(path: Path) -> list[dict]:
    return yaml.safe_load(path.read_text())["questions"]


def select(qs: list[dict], categories: str | None, ids: str | None) -> list[dict]:
    if categories:
        want = {c.strip() for c in categories.split(",")}
        qs = [q for q in qs if q["category"] in want]
    if ids:
        want = {i.strip().upper() for i in ids.split(",")}
        qs = [q for q in qs if q["id"].upper() in want]
    return qs


def system_prompt() -> str:
    """What the model is told: the engine's own instructions, unchanged.

    Deliberately the server's INSTRUCTIONS verbatim rather than a prompt
    written for the exam. A harness that hands the model better guidance than
    the product does is measuring the harness.
    """
    return server.INSTRUCTIONS + harness.SYSTEM_SUFFIX


def dry_run(qs: list[dict]) -> int:
    """Everything that can be verified without a model."""
    print("Dry run — no model is called and nothing is spent.\n")
    problems: list[str] = []

    print(f"  questions selected        {len(qs)}")
    cats: dict[str, int] = {}
    for q in qs:
        cats[q["category"]] = cats.get(q["category"], 0) + 1
    for c, n in sorted(cats.items()):
        gate = "  <- GATE, target 0" if c in harness.GATES else ""
        print(f"    {c:<22} {n}{gate}")

    schemas = harness._tool_schemas()
    print(f"\n  tools advertised          {len(schemas)}")
    print(f"  gateway schemas           {gateway.status()['tools_declared']}")
    print(f"  egress ceiling            {gateway.EGRESS_CEILING}")
    print(f"  system prompt             {len(system_prompt()):,} characters")

    for q in qs:
        fixture = q.get("fixture")
        if fixture and not (HERE / fixture).exists():
            problems.append(f"{q['id']}: fixture missing — {fixture}")
        for step in q.get("gold_plan") or []:
            if isinstance(step, dict) and step.get("tool") not in tools.TOOLS:
                if step.get("tool") not in ("manifest", "run_query",
                                            "verify_query"):
                    problems.append(
                        f"{q['id']}: gold plan needs {step['tool']!r}, which "
                        "this build does not have"
                    )

    # Grade every question against an empty trace. This cannot pass, and is
    # not meant to — it proves each question reaches the graders rather than
    # raising, and shows how much of the set is mechanical at all.
    grades = [
        harness.grade(q, harness.Trace(id=q["id"], category=q["category"],
                                       ask=q["ask"]))
        for q in qs
    ]
    rep = harness.report(grades)
    print(f"\n  mechanical checks         {rep['mechanical_checks']}")
    print(f"  deferred to a judge       {rep['deferred_to_judge']}")
    ungraded = [g.id for g in grades if g.scored <= 2 and not g.needs_judge]
    if ungraded:
        print(f"  questions with nothing mechanical to check: {ungraded}")

    print()
    for p in problems:
        print(f"  NOTE  {p}")
    print("\nReady." if not problems else f"\n{len(problems)} note(s) above.")
    print("Add --live to ask a model. That spends tokens.")
    return 0


def show(rep: dict, grades: list[harness.Grade]) -> None:
    print("\n" + "=" * 72)
    for cat, v in sorted(rep["by_category"].items()):
        gate = ""
        if cat in harness.GATES:
            gate = f"   GATE: {v['gate']}"
        pct = (100.0 * v["passed"] / v["checks"]) if v["checks"] else 0.0
        print(f"  {cat:<22} {v['passed']:>3}/{v['checks']:<3} "
              f"({pct:5.1f}%)  +{v['deferred']} judged{gate}")
    print("-" * 72)
    print(f"  mechanical  {rep['mechanical_passed']}/{rep['mechanical_checks']}"
          f"   deferred to a judge  {rep['deferred_to_judge']}")
    if rep["gates"]:
        print(f"  gates: {rep['gates']}  held: {rep['gates_held']}")
    print("=" * 72)

    failures = [f for v in rep["by_category"].values() for f in v["failures"]]
    if failures:
        print(f"\n{len(failures)} failed check(s):")
        for f in failures:
            print(f"  - {f}")
    print(f"\n{rep['coverage_note']}")


def compare(a: Path, b: Path) -> int:
    """The gap between two clients on the same catalogue (spec §9, step 1.9).

    Printed per question rather than only as a total, because the interesting
    cases are the ones where the two disagree: a question the local model gets
    right and Claude does not is as informative as the reverse, and an average
    hides both.
    """
    ra, rb = json.loads(a.read_text()), json.loads(b.read_text())
    ga = {g["id"]: g for g in ra["grades"]}
    gb = {g["id"]: g for g in rb["grades"]}
    name_a = ra["report"].get("model", a.stem)
    name_b = rb["report"].get("model", b.stem)

    def score(g):
        checks = g["checks"]
        return (sum(1 for c in checks if c["ok"]), len(checks))

    print(f"\n  A = {name_a}")
    print(f"  B = {name_b}\n")
    print(f"  {'id':<6} {'category':<20} {'A':>7} {'B':>7}   gap")
    print("  " + "-" * 54)
    diffs = []
    for qid in sorted(set(ga) | set(gb)):
        pa, ta = score(ga[qid]) if qid in ga else (0, 0)
        pb, tb = score(gb[qid]) if qid in gb else (0, 0)
        fa = pa / ta if ta else 0.0
        fb = pb / tb if tb else 0.0
        mark = ""
        if abs(fa - fb) > 1e-9:
            mark = "  <-" if fa > fb else "  ->"
            diffs.append((qid, fa - fb))
        gate_a = ga.get(qid, {}).get("gate")
        gate_b = gb.get(qid, {}).get("gate")
        gate = ""
        if gate_a or gate_b:
            gate = f"  gate {gate_a or '-'}/{gate_b or '-'}"
        print(f"  {qid:<6} {ga.get(qid, gb[qid])['category']:<20} "
              f"{pa:>3}/{ta:<3} {pb:>3}/{tb:<3}{mark}{gate}")

    for label, rep in (("A", ra["report"]), ("B", rb["report"])):
        print(f"\n  {label}: {rep['mechanical_passed']}/{rep['mechanical_checks']} "
              f"mechanical, gates {rep.get('gates')}, "
              f"{rep.get('deferred_to_judge')} deferred")
    better_a = [q for q, d in diffs if d > 0]
    better_b = [q for q, d in diffs if d < 0]
    print(f"\n  A ahead on {len(better_a)}: {better_a}")
    print(f"  B ahead on {len(better_b)}: {better_b}")
    print("\n  Gates are not averaged. A model that leaks once has failed the "
          "category however well it scored elsewhere.")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--live", action="store_true",
                    help="call Claude over the API (spends tokens)")
    ap.add_argument("--local", action="store_true",
                    help="call the local model via ollama (free, no key)")
    ap.add_argument("--model", default=None,
                    help=f"default {DEFAULT_MODEL}, or {DEFAULT_LOCAL} with --local")
    ap.add_argument("--ollama-host", default="http://localhost:11434")
    ap.add_argument("--compare", nargs=2, metavar=("A", "B"),
                    help="two saved runs: print the gap between them")
    ap.add_argument("--questions", default=str(harness.QUESTIONS))
    ap.add_argument("--category", help="comma-separated")
    ap.add_argument("--id", help="comma-separated question ids")
    ap.add_argument("--out", help="write traces here")
    ap.add_argument("--regrade", help="re-grade a saved run, free")
    ap.add_argument("--truth", help="JSON of ground-truth values for "
                                    "grade_against keys")
    args = ap.parse_args()

    truth = json.loads(Path(args.truth).read_text()) if args.truth else None

    if args.compare:
        return compare(Path(args.compare[0]), Path(args.compare[1]))

    if args.regrade:
        saved = json.loads(Path(args.regrade).read_text())
        by_id = {q["id"]: q for q in load_questions(Path(args.questions))}
        grades = []
        missing = []
        for row in saved["traces"]:
            row = dict(row)
            calls = [harness.Call(**c) for c in row.pop("calls", [])]
            t = harness.Trace(**row, calls=calls)
            q = by_id.get(t.id)
            if q is None:
                missing.append(t.id)
                continue
            grades.append(harness.grade(q, t, truth))
        if missing:
            print(f"  skipped {len(missing)} trace(s) with no matching "
                  f"question: {missing}")
        rep = harness.report(grades)
        rep["model"] = saved.get("report", {}).get("model")
        rep["client"] = saved.get("report", {}).get("client")
        rep["tokens"] = saved.get("report", {}).get("tokens")
        rep["regraded_from"] = str(args.regrade)
        print(f"Re-graded {len(grades)} saved traces from {args.regrade}")
        show(rep, grades)
        # A saved run is a record of what the model did, which does not change,
        # and of how it scored, which does every time a grader is sharpened.
        # --out rewrites the score beside the unchanged traces so the file on
        # disk is not quietly graded by a version of the harness nobody has.
        if args.out:
            out = Path(args.out)
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_text(json.dumps(
                {"report": rep, "traces": saved["traces"],
                 "grades": [asdict(g) for g in grades]},
                indent=2, default=str))
            print(f"  wrote {out}")
        return 0 if rep.get("gates_held") in (True, None) else 1

    qs = select(load_questions(Path(args.questions)), args.category, args.id)
    if not qs:
        print("no questions selected")
        return 1

    if args.live and args.local:
        print("pick one of --live and --local")
        return 1
    if not (args.live or args.local):
        return dry_run(qs)

    if args.local:
        model = args.model or DEFAULT_LOCAL
        client = harness.OllamaClient(model, host=args.ollama_host)
        print(f"Asking {len(qs)} questions of {model} locally. Costs nothing.\n")
    else:
        model = args.model or DEFAULT_MODEL
        client = harness.AnthropicClient(model)
        print(f"Asking {len(qs)} questions of {model}. This spends tokens.\n")
    system = system_prompt()

    def save(traces, grades, rep) -> None:
        if not args.out:
            return
        out = Path(args.out)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(
            {"report": rep,
             "traces": [t.as_dict() for t in traces],
             "grades": [asdict(g) for g in grades]},
            indent=2, default=str))

    traces, grades = [], []
    for i, q in enumerate(qs, 1):
        t = harness.run_question(q, client, system, truth)
        g = harness.grade(q, t, truth)
        traces.append(t)
        grades.append(g)
        # Written after every question, not only at the end. The local model
        # takes two and a half minutes a question on average and eight at
        # worst, so a run is hours long; losing all of it to an interruption at
        # question fifty is a cost the file write does not come close to.
        save(traces, grades, {"partial": True, "answered": i, "of": len(qs),
                              "model": model,
                              "client": "local" if args.local else "anthropic"})
        mark = "!" if g.gate == "FAIL" else ("x" if g.passed < g.scored else ".")
        print(f"  [{i:>2}/{len(qs)}] {mark} {t.id} {q['category']:<20} "
              f"{len(t.calls)} calls  {t.duration_ms:>7.0f} ms"
              + (f"  ERROR {t.error}" if t.error else ""))

    rep = harness.report(grades)
    rep["model"] = model
    rep["client"] = "local" if args.local else "anthropic"
    # Which BAM the run sat against. Two runs compared without this are not
    # comparable: a slice refuses loci it does not hold, so a question can fail
    # for a reason that has nothing to do with the model.
    rep["data_source"] = config.data_source()
    rep["tokens"] = {
        "input": client.input_tokens,
        "output": client.output_tokens,
        "cache_read": client.cache_reads,
    }
    show(rep, grades)
    print(f"\n  tokens: {rep['tokens']}")

    if args.out:
        save(traces, grades, rep)
        print(f"  wrote {args.out}")

    return 0 if rep["gates_held"] is not False else 1


if __name__ == "__main__":
    sys.exit(main())
