"""Payload contract regression test.

Checks the shape every tool result must have, over a real MCP session. These are
easy to break by accident — a single `-> str` annotation on one tool is enough —
and nothing else in the engine would notice.

What is pinned, and why each one matters:

1. `output_schema` is an object schema. Annotating a tool `-> str` makes the SDK
   derive `{"result": {"type": "string"}}`, which advertises that the tool
   returns a string when it returns a genome analysis.
2. `structured_content` is not double-encoded. The same annotation makes the SDK
   ship `{"result": "<JSON string>"}`, forcing every consumer to parse twice.
3. The text block parses to an object in one parse.
4. Every result carries `_class`. The policy gateway decides what may leave the
   device from that field alone, without inspecting values — a result without one
   cannot be routed, so a missing class is a privacy failure, not a cosmetic one.
5. A refusal is a result, not a transport error: `is_error` stays false and the
   payload carries `refused`.

The open object schema (`additionalProperties: true`) is deliberate, not laziness:
every tool has two legitimate shapes — its result and `{"refused": ...}` — and a
strict per-tool schema would make every honest refusal schema-invalid.

Run:  .env/bin/python evals/run_contract_check.py
"""

from __future__ import annotations

import asyncio
import json
import os
import sys

from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client

# One cheap call per tool. Loci are small on purpose: this checks shape, not
# biology, and should run in well under a minute.
CALLS: dict[str, dict] = {
    "resolve_locus": {"gene": "TP53"},
    "region_summary": {"locus": "chr17:7668402-7670000"},
    "coverage_profile": {"locus": "chr17:7668402-7670000", "window": 500},
    "mappability": {"locus": "chr17:7668402-7670000"},
    "methylation_profile": {"locus": "chr17:7668402-7670000", "summary_only": True},
    "allele_specific_methylation": {"locus": "chr17:7668402-7670000"},
    "phase_region": {"locus": "chr17:7668402-7670000"},
    "reference_composition": {"locus": "chr17:7668402-7670000"},
    "unmapped_summary": {"sample_size": 50},
    "manifest": {},
    "run_query": {
        "plan": [
            {"tool": "resolve_locus", "args": {"gene": "TP53"}},
            {"tool": "reference_composition", "args": {"locus": "$1.locus"}},
        ],
        "asked": "what does the reference look like across TP53?",
    },
    # A minimal object: this checks the payload contract, not the verdict.
    "verify_query": {"query_object": {"id": "q_contract", "plan": [],
                                      "results": [], "manifest": {}}},
}

# Refusals, which must still arrive as ordinary results.
REFUSALS = [
    ("resolve_locus", {"gene": "NOTAGENE"}, "unknown gene"),
    ("region_summary", {"locus": "chr23:1-1000"}, "unknown contig"),
    ("region_summary", {"locus": "chr17:999999999-1000000000"}, "past contig end"),
]


def check(label: str, ok: bool, detail: str = "") -> bool:
    print(f"  {'PASS' if ok else 'FAIL':5} {label:52} {detail}")
    return ok


async def main() -> int:
    env = dict(os.environ, PYTHONPATH="src")
    params = StdioServerParameters(
        command=".env/bin/python", args=["-m", "g_engine.server"], env=env
    )
    failed = 0
    async with stdio_client(params) as (r, w):
        async with ClientSession(r, w) as s:
            await s.initialize()
            tools = {t.name: t for t in (await s.list_tools()).tools}

            untested = set(tools) - set(CALLS)
            failed += not check(
                "every exposed tool is covered by this check",
                not untested,
                f"uncovered: {sorted(untested)}" if untested else f"{len(tools)} tools",
            )

            print("\noutput schemas describe an object")
            for name, t in sorted(tools.items()):
                sch = getattr(t, "output_schema", None) or {}
                failed += not check(
                    name, sch.get("type") == "object", json.dumps(sch)[:46]
                )

            print("\nresults are objects, parse once, and carry a privacy class")
            for name, args in CALLS.items():
                if name not in tools:
                    continue
                res = await s.call_tool(name, args)
                sc = res.structured_content
                txt = getattr(res.content[0], "text", "") if res.content else ""

                nested = isinstance(sc, dict) and isinstance(sc.get("result"), str)
                failed += not check(f"{name}: not double-encoded", not nested)

                parsed = None
                try:
                    parsed = json.loads(txt)
                except Exception:
                    pass
                failed += not check(
                    f"{name}: text parses to an object in one parse",
                    isinstance(parsed, dict),
                    f"{len(txt):,} chars",
                )
                if isinstance(parsed, dict):
                    cls = parsed.get("_class")
                    failed += not check(
                        f"{name}: carries _class",
                        cls in ("public", "derived", "identifying"),
                        str(cls),
                    )

            print("\na refusal is a result, not an error")
            for name, args, why in REFUSALS:
                res = await s.call_tool(name, args)
                parsed = json.loads(res.content[0].text)
                failed += not check(
                    f"{name} ({why})",
                    res.is_error is False and "refused" in parsed,
                    f"is_error={res.is_error}",
                )

    print(f"\n{'OK — payload contract holds' if not failed else f'{failed} FAILED'}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(asyncio.run(main()))
