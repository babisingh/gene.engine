"""Start the MCP server over stdio, list its tools, and run a few calls."""
import asyncio, json, sys, os
from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client

async def main():
    env = dict(os.environ, PYTHONPATH="src")
    params = StdioServerParameters(
        command=".env/bin/python", args=["-m", "g_engine.server"], env=env
    )
    async with stdio_client(params) as (r, w):
        async with ClientSession(r, w) as s:
            await s.initialize()
            tl = await s.list_tools()
            print(f"=== {len(tl.tools)} tools ===")
            for t in tl.tools:
                props = (getattr(t, "input_schema", None) or {}).get("properties", {})
                print(f"  {t.name}({', '.join(props)})")
            for name, args in [
                ("manifest", {}),
                # Both now refuse: refGene places each at both copies.
                ("resolve_locus", {"gene": "SMN1"}),
                ("resolve_locus", {"gene": "SMN2"}),
                ("mappability", {"locus": "chr5:70925030-70953942"}),
                ("resolve_locus", {"gene": "NOTAGENE"}),
                ("region_summary", {"locus": "chr1:1-9000000"}),
                # The three fixed behaviours, over the wire.
                ("region_summary", {"locus": "chr17:999999999-1000000000"}),
                ("region_summary", {"locus": "chr23:1-100000"}),
                ("methylation_profile", {"locus": "chr3:36991350-36993850",
                                         "context": "CpG", "summary_only": True}),
                ("allele_specific_methylation", {"locus": "chr20:58839748-58911192"}),
            ]:
                res = await s.call_tool(name, args)
                txt = getattr(res.content[0], "text", str(res.content[0]))
                try:
                    d = json.loads(txt)
                    d.pop("_manifest", None)
                    txt = json.dumps(d, indent=2)
                except Exception:
                    pass
                print(f"\n=== {name}({args}) ===\n{txt[:700]}")

asyncio.run(main())
