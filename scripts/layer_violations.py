"""List direct imports that break ARCHITECTURE.md §2, grouped by package pair.

Usage: PYTHONPATH=src python scripts/layer_violations.py [out.json]

Counts module-level, function-level and TYPE_CHECKING imports. import-linter
(`lint-imports`) reports the same contracts as chains; this script lists edges.
"""
import sys, collections, json
sys.path.insert(0, "src")
import grimp
g = grimp.build_graph("gwaslab_agent", cache_dir=None)
ORDER = ["gwaslab_agent.algorithm","gwaslab_agent.common","gwaslab_agent.schema","gwaslab_agent.io","gwaslab_agent.reference",
 "gwaslab_agent.qc","gwaslab_agent.harmonize","gwaslab_agent.ops","gwaslab_agent.extension",
 "gwaslab_agent.analysis","gwaslab_agent.viz","gwaslab_agent.sumstats","gwaslab_agent.phenotype","gwaslab_agent.api","gwaslab_agent.pipeline"]
ALLOW = {
 "gwaslab_agent.algorithm": set(),
 "gwaslab_agent.common": set(),
 "gwaslab_agent.schema": {"gwaslab_agent.common","gwaslab_agent.algorithm"},
 "gwaslab_agent.io": {"gwaslab_agent.common","gwaslab_agent.algorithm","gwaslab_agent.schema"},
 "gwaslab_agent.reference": {"gwaslab_agent.common","gwaslab_agent.algorithm","gwaslab_agent.schema","gwaslab_agent.io"},
}
L0L1 = {"gwaslab_agent.common","gwaslab_agent.algorithm","gwaslab_agent.schema","gwaslab_agent.io","gwaslab_agent.reference"}
ALLOW["gwaslab_agent.qc"] = L0L1
ALLOW["gwaslab_agent.harmonize"] = L0L1 | {"gwaslab_agent.qc"}
ALLOW["gwaslab_agent.ops"] = ALLOW["gwaslab_agent.harmonize"] | {"gwaslab_agent.harmonize"}
L2 = ALLOW["gwaslab_agent.ops"] | {"gwaslab_agent.ops"}
ALLOW["gwaslab_agent.extension"] = {"gwaslab_agent.common","gwaslab_agent.algorithm","gwaslab_agent.schema"}
ALLOW["gwaslab_agent.analysis"] = L2 | {"gwaslab_agent.extension"}
ALLOW["gwaslab_agent.viz"] = L2
ALLOW["gwaslab_agent.sumstats"] = L2 | {"gwaslab_agent.extension","gwaslab_agent.analysis","gwaslab_agent.viz"}
ALLOW["gwaslab_agent.phenotype"] = ALLOW["gwaslab_agent.sumstats"]
L4 = ALLOW["gwaslab_agent.sumstats"] | {"gwaslab_agent.sumstats", "gwaslab_agent.phenotype"}
ALLOW["gwaslab_agent.api"] = L4
ALLOW["gwaslab_agent.pipeline"] = L4 | {"gwaslab_agent.api"}
def pkg(m):
    for p in sorted(ORDER, key=len, reverse=True):
        if m == p or m.startswith(p + "."): return p
    return None
out = []
for m in sorted(g.modules):
    a = pkg(m)
    if a is None: continue
    for b_mod in g.find_modules_directly_imported_by(m):
        b = pkg(b_mod)
        if b is None and b_mod == "gwaslab_agent": b = "gwaslab_agent"
        if b is None or b == a: continue
        if b == "gwaslab_agent" or b not in ALLOW[a]:
            for d in g.get_import_details(importer=m, imported=b_mod):
                out.append({"importer": m, "imported": b_mod, "line": d["line_number"], "code": d["line_contents"].strip()})
if len(sys.argv) > 1:
    json.dump(out, open(sys.argv[1], "w"), indent=1)
c = collections.Counter((pkg(o["importer"]), pkg(o["imported"]) or o["imported"]) for o in out)
for (a, b), n in sorted(c.items()): print(f"{a:22} -> {b:22} {n}")
print("total", len(out))
