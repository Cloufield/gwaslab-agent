"""List direct imports that break ARCHITECTURE.md §2, grouped by package pair.

Usage: PYTHONPATH=src python scripts/layer_violations.py [out.json]

Counts module-level, function-level and TYPE_CHECKING imports. import-linter
(`lint-imports`) reports the same contracts as chains; this script lists edges.
"""
import sys, collections, json
sys.path.insert(0, "src")
import grimp
g = grimp.build_graph("gwaslab", cache_dir=None)
ORDER = ["gwaslab.algorithm","gwaslab.common","gwaslab.schema","gwaslab.io.formats","gwaslab.reference",
 "gwaslab.qc","gwaslab.harmonize","gwaslab.ops","gwaslab.io.sumstats","gwaslab.extension",
 "gwaslab.analysis","gwaslab.viz","gwaslab.sumstats","gwaslab.api","gwaslab.pipeline"]
ALLOW = {
 "gwaslab.algorithm": set(),
 "gwaslab.common": set(),
 "gwaslab.schema": {"gwaslab.common","gwaslab.algorithm"},
 "gwaslab.io.formats": {"gwaslab.common","gwaslab.algorithm","gwaslab.schema"},
 "gwaslab.reference": {"gwaslab.common","gwaslab.algorithm","gwaslab.schema","gwaslab.io.formats"},
}
L0L1 = {"gwaslab.common","gwaslab.algorithm","gwaslab.schema","gwaslab.io.formats","gwaslab.reference"}
ALLOW["gwaslab.qc"] = L0L1
ALLOW["gwaslab.harmonize"] = L0L1 | {"gwaslab.qc"}
ALLOW["gwaslab.ops"] = ALLOW["gwaslab.harmonize"] | {"gwaslab.harmonize"}
ALLOW["gwaslab.io.sumstats"] = ALLOW["gwaslab.ops"] | {"gwaslab.ops"}
L2 = ALLOW["gwaslab.io.sumstats"] | {"gwaslab.io.sumstats"}
ALLOW["gwaslab.extension"] = {"gwaslab.common","gwaslab.algorithm","gwaslab.schema"}
ALLOW["gwaslab.analysis"] = L2 | {"gwaslab.extension"}
ALLOW["gwaslab.viz"] = L2
ALLOW["gwaslab.sumstats"] = L2 | {"gwaslab.extension","gwaslab.analysis","gwaslab.viz"}
L4 = ALLOW["gwaslab.sumstats"] | {"gwaslab.sumstats"}
ALLOW["gwaslab.api"] = L4
ALLOW["gwaslab.pipeline"] = L4 | {"gwaslab.api"}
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
        if b is None and b_mod == "gwaslab": b = "gwaslab"
        if b is None or b == a: continue
        if b == "gwaslab" or b not in ALLOW[a]:
            for d in g.get_import_details(importer=m, imported=b_mod):
                out.append({"importer": m, "imported": b_mod, "line": d["line_number"], "code": d["line_contents"].strip()})
if len(sys.argv) > 1:
    json.dump(out, open(sys.argv[1], "w"), indent=1)
c = collections.Counter((pkg(o["importer"]), pkg(o["imported"]) or o["imported"]) for o in out)
for (a, b), n in sorted(c.items()): print(f"{a:22} -> {b:22} {n}")
print("total", len(out))
