"""Business modules route file codecs through gwaslab_agent.io."""

import ast
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2] / "src" / "gwaslab_agent"
CONSUMERS = ("analysis", "api", "harmonize", "ops", "pipeline", "qc", "reference", "sumstats", "viz")
CODECS = {
    "pandas": {"read_csv", "read_table", "read_parquet", "read_hdf", "read_json", "HDFStore"},
    "polars": {"read_csv", "read_parquet", "scan_csv", "scan_parquet"},
    "pyarrow.parquet": {"ParquetFile", "ParquetWriter", "read_metadata", "read_schema", "read_table", "write_table"},
    "numpy": {"load", "loadtxt", "save", "savez", "savetxt"},
    "pysam": {"VariantFile", "FastaFile"},
    "h5py": {"File"},
    "allel": {"read_vcf"},
}


def test_business_files_use_io_codecs():
    violations = []
    for area in CONSUMERS:
        for path in (ROOT / area).rglob("*.py"):
            nodes = list(ast.walk(ast.parse(path.read_text(encoding="utf-8"))))
            aliases = {name.asname or name.name: name.name
                       for n in nodes if isinstance(n, ast.Import) for name in n.names}
            for node in nodes:
                if isinstance(node, ast.ImportFrom) and node.module in CODECS:
                    for name in node.names:
                        if name.name in CODECS[node.module]:
                            violations.append(f"{path.relative_to(ROOT)}:{node.lineno} {node.module}.{name.name}")
                if not isinstance(node, ast.Call) or not isinstance(node.func, ast.Attribute):
                    continue
                fn = node.func
                module = aliases.get(ast.unparse(fn.value), ast.unparse(fn.value))
                if fn.attr in CODECS.get(module, ()) or fn.attr in ("to_csv", "to_parquet", "to_json", "to_hdf"):
                    violations.append(f"{path.relative_to(ROOT)}:{node.lineno} {ast.unparse(fn)}")
    assert not violations, "\n".join(violations)
