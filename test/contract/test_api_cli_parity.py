"""Every op gives the same table through the Python API and the CLI (ARCHITECTURE.md §5.7, L4–L5).

Both sides start from the same GSF. The Python side calls the method on ``load_gsf``; the CLI
side runs ``gwaslab <group> <op> --in X --out Y`` in-process (``gwaslab_cli.v5.main``), which
parses the flags from the manifest and writes a GSF. The two tables must have the same
content checksum (``pipeline.outputs.table_checksum``, stable across the GSF round trip).

Every sumstats → sumstats op in the manifest is either in ``CASES`` or in ``EXCLUDED`` with
the reason; a new op fails ``test_every_sumstats_op_is_covered`` until it is placed.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pytest

from gwaslab.common.registry import MANIFEST_PATH, load_manifest
from gwaslab.pipeline.outputs import table_checksum

RAW = Path(__file__).resolve().parents[1] / "raw"
MANIFEST = {o["id"]: o for o in load_manifest(MANIFEST_PATH)["ops"]}

# op id -> (input GSF, Python keyword arguments)
# "raw": dirty_sumstats.tsv as loaded; "checked": realistic_sumstats.tsv after basic_check.
# Loaded with fmt="gwaslab", which keeps every reserved column (fmt="auto" drops CHISQ and N_CONTROL).
CASES: dict[str, tuple[str, dict[str, Any]]] = {
    "qc.basic_check": ("raw", {}),
    "qc.basic_check[remove]": ("raw", {"remove": True, "remove_dup": True}),
    "qc.check_data_consistency": ("checked", {}),
    "qc.check_sanity": ("raw", {}),
    "qc.fill_data": ("checked", {"cols": ["MLOG10P", "Z", "CHISQ"]}),
    "qc.fix_allele": ("raw", {}),
    "qc.fix_chr": ("raw", {}),
    "qc.fix_chr[remove]": ("raw", {"remove": True}),
    "qc.fix_id": ("raw", {}),
    "qc.fix_pos": ("raw", {}),
    "qc.flip_allele_stats": ("checked", {}),
    "qc.flip_snpid": ("checked", {}),
    "qc.normalize_allele": ("raw", {}),
    "qc.remove_dup": ("raw", {}),
    "qc.set_build": ("raw", {"build": "38"}),
    "qc.sort_column": ("raw", {}),
    "qc.sort_coordinate": ("checked", {}),
    "qc.strip_snpid": ("raw", {}),
    "ops.filter_flanking": ("checked", {"variant_ids": ["1:10949462_C_T"], "window_kb": 500}),
    "ops.filter_region": ("checked", {"region": "1:10949460-10949464"}),
    "ops.filter_status": ("raw", {"preset": "coords_ok"}),
    "ops.filter_status[fields]": ("checked", {"fields": {"allele": "snp"}, "keep": False}),
    "ops.filter_value": ("checked", {"expr": "CHR IN (1, 2)"}),
    "ops.filter_variants": ("checked", {"kind": "snp"}),
    "ops.get_density": ("checked", {}),
    "ops.get_ess": ("checked", {}),
    "ops.get_per_snp_r2": ("checked", {}),
    "ops.infer_build": ("checked", {}),
    "ops.random_variants": ("checked", {"n_variants": 5, "seed": 11}),
    "ops.search": ("checked", {"variant_ids": ["6:3265891_A_G", "1:10949462_C_T"]}),
}

EXCLUDED: dict[str, str] = {
    "harmonize.align_to_template": "needs a second study as template (multi-input path)",
    "harmonize.annotate_sumstats": "needs a GTF; covered when test/ref has the miniature set (T6)",
    "harmonize.assign_rsid": "needs an rsID reference; T6 miniature set",
    "harmonize.check_af": "needs bcftools and a VCF; T6 miniature set",
    "harmonize.check_ref": "needs a FASTA; T6 miniature set",
    "harmonize.harmonize": "needs reference files; T6 miniature set",
    "harmonize.infer_af": "needs bcftools and a VCF; T6 miniature set",
    "harmonize.infer_strand": "needs bcftools and a VCF; T6 miniature set",
    "harmonize.liftover": "needs the sumstats_liftover extra and a chain file",
    "harmonize.rsid_to_chrpos": "needs an rsID reference; T6 miniature set",
}


def _cli_args(entry: dict[str, Any], kwargs: dict[str, Any]) -> list[str]:
    """Render keyword arguments as the op's CLI flags (from the manifest)."""
    by_name = {p["name"]: p for p in entry["params"]}
    args: list[str] = []
    for name, value in kwargs.items():
        p = by_name[name]
        flag = p["flag"]
        if p["type"] == "bool":
            args.append(flag if value else "--no-" + flag[2:])
        elif isinstance(value, (list, tuple)):
            args += [flag, *map(str, value)]
        elif isinstance(value, dict):
            args += [flag, json.dumps(value)]
        else:
            args += [flag, str(value)]
    return args


@pytest.fixture(scope="module")
def gsfs(tmp_path_factory) -> dict[str, Path]:
    from gwaslab.api.io import load

    d = tmp_path_factory.mktemp("parity")
    raw = load(str(RAW / "dirty_sumstats.tsv"), fmt="gwaslab", build="19", verbose=False)
    raw.to_gsf(str(d / "raw.gsf"), verbose=False)
    checked = load(str(RAW / "realistic_sumstats.tsv"), fmt="gwaslab", build="19", verbose=False)
    checked.basic_check(verbose=False)
    checked.to_gsf(str(d / "checked.gsf"), verbose=False)
    return {"raw": d / "raw.gsf", "checked": d / "checked.gsf"}


def _python(entry: dict[str, Any], gsf: Path, kwargs: dict[str, Any]) -> str:
    from gwaslab.sumstats.sumstats import load_gsf

    obj = load_gsf(str(gsf), verbose=False)
    method = entry["qualname"].split(".")[-1]
    result = getattr(obj, method)(**kwargs)
    if isinstance(result, tuple) and result and hasattr(result[0], "data"):
        result = result[0]
    return table_checksum(result if result is not None and hasattr(result, "data") else obj)


def _cli(entry: dict[str, Any], gsf: Path, kwargs: dict[str, Any], out: Path, capsys) -> str:
    from gwaslab.sumstats.sumstats import load_gsf
    from gwaslab_cli import v5

    group, name = entry["id"].split(".", 1)
    argv = [group, name.replace("_", "-"), "--in", str(gsf), "--out", str(out), "--quiet",
            *_cli_args(entry, kwargs)]
    capsys.readouterr()
    code = v5.main(argv)
    printed = capsys.readouterr().out.strip().splitlines()
    assert len(printed) == 1, printed
    result = json.loads(printed[0])
    assert code == 0 and result["status"] == "ok", result
    return table_checksum(load_gsf(str(out), verbose=False))


@pytest.mark.parametrize("case", sorted(CASES))
def test_api_and_cli_give_the_same_table(case, gsfs, tmp_path, capsys):
    op_id = case.split("[")[0]
    which, kwargs = CASES[case]
    entry = MANIFEST[op_id]
    assert _python(entry, gsfs[which], kwargs) == _cli(entry, gsfs[which], kwargs, tmp_path / "out.gsf", capsys)


def test_every_sumstats_op_is_covered():
    ops = {i for i, o in MANIFEST.items() if o["input"] == "sumstats" and o["output"] == "sumstats"}
    covered = {c.split("[")[0] for c in CASES} | set(EXCLUDED)
    assert ops - covered == set(), "add these ops to CASES or EXCLUDED"
    assert covered - ops == set(), "these ops are gone or changed kind"
    assert not ({c.split("[")[0] for c in CASES} & set(EXCLUDED))
