"""Ops with representative arguments, shared by the cross-op contract tests (ARCHITECTURE.md §5.7).

Every sumstats -> sumstats op in the manifest is in ``CASES`` (``op_id`` or ``op_id[variant]``)
or in ``EXCLUDED`` with the reason; ``test/contract/test_api_cli_parity.py`` enforces it.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

RAW = Path(__file__).resolve().parents[1] / "raw"


def op_id(case: str) -> str:
    return case.split("[")[0]


def build_inputs(directory: Path) -> dict[str, Path]:
    """The two GSF inputs the cases name: ``raw`` and ``checked``."""
    from gwaslab_agent.api.io import load

    raw = load(str(RAW / "dirty_sumstats.tsv"), fmt="gwaslab", build="19", verbose=False)
    raw.save(fmt="gsf", out=str(directory / "raw.gsf"), verbose=False)
    checked = load(str(RAW / "realistic_sumstats.tsv"), fmt="gwaslab", build="19", verbose=False)
    checked.basic_check(verbose=False)
    checked.save(fmt="gsf", out=str(directory / "checked.gsf"), verbose=False)
    return {"raw": directory / "raw.gsf", "checked": directory / "checked.gsf"}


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
    "harmonize.liftover": ("checked", {"from_build": "19", "to_build": "38"}),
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
    "harmonize.rsid_to_chrpos": "needs an rsID reference; T6 miniature set",
}
