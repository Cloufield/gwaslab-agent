"""L4 QC report checks: a pass/warn/fail list and the machine-readable report record.

The checks read the table after this run's QC and reuse the existing calculations (lambda GC
from ``ops.gc.get_gc``, the P vs BETA/SE comparison of ``check_data_consistency``); nothing
here changes the data. ``gwaslab_agent.sumstats.report`` calls them; ``viz.report`` renders them.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pandas as pd

from gwaslab_agent.common.log import Log

PASS, WARN, FAIL, SKIP, INFO = "pass", "warn", "fail", "skip", "info"
_ORDER = {PASS: 0, WARN: 1, FAIL: 2}

#: Thresholds of the checks, recorded in report.json with the results.
THRESHOLDS = {
    "removed_fraction_warn": 0.10,
    "lambda_gc_low": 0.9,
    "lambda_gc_high": 1.1,
    "lambda_gc_min_variants": 1000,
    "p_inconsistent_fraction_warn": 0.01,
}

_UNKNOWN_BUILDS = {"", "99", "unknown", "none", "nan"}


def _check(check_id: str, name: str, status: str, value: Any, detail: str) -> dict[str, Any]:
    return {"id": check_id, "name": name, "status": status, "value": value, "detail": detail}


def _variants(n_after: int, n_before: int) -> dict[str, Any]:
    name = "Variants after QC"
    if n_after == 0:
        return _check("variants", name, FAIL, 0, f"No variant is left of {n_before:,}.")
    removed = max(n_before - n_after, 0)
    fraction = removed / n_before if n_before else 0.0
    detail = f"{n_after:,} of {n_before:,} kept; {removed:,} removed ({fraction:.2%})."
    if fraction > THRESHOLDS["removed_fraction_warn"]:
        return _check("variants", name, WARN, n_after,
                      detail + " More than 10% removed; read the log for the reasons.")
    return _check("variants", name, PASS, n_after, detail)


def _columns(data: pd.DataFrame) -> dict[str, Any]:
    cols = set(data.columns)
    missing = [c for c in ("CHR", "POS", "EA", "NEA") if c not in cols]
    has_stat = bool({"P", "MLOG10P", "Z", "CHISQ"} & cols)
    has_effect = bool({"BETA", "OR", "Z"} & cols)
    if missing or not has_stat:
        needs = missing + ([] if has_stat else ["P, MLOG10P, Z or CHISQ"])
        return _check("columns", "Required columns", FAIL, ", ".join(needs), "Missing: " + ", ".join(needs) + ".")
    gaps = ([] if has_effect else ["an effect (BETA, OR or Z)"]) + (["SE"] if "BETA" in cols and "SE" not in cols else [])
    if gaps:
        return _check("columns", "Required columns", WARN, ", ".join(gaps),
                      "Missing " + " and ".join(gaps) + "; effect-based analyses cannot run.")
    return _check("columns", "Required columns", PASS, "present",
                  "CHR, POS, EA, NEA, an association statistic and an effect are present.")


def _lambda_gc(data: pd.DataFrame) -> dict[str, Any]:
    from gwaslab_agent.ops.gc import get_gc

    name = "Genomic inflation (lambda GC)"
    value = get_gc(data, log=Log(verbose=False)) if len(data) else float("nan")
    if value is None or not math.isfinite(value):
        return _check("lambda_gc", name, SKIP, None, "No P, Z, CHISQ or MLOG10P to compute it from.")
    value = float(value)
    if len(data) < THRESHOLDS["lambda_gc_min_variants"]:
        return _check("lambda_gc", name, INFO, value,
                      f"From only {len(data):,} variants; not judged below 1,000 (a genome-wide scan is needed).")
    low, high = THRESHOLDS["lambda_gc_low"], THRESHOLDS["lambda_gc_high"]
    if value > high:
        return _check("lambda_gc", name, WARN, value,
                      f"Above {high}. A large polygenic study can exceed it without confounding; "
                      "the LD score regression intercept separates the two.")
    if value < low:
        return _check("lambda_gc", name, WARN, value,
                      f"Below {low}: over-corrected statistics, or a column that is not a P value.")
    return _check("lambda_gc", name, PASS, value, f"Within {low}–{high}.")


def _p_consistency(data: pd.DataFrame) -> dict[str, Any]:
    from gwaslab_agent.qc.sanity_check import count_p_betase_inconsistent

    name = "P vs BETA/SE"
    compared, bad = count_p_betase_inconsistent(data)
    if compared == 0:
        return _check("p_consistency", name, SKIP, None, "Needs P, BETA and SE.")
    fraction = bad / compared
    detail = f"{bad:,} of {compared:,} variants ({fraction:.2%}) differ beyond the 0.1% tolerance."
    if fraction > THRESHOLDS["p_inconsistent_fraction_warn"]:
        return _check("p_consistency", name, WARN, fraction,
                      detail + " Many differences suggest a wrong P, BETA or SE column, or P from another test.")
    return _check("p_consistency", name, PASS, fraction, detail + " Small differences are usually rounding.")


def _sample_size(data: pd.DataFrame) -> dict[str, Any]:
    name = "Sample size (N)"
    if "N" in data.columns:
        n = pd.to_numeric(data["N"], errors="coerce").dropna()
        if len(n):
            low, high = int(n.min()), int(n.max())
            shown = f"{high:,}" if low == high else f"{low:,}–{high:,}"
            return _check("sample_size", name, PASS, shown, f"N ranges {shown}.")
    if {"N_CASE", "N_CONTROL"} <= set(data.columns):
        return _check("sample_size", name, PASS, "cases/controls", "N_CASE and N_CONTROL are present.")
    return _check("sample_size", name, WARN, None,
                  "No N column; LD score regression, MR and Z-based conversions need it.")


def _eaf(data: pd.DataFrame) -> dict[str, Any]:
    name = "Effect allele frequency"
    if "EAF" not in data.columns:
        return _check("eaf", name, WARN, None, "No EAF column; MAF filters and frequency checks cannot run.")
    present = int(pd.to_numeric(data["EAF"], errors="coerce").notna().sum())
    fraction = present / len(data) if len(data) else 0.0
    return _check("eaf", name, PASS if fraction > 0 else WARN, fraction,
                  f"EAF present for {present:,} variants ({fraction:.2%}).")


def _build(meta: dict[str, Any]) -> dict[str, Any]:
    build = str(meta.get("gwaslab", {}).get("genome_build", "99"))
    if build.strip().lower() in _UNKNOWN_BUILDS:
        return _check("build", "Genome build", WARN, None,
                      "Unknown; pass build= when loading. Liftover, gene annotation and LD references need it.")
    return _check("build", "Genome build", PASS, build, f"Build {build}.")


def _duplicates(data: pd.DataFrame) -> dict[str, Any]:
    name = "Duplicate variants"
    subset = [c for c in ("CHR", "POS", "EA", "NEA") if c in data.columns]
    if len(subset) < 4:
        subset = ["SNPID"] if "SNPID" in data.columns else []
    if not subset:
        return _check("duplicates", name, SKIP, None, "Needs CHR, POS, EA and NEA, or SNPID.")
    n_dup = int(data.duplicated(subset=subset, keep="first").sum())
    if n_dup:
        return _check("duplicates", name, WARN, n_dup,
                      f"{n_dup:,} rows repeat {', '.join(subset)}; basic_check(remove_dup=True) removes them.")
    return _check("duplicates", name, PASS, 0, f"No two rows share {', '.join(subset)}.")


def _regional(n_leads: int, n_failed: int) -> dict[str, Any]:
    name = "Regional plots"
    if n_leads == 0:
        return _check("regional_plots", name, SKIP, None, "No lead variants.")
    if n_failed:
        return _check("regional_plots", name, WARN, n_failed,
                      f"{n_failed:,} of {n_leads:,} failed; see the regional plot error table.")
    return _check("regional_plots", name, PASS, 0, f"All {n_leads:,} drawn.")


def qc_checks(data: pd.DataFrame, meta: dict[str, Any], *, n_before: int, n_leads: int,
              n_regional_failed: int) -> list[dict[str, Any]]:
    """Checks of a QC report run, each ``{id, name, status, value, detail}``.

    Parameters
    ----------
    data : pd.DataFrame
        Summary statistics after this run's QC.
    meta : dict
        The study's metadata (for the genome build).
    n_before : int
        Rows before QC.
    n_leads : int
        Lead variants found.
    n_regional_failed : int
        Regional plots that failed.

    Returns
    -------
    list of dict
        ``status`` is ``pass``, ``warn``, ``fail``, ``skip`` (not checked) or ``info``.
    """
    return [
        _variants(len(data), n_before),
        _columns(data),
        _build(meta),
        _sample_size(data),
        _eaf(data),
        _duplicates(data),
        _lambda_gc(data),
        _p_consistency(data),
        _regional(n_leads, n_regional_failed),
    ]


def verdict(checks: list[dict[str, Any]]) -> str:
    """``fail`` if a check failed, else ``warn`` if one warned, else ``pass``."""
    worst = max((_ORDER[c["status"]] for c in checks if c["status"] in _ORDER), default=0)
    return {v: k for k, v in _ORDER.items()}[worst]


def _json_value(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(k): _json_value(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_value(v) for v in value]
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    if pd.isna(value):
        return None
    return str(value)


_LEAD_COLUMNS = ["SNPID", "rsID", "CHR", "POS", "EA", "NEA", "EAF", "BETA", "SE", "P", "MLOG10P", "N"]


def report_record(*, title: str, generated: str, version: str, checks: list[dict[str, Any]],
                  n_before: int, n_after: int, lead_variants: pd.DataFrame | None,
                  steps: list[str], harmonized: bool, files: dict[str, Any]) -> dict[str, Any]:
    """The JSON record written next to the report: checks, verdict, counts, leads and files."""
    leads = lead_variants if lead_variants is not None else pd.DataFrame()
    columns = [c for c in _LEAD_COLUMNS if c in leads.columns]
    min_p = None
    if "P" in leads.columns and len(leads):
        min_p = pd.to_numeric(leads["P"], errors="coerce").min()
    return _json_value({
        "title": title,
        "generated": generated,
        "gwaslab_agent_version": version,
        "verdict": verdict(checks),
        "checks": checks,
        "thresholds": THRESHOLDS,
        "n_variants_before_qc": n_before,
        "n_variants": n_after,
        "n_leads": len(leads),
        "min_p": min_p,
        "steps": steps,
        "harmonized": harmonized,
        "leads": leads[columns].to_dict(orient="records") if columns else [],
        "files": {k: str(v) for k, v in files.items()},
    })
