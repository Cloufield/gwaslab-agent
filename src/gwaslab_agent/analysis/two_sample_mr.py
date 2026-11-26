"""Prepare aligned instruments and publish two-sample MR results."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory
from uuid import uuid4

import numpy as np
import pandas as pd

from gwaslab_agent.algorithm.core.two_sample_mr import (
    mr_egger,
    mr_ivw,
    mr_ivw_leave_one_out,
    mr_r2_from_bsen,
    mr_ratio_estimate,
    mr_r2_from_pn,
    mr_steiger,
    mr_wald_ratios,
)
from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.common.paths import _sanitize_path_component
from gwaslab_agent.io.files import publish_new_files
from gwaslab_agent.io.formats.tabular import write_delimited
from gwaslab_agent.io.table import _read_table_with_ids
from gwaslab_agent.ops.h2 import get_per_snp_r2

DEFAULT_METHODS = (
    "mr_ivw", "mr_simple_mode", "mr_weighted_median", "mr_egger_regression", "mr_ivw_mre", "mr_weighted_mode",
)
_METHOD_LABELS = dict(zip((*DEFAULT_METHODS, "mr_wald_ratio"), (
    "Inverse variance weighted", "Simple mode", "Weighted median", "MR Egger",
    "Inverse variance weighted (multiplicative random effects)", "Weighted mode", "Wald ratio",
), strict=True))
_FIRST = ("id.exposure", "id.outcome", "outcome", "exposure")
_PER_SNP = ("exposure", "outcome", "id.exposure", "id.outcome", "samplesize", "SNP", "b", "se", "p")
MR_TABLE_COLUMNS = {
    "mr": (*_FIRST, "method", "nsnp", "b", "se", "pval"),
    "heterogeneity": (*_FIRST, "method", "Q", "Q_df", "Q_pval"),
    "pleiotropy": (*_FIRST, "egger_intercept", "se", "pval"),
    "singlesnp": _PER_SNP,
    "leaveoneout": _PER_SNP,
    "directionality": (
        "id.exposure", "id.outcome", "exposure", "outcome", "snp_r2.exposure", "snp_r2.outcome",
        "correct_causal_direction", "steiger_pval",
    ),
}


@dataclass(frozen=True)
class MRTrait:
    name: str
    n: int | None
    binary: bool
    cases: int | None
    controls: int | None
    prevalence: float | None

    @property
    def has_liability_metadata(self) -> bool:
        return (self.cases is not None and self.cases > 0 and self.controls is not None
                and self.controls > 0 and self.prevalence is not None and 0 < self.prevalence < 1)


def _prepare_mr(
    data: pd.DataFrame, *, instruments: Path | pd.DataFrame | None, exposure: MRTrait, outcome: MRTrait,
    f_check: float, log: Log,
) -> tuple[pd.DataFrame, dict[str, int]]:
    required = ["BETA_1", "SE_1", "BETA_2", "SE_2", "EAF_1"]
    if exposure.n is None and (not exposure.binary or not exposure.has_liability_metadata):
        required.append("N_1")
    missing = [col for col in required if col not in data]
    if missing:
        raise InputError(f"Two-sample MR needs {', '.join(missing)}", hint_op="qc.fill_data")
    counts = {"input": len(data)}
    if instruments is not None:
        table = instruments if isinstance(instruments, pd.DataFrame) else _read_table_with_ids(instruments, "SNPID")
        if "SNPID" not in table:
            raise InputError("The MR instrument table needs a SNPID column")
        ids = table["SNPID"].astype("string").dropna()
        data = data.loc[data["SNPID"].astype("string").isin(ids[ids.ne("")])]
    counts["candidates"] = len(data)

    cols = ["SNPID", "EA", "NEA"]
    pair = data[cols].copy()
    for i, trait in enumerate((exposure, outcome), start=1):
        for col in ("BETA", "SE", "EAF", "N", "P"):
            key = f"{col}_{i}"
            pair[key] = pd.to_numeric(data[key], errors="coerce").astype(float) if key in data else np.nan
        if trait.n is not None:
            pair[f"N_{i}"] = float(trait.n)
        elif trait.binary and trait.cases and trait.controls:
            pair[f"N_{i}"] = pair[f"N_{i}"].fillna(trait.cases + trait.controls)
        pair[f"N_{i}"] = pair[f"N_{i}"].where(np.isfinite(pair[f"N_{i}"]) & (pair[f"N_{i}"] > 2))
        eaf = pair[f"EAF_{i}"]
        pair[f"EAF_{i}"] = eaf.where((0 < eaf) & (eaf < 1))

    pair["SNPID"] = pair["SNPID"].astype("string").str.replace(r"\s+", "", regex=True).str.lower()
    valid = pair["SNPID"].notna() & pair["SNPID"].ne("")
    for col in cols[1:]:
        pair[col] = pair[col].astype("string").str.upper()
        valid &= pair[col].str.fullmatch("[ACGT]+|[DI]", na=False)
    valid &= (pair["EA"] != pair["NEA"]) & (pair["BETA_1"] != 0)
    for col in ("BETA_1", "BETA_2", "SE_1", "SE_2"):
        valid &= np.isfinite(pair[col])
    valid &= (pair["SE_1"] > 0) & (pair["SE_2"] > 0)
    counts["invalid"] = len(pair) - int(valid.sum())
    log.write(f" -Excluded {counts['invalid']:,} unpaired or invalid instruments")
    pair = pair.loc[valid]

    strength = _trait_r2(pair, study=1, trait=exposure, log=log)
    keep = np.isfinite(strength["F"]) & (strength["F"] > f_check) & strength["SNPR2"].between(0, 1, inclusive="left")
    counts["weak_or_unavailable"] = len(pair) - int(keep.sum())
    log.write(f" -Excluded {counts['weak_or_unavailable']:,} instruments without F > {f_check}")
    pair = pair.assign(F=strength["F"].to_numpy()).loc[keep]
    unique = pair.drop_duplicates("SNPID")
    counts["duplicate"] = len(pair) - len(unique)
    if counts["duplicate"]:
        log.warning(f" -Retained the first eligible row for {counts['duplicate']:,} duplicate SNP IDs")
    return unique.sort_values("SNPID", kind="stable").reset_index(drop=True), counts


def _trait_r2(pair: pd.DataFrame, *, study: int, trait: MRTrait, log: Log) -> pd.DataFrame:
    frame = pair[[f"{col}_{study}" for col in ("BETA", "EAF", "N")]].set_axis(["BETA", "EAF", "N"], axis=1)
    with log.muted(), np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        return get_per_snp_r2(frame, mode="b" if trait.binary else "q", n_case=trait.cases,
                              n_control=trait.controls, prevalence=trait.prevalence, log=log)


def _steiger_r2(pair: pd.DataFrame, *, study: int, trait: MRTrait, log: Log) -> np.ndarray:
    if trait.binary:
        if not trait.has_liability_metadata:
            return np.full(len(pair), np.nan)
        return _trait_r2(pair, study=study, trait=trait, log=log)["SNPR2"].to_numpy()
    columns = [f"{col}_{study}" for col in ("BETA", "SE", "N", "P")]
    beta, se, n, p = pair[columns].to_numpy(dtype=float, na_value=np.nan).T
    r2 = mr_r2_from_bsen(beta, se, n)
    fallback = ~np.isfinite(r2) & (0 < p) & (p <= 1) & np.isfinite(n) & (n > 2)
    if fallback.any():
        r2[fallback] = mr_r2_from_pn(p[fallback], n[fallback])
        log.write(f" -Steiger {trait.name}: estimated R² from P and N for {int(fallback.sum()):,} of {len(pair):,} SNPs")
    return r2


def _mr_directionality(pair: pd.DataFrame, *, exposure: MRTrait, outcome: MRTrait, log: Log) -> pd.DataFrame:
    r2_x = _steiger_r2(pair, study=1, trait=exposure, log=log)
    r2_y = _steiger_r2(pair, study=2, trait=outcome, log=log)
    x, y, forward, p = mr_steiger(r2_x, r2_y, pair["N_1"].to_numpy(), pair["N_2"].to_numpy())
    if not np.isfinite(p):
        log.warning(" -Steiger P is unavailable; check sample sizes, binary trait parameters, and aggregate R²")
    elif p == 0 and (x == 1 or y == 1):
        log.write(" -Steiger P is 0 at the Fisher z limit because one aggregate R² is 1")
    direction = str(forward).upper() if forward is not None else None
    row = (exposure.name, outcome.name, exposure.name, outcome.name, x, y, direction, p)
    return pd.DataFrame([row], columns=MR_TABLE_COLUMNS["directionality"])


def _python_mr_tables(
    pair: pd.DataFrame, *, exposure: MRTrait, outcome: MRTrait, methods: list[str], seed: int | None,
) -> dict[str, pd.DataFrame]:
    x, y, sx, sy = pair[["BETA_1", "BETA_2", "SE_1", "SE_2"]].to_numpy().T
    ivw, egger = mr_ivw(x, y, sy), mr_egger(x, y, sy)
    fits = {"mr_ivw": ivw, "mr_egger_regression": egger}
    per_snp = mr_wald_ratios(x, y, sy)
    rng = np.random.default_rng(seed)
    rows = []
    for method in methods:
        if method == "mr_wald_ratio":
            if len(x) == 1:
                rows.append((_METHOD_LABELS[method], 1, *(values[0] for values in per_snp)))
            continue
        if method not in fits:
            fits[method] = mr_ivw(x, y, sy, mre=True) if method == "mr_ivw_mre" else (
                mr_ratio_estimate(x, y, sx, sy, method, rng))
        fit = fits[method]
        if not np.isnan(fit.beta):
            rows.append((_METHOD_LABELS[method], len(x), fit.beta, fit.se, fit.p))

    heterogeneity = [(_METHOD_LABELS[m], f.q, f.q_df, f.q_p)
                     for m, f in (("mr_egger_regression", egger), ("mr_ivw", ivw)) if np.isfinite(f.q)]
    pleiotropy = [(egger.intercept, egger.intercept_se, egger.intercept_p)] if len(x) >= 2 else []
    ids = {
        "id.exposure": exposure.name, "id.outcome": outcome.name,
        "outcome": outcome.name, "exposure": exposure.name,
    }
    samplesize = pair["N_2"].iloc[0]
    labels = pair["SNPID"].tolist()
    single_rows = list(zip(labels, *per_snp, strict=True))
    single_rows.extend([(f"All - {_METHOD_LABELS[method]}", fit.beta, fit.se, fit.p)
                        for method, fit in (("mr_ivw", ivw), ("mr_egger_regression", egger))])
    loo = list(zip(labels, *mr_ivw_leave_one_out(x, y, sy, ivw.beta), strict=True)) if len(x) > 2 else []
    loo.append(("All", ivw.beta, ivw.se, ivw.p))

    values = {"mr": rows, "heterogeneity": heterogeneity, "pleiotropy": pleiotropy,
              "singlesnp": single_rows, "leaveoneout": loo}
    tables = {}
    for key, data in values.items():
        columns = MR_TABLE_COLUMNS[key]
        value_columns = [col for col in columns if col not in ids and col != "samplesize"]
        table = pd.DataFrame(data, columns=value_columns).assign(**ids, samplesize=samplesize)
        tables[key] = table[list(columns)]
    return tables


def run_mr_workflow(
    data: pd.DataFrame, *, instruments: Path | pd.DataFrame | None, f_check: float, exposure: MRTrait, outcome: MRTrait,
    methods: list[str] | None, backend: str, r: str, out: Path | None, log: Log,
    seed: int | None = None, report_metadata: tuple[dict, dict] | None = None,
) -> dict[str, Path]:
    """Run the selected backend on the same prepared instrument set.

    With ``methods=None`` the default methods run; when one instrument remains, the Wald ratio
    runs instead (as TwoSampleMR's default method list does).
    """
    if backend not in ("python", "R"):
        raise UsageError("MR backend must be 'python' or 'R'")
    if seed is not None:
        if backend != "python":
            raise UsageError("seed is available for the Python MR backend")
        if isinstance(seed, bool) or not isinstance(seed, (int, np.integer)) or seed < 0:
            raise UsageError("MR seed must be a nonnegative integer")
    if not np.isfinite(f_check):
        raise UsageError("f_check must be finite")
    default_methods = methods is None
    methods = list(DEFAULT_METHODS) if methods is None else methods
    if not methods:
        raise UsageError("methods must contain at least one MR method")
    if backend == "python":
        unknown = [m for m in methods if m not in _METHOD_LABELS]
        if unknown:
            raise UsageError(f"Python MR does not support {', '.join(unknown)}; use backend='R' for these methods")
    if exposure.binary and not exposure.has_liability_metadata:
        raise UsageError("Binary exposure F filtering requires positive case/control counts and 0 < prevalence < 1")

    pair, counts = _prepare_mr(data, instruments=instruments, exposure=exposure, outcome=outcome,
                               f_check=f_check, log=log)
    if pair.empty:
        log.write(" -No usable instruments remain for two-sample MR")
        return {}
    if default_methods and len(pair) == 1:
        # TwoSampleMR's default method list reduces to the Wald ratio for a single instrument
        methods = ["mr_wald_ratio"]
        log.write(" -One instrument: using the Wald ratio (b = beta_Y / beta_X, se = se_Y / |beta_X|)")
    log.write(f" -Running two-sample MR with {len(pair):,} instruments ({backend} backend)")
    directionality = _mr_directionality(pair, exposure=exposure, outcome=outcome, log=log)
    root = Path.cwd() if out is None else Path(out).expanduser().resolve()
    root.mkdir(parents=True, exist_ok=True)
    stem = "_".join(_sanitize_path_component(name).encode()[:96].decode(errors="ignore")
                    for name in (exposure.name, outcome.name))
    prefix = f"{stem}_{uuid4().hex}"
    paths = {key: root / f"{prefix}.{key}" for key in MR_TABLE_COLUMNS}
    if report_metadata is not None:
        paths.update({key: root / f"{prefix}.{key}.tsv" for key in ("strobe_mr", "strobe_mr_instruments")})
    with TemporaryDirectory(prefix=".mr-", dir=root) as tmp:
        staging = {key: Path(tmp) / path.name for key, path in paths.items()}
        direction_path = staging["directionality"]
        r_versions = {}
        if backend == "R":
            from gwaslab_agent.analysis.r.twosample_mr import _run_two_sample_mr_r

            r_paths = {key: staging[key] for key in MR_TABLE_COLUMNS if key != "directionality"}
            r_versions = _run_two_sample_mr_r(
                pair, exposure=exposure.name, outcome=outcome.name, methods=methods, r=r, paths=r_paths,
                columns=MR_TABLE_COLUMNS, log=log, report_versions=report_metadata is not None,
            )
        else:
            tables = _python_mr_tables(pair, exposure=exposure, outcome=outcome, methods=methods, seed=seed)
            for key, table in tables.items():
                write_delimited(table, staging[key], index=False, sep=",", na_rep="NA")
        write_delimited(directionality, direction_path, index=False, sep=",", na_rep="NA")
        if report_metadata is not None:
            from gwaslab_agent.analysis.mr_reporting import strobe_mr_tables

            reports = strobe_mr_tables(
                pair, staging, traits=(exposure, outcome), metadata=report_metadata, counts=counts,
                instruments=instruments, f_check=f_check, methods=methods, backend=backend, r_versions=r_versions,
                seed=seed,
            )
            for key, table in reports.items():
                write_delimited(table, staging[key], index=False, sep="\t", na_rep="" if key == "strobe_mr" else "NA")
        publish_new_files((staging[key], target) for key, target in paths.items())
    return paths
