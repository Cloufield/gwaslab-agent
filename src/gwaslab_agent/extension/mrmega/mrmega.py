"""Native MR-MEGA adapter for aligned GWASLab study tables."""

from __future__ import annotations

import re
from collections.abc import Iterator
from numbers import Real
from typing import Any, Optional

import numpy as np
import pandas as pd

from gwaslab_agent.algorithm.heterogeneity.mrmega import (
    ancestry_axes,
    chi_square_p,
    genomic_control_lambda,
    weighted_regression,
)
from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.common.log import Log


_VARIANT_BLOCK = 8192
_IDENTIFIERS = ("SNPID", "CHR", "POS", "EA", "NEA")
_STUDY_FIELD = re.compile(r"(?:BETA|SE|EAF)_([1-9][0-9]*)")
_TESTS = ("association", "ancestry_het", "residual_het")


def _study_numbers(data: pd.DataFrame) -> list[int]:
    studies = sorted({int(match[1]) for col in data if (match := _STUDY_FIELD.fullmatch(str(col)))})
    required = ["CHR", "POS", *(f"{field}_{i}" for i in studies for field in ("BETA", "SE", "EAF"))]
    missing = [column for column in required if column not in data]
    if missing:
        raise UsageError(f"MR-MEGA needs these columns: {', '.join(missing)}")
    if not studies:
        raise UsageError("MR-MEGA needs study columns BETA_i, SE_i and EAF_i")
    return studies


def _numeric_column(data: pd.DataFrame, column: str, order: np.ndarray) -> np.ndarray:
    try:
        values = data[column].to_numpy(dtype=np.float64, na_value=np.nan)
    except (TypeError, ValueError) as exc:
        raise UsageError(f"MR-MEGA needs numeric values in {column}") from exc
    return values[order]


def _read_studies(data: pd.DataFrame, order: np.ndarray, studies: list[int],
                  use_gc: bool, log: Log) -> tuple[np.ndarray, ...]:
    shape = (len(data), len(studies))
    beta = np.empty(shape, dtype=np.float32, order="F")
    se = np.empty_like(beta)
    eaf = np.empty_like(beta)
    valid = np.empty(shape, dtype=bool, order="F")
    total_n = np.zeros(len(data))
    weighted_eaf = np.zeros(len(data))

    for j, study in enumerate(studies):
        raw_beta = _numeric_column(data, f"BETA_{study}", order)
        raw_se = _numeric_column(data, f"SE_{study}", order)
        raw_eaf = _numeric_column(data, f"EAF_{study}", order)
        valid_eaf = (raw_eaf >= 0) & (raw_eaf <= 1)
        raw_eaf[~valid_eaf] = np.nan
        with np.errstate(over="ignore", invalid="ignore"):
            beta[:, j] = raw_beta
            se[:, j] = raw_se
            eaf[:, j] = raw_eaf
        observed = valid_eaf & np.isfinite(beta[:, j]) & np.isfinite(se[:, j]) & (se[:, j] > 0)
        if use_gc:
            with np.errstate(over="ignore"):
                scale = genomic_control_lambda((raw_beta[observed] / raw_se[observed]) ** 2)
                if np.isnan(scale):
                    log.warning(f"MR-MEGA input GC is undefined for study {study}; using lambda=1.")
                elif scale > 1:
                    se[:, j] = se[:, j].astype(np.float64) * np.sqrt(scale)
            observed &= np.isfinite(se[:, j])
        valid[:, j] = observed

        n_column = f"N_{study}"
        if n_column in data:
            n = _numeric_column(data, n_column, order)
            contributes = observed & np.isfinite(n) & (n > 0)
            total_n[contributes] += n[contributes]
            weighted_eaf[contributes] += eaf[contributes, j] * n[contributes]

    mean_eaf = np.full(len(data), np.nan)
    np.divide(weighted_eaf, total_n, out=mean_eaf, where=total_n > 0)
    return beta, se, eaf, valid, total_n.astype(np.int64), mean_eaf


def _marker_rows(data: pd.DataFrame, order: np.ndarray, eaf: np.ndarray, valid: np.ndarray,
                 min_maf: float, selected_marker_snpids: Optional[list], log: Log) -> np.ndarray:
    if selected_marker_snpids is not None and len(selected_marker_snpids):
        if "SNPID" not in data:
            raise UsageError("MR-MEGA needs SNPID for selected_marker_snpids")
        requested = data["SNPID"].isin(selected_marker_snpids).to_numpy()[order]
        rows = np.flatnonzero(requested)
        frequencies = eaf[rows]
        rows = rows[((frequencies >= 0) & (frequencies <= 1)).all(axis=1)]
        if len(rows):
            return rows
        log.warning("MR-MEGA found no requested markers with complete EAF; using automatic selection.")

    chromosome = _numeric_column(data, "CHR", order)
    position = _numeric_column(data, "POS", order)
    # v0.2 reads stored (float32) frequencies and compares them to double cutoffs.
    lower = eaf.min(axis=1).astype(np.float64)
    upper = eaf.max(axis=1).astype(np.float64)
    eligible = (valid.all(axis=1) & (lower >= min_maf) & (upper <= 1 - min_maf)
                & (chromosome >= 1) & (chromosome <= 23)
                & (position > 0) & (position < 299_000_000))
    candidates = np.flatnonzero(eligible)
    if not len(candidates):
        return candidates

    bins = chromosome[candidates].astype(np.int64) * 299 + position[candidates].astype(np.int64) // 1_000_000
    # All eligible rows occur in study 1. Their discovery order is its sorted row order.
    # v0.2 retains the last record per bin and also uses index zero as its empty sentinel.
    last_in_bin = np.r_[bins[1:] != bins[:-1], True]
    representatives = candidates[last_in_bin]
    first_discovered = np.argmax(valid[:, 0])
    selected = representatives[representatives != first_discovered]
    if not len(selected):
        log.warning("MR-MEGA retained the sole ancestry marker at the first record.")
        return representatives
    return selected


def _init_results(beta: np.ndarray, valid: np.ndarray, n: np.ndarray, eaf: np.ndarray,
                  num_pcs: int) -> dict[str, np.ndarray]:
    rows, studies = beta.shape
    results = {f"{field}_{i}": np.full(rows, np.nan)
               for i in range(num_pcs + 1) for field in ("beta", "se")}
    for test in _TESTS:
        for field in ("chisq", "ndf", "P-value"):
            results[f"{field}_{test}"] = np.full(rows, np.nan)
    results["lnBF"] = np.full(rows, np.nan)
    results["Comments"] = np.full(rows, "", dtype=object)
    results["Ncohort"] = valid.sum(axis=1)
    results["Nsample"] = n
    results["EAF"] = eaf
    results["Effects"] = np.empty(rows, dtype=object)
    for start in range(0, rows, _VARIANT_BLOCK):
        block = slice(start, start + _VARIANT_BLOCK)
        effects = np.select([~valid[block], beta[block] > 0, beta[block] < 0],
                            [b"?", b"+", b"-"], default=b"0")
        results["Effects"][block] = np.char.decode(effects.view(f"S{studies}").ravel(), "ascii")
    return results


def _study_groups(observed: np.ndarray) -> Iterator[tuple[np.ndarray, np.ndarray]]:
    """Yield row indices and contributing studies within one variant block."""
    if np.all(observed == observed[0]):
        yield np.arange(len(observed)), np.flatnonzero(observed[0])
        return
    masks = np.packbits(observed, axis=1)
    _, first, inverse, counts = np.unique(masks, axis=0, return_index=True,
                                          return_inverse=True, return_counts=True)
    sorted_rows = np.argsort(inverse.ravel(), kind="stable")
    for rows, representative in zip(np.split(sorted_rows, counts.cumsum()[:-1]), first):
        yield rows, np.flatnonzero(observed[representative])


def _fit_group(results: dict[str, np.ndarray], rows: np.ndarray, cohorts: np.ndarray,
               beta: np.ndarray, se: np.ndarray, design: np.ndarray) -> None:
    cells = np.ix_(rows, cohorts)
    try:
        fit = weighted_regression(beta[cells], se[cells], design[cohorts])
    except np.linalg.LinAlgError:
        if len(rows) == 1:
            results["Comments"][rows] = "NumericalFailure"
            return
        lo, hi = np.array_split(rows, 2)
        _fit_group(results, lo, cohorts, beta, se, design)
        _fit_group(results, hi, cohorts, beta, se, design)
        return

    results["Comments"][rows] = "collinear"
    fitted = rows[fit.rows]
    results["Comments"][fitted] = ""
    parameters = design.shape[1]
    for i in range(parameters):
        results[f"beta_{i}"][fitted] = fit.beta[:, i]
        results[f"se_{i}"][fitted] = fit.se[:, i]
    results["chisq_association"][fitted] = fit.association
    results["ndf_association"][fitted] = parameters
    results["chisq_ancestry_het"][fitted] = fit.ancestry
    results["ndf_ancestry_het"][fitted] = parameters - 1
    results["chisq_residual_het"][fitted] = fit.residual
    results["ndf_residual_het"][fitted] = len(cohorts) - parameters
    results["lnBF"][fitted] = (fit.association - parameters * np.log(len(cohorts))) / 2


def _finish_results(results: dict[str, np.ndarray], data: pd.DataFrame,
                    order: np.ndarray) -> pd.DataFrame:
    identifiers = {column: data[column].array.take(order) for column in _IDENTIFIERS if column in data}
    q = results["chisq_residual_het"]
    df = results["ndf_residual_het"]
    fraction = np.zeros(len(q))
    np.divide(q - df, q, out=fraction, where=q > 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        z = results["beta_0"] / results["se_0"]
    aliases = {
        "BETA": results["beta_0"].copy(),
        "SE": results["se_0"].copy(),
        "P": results["P-value_association"].copy(),
        "Z": z,
        "Q_HET": q.copy(),
        "DOF": df.copy(),
        "P_HET": results["P-value_residual_het"].copy(),
        "I2_HET": np.maximum(0, fraction, out=fraction),
    }
    return pd.DataFrame({**results, **identifiers, **aliases}, copy=False)


def meta_regress_mrmega_python(
    sumstats_multi: Any,
    num_pcs: int = 2,
    use_genomic_control: bool = True,
    use_gco: bool = True,
    min_maf: float = 0.01,
    log: Optional[Log] = None,
    selected_marker_snpids: Optional[list] = None,
) -> Optional[pd.DataFrame]:
    """Fit MR-MEGA on a wide, allele-aligned table or an object holding it in ``.data``.

    Use BETA_i, SE_i and EAF_i for each study and optional N_i for sample
    annotations. The default bin selection and GC/GCO follow MR-MEGA v0.2.
    Explicit marker IDs with complete valid EAF can be supplied for the MDS.
    Each fit requires at least ``num_pcs + 3`` contributing studies. Variants
    below this limit are left unfitted at the requested number of axes.
    """
    if log is None:
        log = Log()
    data = sumstats_multi if isinstance(sumstats_multi, pd.DataFrame) else getattr(sumstats_multi, "data", None)
    if not isinstance(data, pd.DataFrame):
        raise UsageError("MR-MEGA expects a pandas DataFrame or a SumstatsMulti object")
    if not isinstance(num_pcs, (int, np.integer)) or num_pcs < 0:
        raise UsageError("MR-MEGA num_pcs must be a non-negative integer")
    if not isinstance(min_maf, Real) or not 0 <= min_maf < 0.5:
        raise UsageError("MR-MEGA min_maf must be in [0, 0.5)")

    studies = _study_numbers(data)
    min_studies = num_pcs + 3
    if len(studies) < min_studies:
        log.warning(f"MR-MEGA with {num_pcs} PCs requires at least {min_studies} contributing studies "
                    f"per variant. Received {len(studies)} studies.")
    log.write(f"Running native MR-MEGA with {len(studies)} studies and {num_pcs} ancestry axes.")

    coordinates = data[["CHR", "POS"]].reset_index(drop=True)
    order = coordinates.sort_values(["CHR", "POS"], kind="stable").index.to_numpy()
    beta, se, eaf, valid, total_n, mean_eaf = _read_studies(data, order, studies, use_genomic_control, log)
    results = _init_results(beta, valid, total_n, mean_eaf, num_pcs)
    counts = results["Ncohort"]
    eligible = counts >= min_studies
    results["Comments"][~eligible] = "SmallCohortCount"
    results["Comments"][counts == 0] = "NoValidStudies"
    design = np.ones((len(studies), num_pcs + 1))
    if num_pcs and eligible.any():
        markers = _marker_rows(data, order, eaf, valid, min_maf, selected_marker_snpids, log)
        if len(markers):
            log.write(f"MR-MEGA selected {len(markers)} markers for ancestry axes.")
            design[:, 1:] = ancestry_axes(eaf[markers], num_pcs)
        else:
            log.warning("MR-MEGA found no eligible ancestry markers.")
            results["Comments"][eligible] = "NoAncestryMarkers"
            eligible.fill(False)

    if eligible.any():
        for start in range(0, len(data), _VARIANT_BLOCK):
            active = np.flatnonzero(eligible[start:start + _VARIANT_BLOCK]) + start
            if not len(active):
                continue
            for rows, cohorts in _study_groups(valid[active]):
                _fit_group(results, active[rows], cohorts, beta, se, design)

    association = results["chisq_association"]
    if use_gco:
        fitted = np.isfinite(association)
        scale = genomic_control_lambda(association[fitted], num_pcs + 1)
        if np.isnan(scale):
            log.warning("MR-MEGA output GC is undefined; using lambda=1.")
        else:
            association[fitted] /= scale
            log.write(f"MR-MEGA output GC lambda: {scale:.6g}")
    for test in _TESTS:
        results[f"P-value_{test}"] = chi_square_p(results[f"chisq_{test}"], results[f"ndf_{test}"])
    return _finish_results(results, data, order)


def meta_regress_mrmega(
    sumstats_multi: Any,
    num_pcs: int = 2,
    use_genomic_control: bool = True,
    use_gco: bool = True,
    min_maf: float = 0.01,
    log: Optional[Log] = None,
    selected_marker_snpids: Optional[list] = None,
) -> Optional[pd.DataFrame]:
    """Fit native MR-MEGA. See :func:`meta_regress_mrmega_python`."""
    return meta_regress_mrmega_python(sumstats_multi, num_pcs, use_genomic_control, use_gco,
                                      min_maf, log, selected_marker_snpids)
