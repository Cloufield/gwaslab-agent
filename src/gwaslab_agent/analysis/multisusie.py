"""Validate per-study LD and run MultiSuSiE on each locus."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from gwaslab_agent.analysis.ld_validation import (
    iter_study_ld,
    order_ld_studies,
    read_ld_filelist,
)
from gwaslab_agent.common.errors import DependencyError, InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.common.process import run_process
from gwaslab_agent.io.table import read_table, write_table

_COORDINATES = ["CHR", "POS"]
_RESULT_COLUMNS = ["SNPID", "CHR", "POS", "PIP", "CREDIBLE_SET_INDEX", "CS_CATEGORY", "LOCUS", "GROUP", "STUDY"]
_INSTALL = ('pip install "MultiSuSiE @ git+https://github.com/jordanero/MultiSuSiE.git'
            '@a89e091d45297d983118438f116c3eb5bc1219ed"')


def _backend():
    try:
        from MultiSuSiE import multisusie_rss
    except ImportError as exc:
        raise DependencyError(f"The optional MultiSuSiE Python backend could not be imported: {exc}",
                              hint_command=_INSTALL) from exc
    return multisusie_rss


def _result_table(result, stats, locus, *, group):
    table = stats[["SNPID", *[key for key in _COORDINATES if key in stats]]].copy()
    table["PIP"] = result.pip
    table["CREDIBLE_SET_INDEX"] = 0
    table["CS_CATEGORY"] = None
    if result.sets is not None:
        for index, members in enumerate(result.sets[0], 1):
            if members is not None and len(members):
                table.iloc[members, table.columns.get_loc("CREDIBLE_SET_INDEX")] = index
    return table.assign(LOCUS=locus, GROUP=group, STUDY=group).reindex(columns=_RESULT_COLUMNS)


def _fit_locus(locus, rows, filelist, *, sizes, options, group, assume_aligned_ld, fillldna, log):
    variant_table = None
    matrices, effects, errors, population_sizes = [], [], [], []
    legacy = "assume" if assume_aligned_ld else "reject"
    for checked, beta, se, n in iter_study_ld(locus, rows, filelist, sizes=sizes, fillldna=fillldna, log=log,
                                             legacy=legacy, dtype=np.float32, fallback_missing_sizes=True):
        if variant_table is None:
            variant_table = checked.sumstats
        matrices.append(checked.matrix.astype(np.float32, copy=False))
        effects.append(beta)
        errors.append(se)
        population_sizes.append(n)
    try:
        with np.errstate(all="ignore"):
            result = _backend()(R_list=matrices, b_list=effects, s_list=errors, population_sizes=population_sizes,
                                varY_list=[1.0] * len(matrices), variant_ids=variant_table["SNPID"].tolist(), **options)
    except ValueError as exc:
        raise InputError(f"Locus {locus}: {exc}") from exc
    log.write(f" -Fitted locus {locus} with {len(variant_table)} variants")
    return _result_table(result, variant_table, locus, group=group)


def _run_filelist(*, filelist, study_names, population_sizes, rho, group_name, assume_aligned_ld, fillldna, log, **options):
    """Read the file list and validate each study before passing arrays to the solver."""
    files = read_ld_filelist(filelist)
    count = len(study_names)
    if population_sizes is not None and len(population_sizes) != count:
        raise InputError(f"Expected {count} sample sizes, one per input study")
    rho_matrix = np.full((count, count), rho, dtype=np.float32)
    np.fill_diagonal(rho_matrix, 1)
    options.update(rho=rho_matrix, verbose=False)
    results = []
    for locus, rows in files.groupby("LOCUS", sort=False):
        rows = order_ld_studies(locus, rows, study_names, allow_study_labels=assume_aligned_ld)
        results.append(_fit_locus(locus, rows, filelist, sizes=population_sizes, options=options,
                                  group=group_name, assume_aligned_ld=assume_aligned_ld, fillldna=fillldna, log=log))
    return pd.concat(results, ignore_index=True) if results else pd.DataFrame(columns=_RESULT_COLUMNS)


def _run_worker(params, log):
    """Isolate solver messages when stdout belongs to the caller's result protocol."""
    with TemporaryDirectory(prefix="gwaslab-multisusie-") as directory:
        job, result, error = [Path(directory) / name for name in ("job.json", "result.parquet", "error.json")]
        job.write_text(json.dumps(params), encoding="utf-8")
        process = run_process([sys.executable, "-m", __name__, str(job), str(result), str(error)], check=True)
        if process.output.strip():
            log.write(process.output.rstrip())
        if error.exists():
            info = json.loads(error.read_text(encoding="utf-8"))
            error_type = DependencyError if info["type"] == "DependencyError" else InputError
            raise error_type(info["message"], hint_command=info.get("hint", {}).get("command"))
        return read_table(result)


def _run_multisusie_rss(*, filelist, study_names, population_sizes, rho, reference_data, group_name,
                       assume_aligned_ld=False, fillldna=False, log, **options):
    params = dict(filelist=str(filelist), study_names=study_names, population_sizes=population_sizes, rho=rho,
                  group_name=group_name, assume_aligned_ld=assume_aligned_ld, fillldna=fillldna, **options)
    if log.stream is sys.stdout:
        table = _run_filelist(**params, log=log)
    else:
        table = _run_worker(params, log)
    for key in _COORDINATES:
        if key in reference_data and table[key].isna().any():
            lookup = reference_data.drop_duplicates("SNPID").set_index("SNPID")[key]
            table[key] = table[key].fillna(table["SNPID"].map(lookup))
    return table


def _worker_main(job, result, error):
    params = json.loads(Path(job).read_text(encoding="utf-8"))
    try:
        write_table(_run_filelist(**params, log=Log()), result)
    except (DependencyError, InputError) as exc:
        Path(error).write_text(json.dumps(exc.to_dict()), encoding="utf-8")


if __name__ == "__main__":
    _worker_main(*sys.argv[1:])
