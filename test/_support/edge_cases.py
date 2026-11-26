"""Named edge-case frames (ARCHITECTURE.md §5.7; the catalogue is ``test/common_cases.txt``).

Every case starts from :func:`base_frame`, a small, internally consistent table in the
in-memory form (canonical dtypes, v5 STATUS), and changes one thing. L1–L3 tests parametrize
over the cases that apply to them:

    @pytest.mark.parametrize("case", edge_cases.params("empty", "nan_P", "extreme_p"))
    def test_fill_p(case):
        df = edge_cases.make(case)
        ...

    edge_cases.params(prefix="nan_")   # every single-NaN case

Each call to :func:`make` builds a fresh frame, so tests may modify it.
"""

from __future__ import annotations

from typing import Callable, Optional

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from gwaslab_agent.schema.status import new_status

#: Columns that get ``nan_<col>`` and ``all_nan_<col>`` cases.
NAN_COLUMNS = ("CHR", "POS", "EA", "NEA", "BETA", "SE", "Z", "P", "MLOG10P", "EAF", "N")

_CHR = [1, 1, 2, 3, 5, 8, 13, 22]
_POS = [10_177, 752_566, 1_000_000, 2_500_000, 12_345_678, 99_999_999, 50_000, 16_050_075]
_EA = ["A", "G", "T", "C", "A", "G", "T", "C"]
_NEA = ["G", "A", "C", "T", "C", "T", "G", "A"]
_BETA = [0.05, -0.12, 0.003, 0.25, -0.031, 0.0, 0.8, -0.4]
_SE = [0.01, 0.02, 0.015, 0.03, 0.01, 0.02, 0.1, 0.05]
_EAF = [0.1, 0.25, 0.5, 0.75, 0.9, 0.33, 0.05, 0.6]


def _derive(df: pd.DataFrame) -> pd.DataFrame:
    """Z, P, MLOG10P consistent with BETA and SE."""
    z = df["BETA"].astype(float) / df["SE"].astype(float)
    df["Z"] = z
    df["P"] = 2 * stats.norm.sf(np.abs(z))
    df["MLOG10P"] = -(np.log(2) + stats.norm.logsf(np.abs(z))) / np.log(10)
    return df


def base_frame() -> pd.DataFrame:
    """Eight clean SNPs on autosomes, canonical dtypes, statistics consistent."""
    n = len(_CHR)
    df = pd.DataFrame({
        "SNPID": pd.array([f"{c}:{p}:{nea}:{ea}" for c, p, nea, ea in zip(_CHR, _POS, _NEA, _EA)],
                          dtype="string[pyarrow]"),
        "CHR": pd.array(_CHR, dtype="Int64"),
        "POS": pd.array(_POS, dtype="Int64"),
        "EA": pd.Categorical(_EA),
        "NEA": pd.Categorical(_NEA),
        "BETA": np.array(_BETA, dtype="float64"),
        "SE": np.array(_SE, dtype="float64"),
        "EAF": np.array(_EAF, dtype="float64"),
        "N": pd.array([10_000] * n, dtype="Int64"),
    })
    df = _derive(df)
    df["STATUS"] = new_status(n)
    return df[["SNPID", "CHR", "POS", "EA", "NEA", "BETA", "SE", "Z", "P", "MLOG10P", "EAF", "N", "STATUS"]]


def _set_alleles(df: pd.DataFrame, rows, ea, nea) -> pd.DataFrame:
    e, n = df["EA"].astype(object), df["NEA"].astype(object)
    e.iloc[rows], n.iloc[rows] = ea, nea
    df["EA"], df["NEA"] = pd.Categorical(e), pd.Categorical(n)
    return df


def _nan(col: str, rows) -> Callable[[pd.DataFrame], pd.DataFrame]:
    def change(df):
        if isinstance(df[col].dtype, pd.CategoricalDtype):
            s = df[col].astype(object)
            s.iloc[rows] = None
            df[col] = pd.Categorical(s)
        else:
            df.loc[df.index[rows], col] = pd.NA if not pd.api.types.is_float_dtype(df[col]) else np.nan
        return df
    return change


def _empty(df):
    return df.iloc[0:0].copy()


def _single_row(df):
    return df.iloc[[0]].copy()


def _sex_chromosomes(df):
    df.loc[df.index[:3], "CHR"] = [23, 24, 25]  # X, Y, MT
    return df


def _indels(df):
    return _set_alleles(df, [0, 1, 2], ["AT", "G", "ACGT"], ["A", "GTT", "A"])


def _palindromic(df):
    return _set_alleles(df, [0, 1, 2, 3], ["A", "T", "C", "G"], ["T", "A", "G", "C"])


def _multiallelic(df):
    df.loc[df.index[1], ["CHR", "POS"]] = df.loc[df.index[0], ["CHR", "POS"]].to_numpy()
    return df


def _duplicate_ids(df):
    return pd.concat([df, df.iloc[[0, 3]]], ignore_index=True)


def _extreme_p(df):
    # P = 0 (MLOG10P inf), P below float64 range kept only in MLOG10P, P = 1
    df.loc[df.index[0], ["P", "MLOG10P"]] = [0.0, np.inf]
    df.loc[df.index[1], ["P", "MLOG10P"]] = [0.0, 400.0]
    df.loc[df.index[2], ["P", "MLOG10P"]] = [1e-300, 300.0]
    df.loc[df.index[3], ["P", "MLOG10P", "BETA", "Z"]] = [1.0, 0.0, 0.0, 0.0]
    return df


def _float32_stats(df):
    for c in ("BETA", "SE", "Z", "P", "MLOG10P", "EAF"):
        df[c] = df[c].astype("float32")
    return df


def _unsorted(df):
    return df.iloc[::-1].reset_index(drop=True)


def _out_of_range(df):
    df.loc[df.index[0], "P"] = 1.5
    df.loc[df.index[1], "EAF"] = -0.1
    df.loc[df.index[2], "SE"] = -0.01
    return df


CASES: dict[str, tuple[str, Callable[[pd.DataFrame], pd.DataFrame]]] = {
    "clean": ("base frame unchanged", lambda df: df),
    "empty": ("no rows, all columns", _empty),
    "single_row": ("one variant", _single_row),
    "sex_chromosomes": ("CHR 23/24/25 (X, Y, MT)", _sex_chromosomes),
    "indels": ("insertions and deletions", _indels),
    "palindromic": ("A/T and C/G SNPs", _palindromic),
    "multiallelic": ("two rows at one CHR:POS with different alleles", _multiallelic),
    "duplicate_ids": ("two rows repeated exactly", _duplicate_ids),
    "extreme_p": ("P = 0, P underflow, P = 1e-300, P = 1", _extreme_p),
    "float32_stats": ("statistics stored as float32", _float32_stats),
    "unsorted": ("rows in reverse genomic order", _unsorted),
    "out_of_range": ("P > 1, EAF < 0, SE < 0", _out_of_range),
}
for _col in NAN_COLUMNS:
    CASES[f"nan_{_col}"] = (f"one missing {_col}", _nan(_col, [2]))
    CASES[f"all_nan_{_col}"] = (f"{_col} missing in every row", _nan(_col, slice(None)))


def make(name: str) -> pd.DataFrame:
    """A fresh frame for case ``name``."""
    try:
        _, change = CASES[name]
    except KeyError:
        raise KeyError(f"unknown edge case {name!r}; known: {sorted(CASES)}") from None
    return change(base_frame())


def names(prefix: Optional[str] = None, exclude: tuple[str, ...] = ()) -> list[str]:
    return [n for n in CASES if (prefix is None or n.startswith(prefix)) and n not in exclude]


def params(*selected: str, prefix: Optional[str] = None, exclude: tuple[str, ...] = ()) -> list:
    """``pytest.param`` per case, with the case name as id. No names and no prefix: every case."""
    chosen = list(selected) if selected else names(prefix, exclude)
    for n in chosen:
        if n not in CASES:
            raise KeyError(f"unknown edge case {n!r}")
    return [pytest.param(n, id=n) for n in chosen]
