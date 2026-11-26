"""``ops.filter_value`` (polars SQL, ARCHITECTURE.md §7.1) against a pandas oracle (§5.7 parity).

Random ``WHERE`` expressions over numeric, integer and categorical columns with missing values.
The oracle evaluates the same expression with pandas nullable ``boolean`` arrays, which follow
SQL three-valued logic (NULL AND FALSE = FALSE, NULL OR TRUE = TRUE, NOT NULL = NULL); rows
where the expression is NULL are dropped, as documented.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from _support import edge_cases
from _support.compare import assert_stats_close, unchanged
from _support.hypothesis_budget import examples
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.ops.filter import filter_value

FLOAT_COLS = ("P", "BETA", "SE", "EAF", "MLOG10P")
INT_COLS = ("CHR", "POS", "N")
STR_COLS = ("EA", "NEA")
NUMBERS = st.sampled_from([0, 1, 2, 0.5, -0.1, 0.05, 5e-8, 1e-300, 10000, 1e6, 2.5])
BASES = st.sampled_from(["A", "C", "G", "T", "AT", "N"])


def _frame() -> pd.DataFrame:
    parts = [edge_cases.make(c) for c in
             ("clean", "nan_P", "nan_BETA", "nan_EA", "nan_CHR", "nan_N", "all_nan_EAF", "extreme_p",
              "sex_chromosomes", "indels")]
    df = pd.concat(parts, ignore_index=True)
    for c in STR_COLS:
        df[c] = df[c].astype("category")
    return df


FRAME = _frame()


def _num(x) -> str:
    return repr(x) if isinstance(x, float) else str(x)


@st.composite
def atoms(draw):
    kind = draw(st.sampled_from(["cmp", "between", "null", "str_eq", "str_in", "int_in"]))
    if kind == "cmp":
        col = draw(st.sampled_from(FLOAT_COLS + INT_COLS))
        op = draw(st.sampled_from(["<", "<=", ">", ">=", "=", "<>"]))
        v = draw(NUMBERS)
        return f"{col} {op} {_num(v)}", ("cmp", col, op, v)
    if kind == "between":
        col = draw(st.sampled_from(FLOAT_COLS + INT_COLS))
        a, b = sorted([draw(NUMBERS), draw(NUMBERS)])
        return f"{col} BETWEEN {_num(a)} AND {_num(b)}", ("between", col, a, b)
    if kind == "null":
        col = draw(st.sampled_from(FLOAT_COLS + INT_COLS + STR_COLS))
        neg = draw(st.booleans())
        return f"{col} IS {'NOT ' if neg else ''}NULL", ("null", col, neg)
    if kind == "str_eq":
        col, op, v = draw(st.sampled_from(STR_COLS)), draw(st.sampled_from(["=", "<>"])), draw(BASES)
        return f"{col} {op} '{v}'", ("cmp", col, op, v)
    if kind == "str_in":
        col = draw(st.sampled_from(STR_COLS))
        vs = draw(st.lists(BASES, min_size=1, max_size=3))
        return f"{col} IN ({', '.join(repr(v) for v in vs)})", ("in", col, vs)
    col = "CHR"
    vs = draw(st.lists(st.integers(1, 25), min_size=1, max_size=3))
    return f"CHR IN ({', '.join(map(str, vs))})", ("in", col, vs)


def expressions():
    return st.recursive(
        atoms(),
        lambda inner: st.one_of(
            inner.map(lambda e: (f"NOT ({e[0]})", ("not", e[1]))),
            st.tuples(inner, inner, st.sampled_from(["AND", "OR"])).map(
                lambda t: (f"({t[0][0]}) {t[2]} ({t[1][0]})", (t[2].lower(), t[0][1], t[1][1]))),
        ),
        max_leaves=5,
    )


def _nullable(col: str) -> pd.Series:
    s = FRAME[col]
    if col in FLOAT_COLS:
        return pd.Series(pd.array(s.to_numpy(dtype=float), dtype="Float64"))  # NaN -> NA, as SQL NULL
    if col in STR_COLS:
        return s.astype(object).astype("string")
    return s.astype("Int64").reset_index(drop=True)


def oracle(tree) -> pd.Series:
    kind = tree[0]
    if kind == "cmp":
        _, col, op, v = tree
        s = _nullable(col)
        out = {"<": s < v, "<=": s <= v, ">": s > v, ">=": s >= v, "=": s == v, "<>": s != v}[op]
        return out.astype("boolean")
    if kind == "between":
        _, col, a, b = tree
        s = _nullable(col)
        return ((s >= a) & (s <= b)).astype("boolean")
    if kind == "null":
        _, col, neg = tree
        isna = _nullable(col).isna()
        return pd.Series(~isna if neg else isna, dtype="boolean")
    if kind == "in":
        _, col, vs = tree
        s = _nullable(col)
        return s.isin(vs).astype("boolean").mask(s.isna())
    if kind == "not":
        return ~oracle(tree[1])
    left, right = oracle(tree[1]), oracle(tree[2])
    return left & right if kind == "and" else left | right


@settings(max_examples=examples(300), deadline=None)
@given(expressions())
def test_sql_filter_matches_three_valued_oracle(expr_tree):
    expr, tree = expr_tree
    with unchanged(FRAME):
        out = filter_value(FRAME, expr=expr, log=Log(verbose=False))
    keep = oracle(tree).fillna(False).to_numpy(dtype=bool)
    assert_stats_close(out, FRAME.loc[keep], check_order=True)


def test_scientific_notation_and_quoted_strings():
    df = FRAME
    expr = "P < 5e-8 AND EA <> '5e-8'"
    p = df["P"]
    expected = df.index[(p < 5e-8).fillna(False) & df["EA"].notna()].tolist()
    out = filter_value(df, expr=expr, log=Log(verbose=False))
    assert out.index.tolist() == expected


def test_status_field_filter_matches_decoded_status():
    from gwaslab_agent.schema.status import get_field, set_status

    df = edge_cases.make("clean")
    df["STATUS"] = set_status(df["STATUS"], np.array([True, False] * 4), allele="snp")
    out = filter_value(df, expr="status_allele = 'snp'", log=Log(verbose=False))
    assert out.index.tolist() == df.index[get_field(df["STATUS"], "allele").astype(object) == "snp"].tolist()


@pytest.mark.parametrize("expr, message", [
    ("P <", "invalid filter expression"),
    ("BETA + 1", "must evaluate to true or false"),
    ("status_allele = 'snp'", "need a STATUS column"),
    # the message lists the sumstats columns, not only the ones the expression referenced
    ("PVAL < 0.05", r"names column 'PVAL', which is not in the sumstats; columns: .*\bBETA\b"),
])
def test_invalid_expressions_raise_input_error_and_leave_input(expr, message):
    df = edge_cases.make("clean")
    if "status" in expr:
        df = df.drop(columns="STATUS")
    with unchanged(df), pytest.raises(InputError, match=message):
        filter_value(df, expr=expr, log=Log(verbose=False))
