"""lavaan-syntax parser and parameter table against lavaan 0.6-19 sem() parameter tables."""
import math

import numpy as np
import pytest
from _support import genomicsem_case as case

from gwaslab_agent.algorithm.sem.model import ModelSyntaxError, build, compile_defined

OBS = ["T1", "T2", "T3", "T4"]


@pytest.mark.parametrize("name", sorted(case.LAVAAN_FITS))
def test_partable_matches_lavaan(name):
    model, df, rows, _ = case.LAVAAN_FITS[name]
    table = build(model, OBS)
    got = [(r.lhs, r.op, r.rhs, None if r.free else r.value) for r in table.rows]
    assert got == [r[:4] for r in rows]
    assert len(table.ov) * (len(table.ov) + 1) // 2 - table.n_free == df


def test_shared_labels_and_equality_are_one_parameter():
    t = build("F1 =~ NA*T1 + a*T2 + a*T3 + T4\nF1 ~~ 1*F1", OBS)
    assert t.n_free == 7 and t.rows[1].index == t.rows[2].index
    t = build("F1 =~ NA*T1 + a*T2 + b*T3 + T4\nF1 ~~ 1*F1\na == b", OBS)
    assert t.n_free == 7 and t.rows[1].index == t.rows[2].index
    t = build("F1 =~ NA*T1 + a*T2 + T3 + T4\nF1 ~~ 1*F1\na == 0.4", OBS)
    assert not t.rows[1].free and t.rows[1].value == 0.4


def test_bounds_std_lv_and_subset():
    t = build("F1 =~ T1 + T2 + T3\nT2 ~~ e*T2\ne > .0001\nF1 ~~ v*F1", OBS, std_lv=True)
    assert t.ov == ["T1", "T2", "T3"]  # T4 not in the model
    assert all(r.free for r in t.rows if r.op == "=~")  # no marker loading with std_lv
    lv_var = next(r for r in t.rows if r.lhs == r.rhs == "F1")
    assert not lv_var.free and lv_var.value == 1.0  # std_lv wins over the label
    assert t.bounds == {"e": (0.0001, math.inf)}
    with pytest.raises(ModelSyntaxError, match="not a free"):
        build("F1 =~ T1 + T2 + T3\nF1 ~~ v*F1\nv < 2", OBS, std_lv=True)


def test_defined_parameters():
    t = build("F1 =~ NA*T1 + T2 + T3\nF1 ~~ 1*F1\nT4 ~ b*F1 + c*T1\nind := b*2\ntot := b + c\nr := sqrt(tot^2)", OBS)
    f = compile_defined(t)
    theta = np.arange(1.0, t.n_free + 1)
    b, c = theta[t.labels()["b"]], theta[t.labels()["c"]]
    assert f(theta) == [b * 2, b + c, b + c]


@pytest.mark.parametrize("bad", [
    "F1 =~ T1 + T5",  # T5 not in the data
    "T1 ~ 1",  # intercepts
    "F1 <~ T1 + T2",  # formative
    "F1 =~ T1 + T2\nx := q*2",  # unknown label
    "F1 =~ T1 + T2\nx := __import__('os')",
    "F1 =~ a*T1 + T2\na > b",
    "nothing here",
])
def test_syntax_errors(bad):
    with pytest.raises(ModelSyntaxError):
        t = build(bad, OBS)
        compile_defined(t)
