"""Every reserved column with a load keyword can be mapped by ``gl.load`` (AGENT_FEEDBACK A10)."""

from __future__ import annotations

import inspect

import pandas as pd

import gwaslab_agent as gl
from gwaslab_agent.api.io import load
from gwaslab_agent.schema import headers as H


def test_every_registry_keyword_is_a_load_parameter():
    public = {p.lower().rstrip("_") for p in inspect.signature(load).parameters}
    assert not {k for k in H.load_keywords() if k.lower() not in public}


def test_new_keywords_map_to_reserved_columns(tmp_path):
    f = tmp_path / "x.tsv"
    pd.DataFrame({"chr": [1, 2], "bp": [100, 200], "a1": ["A", "C"], "a2": ["G", "T"], "hr": [1.2, 0.8],
                  "hrl": [1.0, 0.6], "hru": [1.4, 1.0], "tstat": [2.1, -1.0], "pv": [0.03, 0.3], "qv": [0.1, 0.5],
                  "isq": [10.0, 0.0], "ph": [0.2, 0.9], "df": [100, 100]}).to_csv(f, sep="\t", index=False)
    ss = gl.load(f, fmt="gwaslab", chrom="chr", pos="bp", ea="a1", nea="a2", hr="hr", hr_95l="hrl", hr_95u="hru",
                 t="tstat", p="pv", q="qv", i2="isq", phet="ph", dof="df", verbose=False)
    assert {"HR", "HR_95L", "HR_95U", "T", "Q", "I2_HET", "P_HET", "DOF"} <= set(ss.data.columns)
    assert ss.data["I2_HET"].tolist() == [10.0, 0.0]
