"""Clumping runs once per TRAIT in QTL tables (PLINK itself is faked)."""

import pandas as pd

import gwaslab_agent.analysis.clumping as clumping
from gwaslab_agent.common.log import Log


def test_clump_once_per_trait(monkeypatch):
    calls = []

    def one(group, *, out, log, **kwargs):
        calls.append((sorted(set(group["TRAIT"])), out, kwargs["clump_r2"]))
        raw = pd.DataFrame({"SNPID": [group["SNPID"].iloc[0]], "CHR": [1]})
        return group.iloc[:1], raw, f"log {out}\n"

    monkeypatch.setattr(clumping, "_clump_one", one)
    df = pd.DataFrame({"SNPID": ["a", "a", "b"], "CHR": [1, 1, 1], "POS": [100, 100, 200],
                       "TRAIT": ["G1", "G2", "G2"], "P": [1e-9, 1e-9, 1e-10]})
    kept, raw, plink_log = clumping._clump(df, out="c", clump_r2=0.2, log=Log(verbose=False))
    assert calls == [(["G1"], "c.trait0", 0.2), (["G2"], "c.trait1", 0.2)]
    assert kept["TRAIT"].tolist() == ["G1", "G2"] and raw["TRAIT"].tolist() == ["G1", "G2"]
    assert plink_log == "log c.trait0\nlog c.trait1\n"


def test_clump_single_trait_is_one_run(monkeypatch):
    calls = []
    monkeypatch.setattr(clumping, "_clump_one", lambda g, *, out, log, **kw: calls.append(out) or (g, g, ""))
    df = pd.DataFrame({"SNPID": ["a"], "CHR": [1], "POS": [1], "TRAIT": ["G1"], "P": [1e-9]})
    clumping._clump(df, log=Log(verbose=False))
    clumping._clump(df.drop(columns="TRAIT"), log=Log(verbose=False))
    assert calls == ["clumping_plink2", "clumping_plink2"]
