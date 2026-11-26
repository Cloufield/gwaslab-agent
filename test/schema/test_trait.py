"""Trait is stored in the study metadata and labels multi-study outputs (ARCHITECTURE goal 12)."""

import pandas as pd

import gwaslab_agent as gl
from gwaslab_agent.sumstats.multi import study_labels


def _sumstats(**kwargs):
    df = pd.DataFrame({"SNPID": ["1:100", "1:200"], "CHR": [1, 1], "POS": [100, 200], "EA": ["A", "C"],
                       "NEA": ["G", "T"], "BETA": [0.1, 0.2], "SE": [0.1, 0.1], "P": [0.5, 0.1]})
    return gl.Sumstats(df, fmt="gwaslab", verbose=False, **kwargs)


def test_trait_is_kept():
    ss = _sumstats(study="UKB", trait="T2D")
    assert ss.trait == "T2D"
    assert ss.meta["gwaslab"]["trait"] == "T2D"
    assert ss.meta["trait_description"] == "T2D"
    assert _sumstats().trait is None


def test_labels_use_distinct_traits_else_study_names():
    assert study_labels([_sumstats(study="A", trait="T2D"), _sumstats(study="B", trait="BMI")]) == ["T2D", "BMI"]
    assert study_labels([_sumstats(study="BBJ", trait="T2D"), _sumstats(study="UKB", trait="T2D")]) == ["BBJ", "UKB"]
    assert study_labels([_sumstats(study="A", trait="T2D"), _sumstats(study="B")]) == ["A", "B"]


def test_multi_names_and_meta():
    multi = gl.SumstatsMulti([_sumstats(study="A", trait="T2D"), _sumstats(study="B", trait="BMI")], verbose=False)
    assert multi.names == ["T2D", "BMI"]
    assert multi.meta["gwaslab"]["traits"] == ["T2D", "BMI"]
