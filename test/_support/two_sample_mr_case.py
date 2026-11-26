"""Stored reference results from TwoSampleMR 0.7.14."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import gwaslab_agent as gl


@pytest.fixture(scope="module")
def mr_reference():
    path = Path(__file__).resolve().parents[1] / "golden" / "two_sample_mr.json"
    return json.loads(path.read_text())


@pytest.fixture
def multi(mr_reference):
    return make_multi(mr_reference["input"])


def make_multi(records):
    table = pd.DataFrame(records)
    common = pd.DataFrame({"SNPID": table["SNP"], "CHR": 1, "POS": np.arange(len(table)) + 10001,
                           "EA": "A", "NEA": "G"})
    studies = {}
    for role in ("exposure", "outcome"):
        columns = {name: table[f"{source}.{role}"]
                   for name, source in (("BETA", "beta"), ("SE", "se"), ("EAF", "eaf"), ("N", "samplesize"))}
        studies[role] = common.assign(**columns)
    # The outcome's second SNP is recorded for the opposite effect allele.
    studies["outcome"].loc[1, ["EA", "NEA", "BETA", "EAF"]] = [
        "G", "A", -table.loc[1, "beta.outcome"], 1 - table.loc[1, "eaf.outcome"],
    ]
    return gl.SumstatsMulti(
        [gl.Sumstats(study, fmt="gwaslab", build="19", verbose=False) for study in studies.values()],
        names=["Exposure", "Outcome"], verbose=False,
    )
