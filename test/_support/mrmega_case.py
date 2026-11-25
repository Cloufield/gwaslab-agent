"""Shared synthetic MR-MEGA inputs for the v0.2 tests and documentation plot."""

from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd


FLAGS = tuple(product([False, True], repeat=2))
GOLDEN = Path(__file__).resolve().parents[1] / "golden" / "mrmega_v02.tsv"


def aligned_data(size=18):
    rng = np.random.default_rng(2437)
    positions = 1000 + np.arange(18) * 1_000_000
    positions[2] = 1_200_000
    data = pd.DataFrame({
        "SNPID": [f"v{i+1}" for i in range(18)],
        "CHR": 1,
        "POS": positions,
        "EA": "G",
        "NEA": "A",
    })
    for study in range(1, 7):
        data[f"EAF_{study}"] = rng.uniform(.05, .95, len(data))
        data[f"BETA_{study}"] = rng.normal(0, .08, len(data))
        data[f"SE_{study}"] = rng.uniform(.02, .04, len(data))
        data[f"N_{study}"] = 1000 + 300 * study
        data.loc[14, f"BETA_{study}"] += .2
        data.loc[16, f"BETA_{study}"] = 0
    for row, study in ((5, 2), (10, 3), (10, 6)):
        data.loc[row, [f"{field}_{study}" for field in ("BETA", "SE", "EAF")]] = np.nan
    return data.iloc[:size].copy()
