"""Encode study statistics and decode the values passed to each pilot analysis."""

import numpy as np
import pandas as pd
from gwaspress.quantize import compute_mlog10p, se_from_beta_and_two_sided_p

BASELINE = "gsf"
Z_STEPS = {"z_0.001": 0.001, "z_0.01": 0.01, "z_0.1": 0.1}
GROUPS = (BASELINE, "float32", *Z_STEPS, "gwaspress_se", "gwaspress_wald", "wald_only")
GWASPRESS_GROUPS = ("gwaspress_se", "gwaspress_wald")
BETA_SCALE = SE_SCALE = 10_000
MLOG10P_SCALE = 100


def scaled_int(
    values: np.ndarray, scale: float, *, unsigned: bool = False
) -> np.ndarray:
    rounded = np.rint(values * scale)
    narrow, wide = (np.uint16, np.uint32) if unsigned else (np.int16, np.int32)
    limits = np.iinfo(wide)
    if (
        not np.isfinite(rounded).all()
        or rounded.min() < limits.min
        or rounded.max() > limits.max
    ):
        raise ValueError(
            f"statistics exceed the supported integer range at scale {scale}"
        )
    limits = np.iinfo(narrow)
    return rounded.astype(
        narrow if rounded.min() >= limits.min and rounded.max() <= limits.max else wide
    )


def encode(frame: pd.DataFrame, group: str) -> pd.DataFrame:
    if group == BASELINE:
        return frame
    if group == "float32":
        return frame.astype({"BETA": np.float32, "SE": np.float32})
    if group == "wald_only":
        return frame.drop(columns="SE")

    beta, se, p = (frame[name].to_numpy(dtype=float) for name in ("BETA", "SE", "P"))
    if group in Z_STEPS:
        return frame.drop(columns="BETA").assign(
            Z_Q=scaled_int(beta / se, 1 / Z_STEPS[group])
        )
    if group not in GWASPRESS_GROUPS:
        raise ValueError(f"Unknown quantization group {group}")
    encoded = frame.drop(columns=["BETA", "SE", "P"]).assign(
        BETA_Q=scaled_int(beta, BETA_SCALE),
        MLOG10P_Q=np.rint(compute_mlog10p(p) * MLOG10P_SCALE).astype(np.uint32),
    )
    if group == "gwaspress_se":
        encoded["SE_Q"] = scaled_int(se, SE_SCALE, unsigned=True)
    return encoded


def decode(frame: pd.DataFrame, group: str) -> pd.DataFrame:
    if group == BASELINE:
        return frame
    if group == "float32":
        return frame.astype({"BETA": np.float64, "SE": np.float64})
    if group in Z_STEPS:
        z = frame["Z_Q"].to_numpy(dtype=float) * Z_STEPS[group]
        return frame.drop(columns="Z_Q").assign(
            BETA=z * frame["SE"].to_numpy(dtype=float)
        )
    if group in GWASPRESS_GROUPS:
        beta = frame["BETA_Q"].to_numpy(dtype=float) / BETA_SCALE
        p = np.power(10.0, -frame["MLOG10P_Q"].to_numpy(dtype=float) / MLOG10P_SCALE)
        if group == "gwaspress_se":
            se = frame["SE_Q"].to_numpy(dtype=float) / SE_SCALE
        else:
            se = se_from_beta_and_two_sided_p(beta, p)
        return frame.drop(
            columns=["BETA_Q", "MLOG10P_Q", "SE_Q"], errors="ignore"
        ).assign(
            BETA=beta,
            SE=se,
            P=p,
        )
    if group == "wald_only":
        se = se_from_beta_and_two_sided_p(
            frame["BETA"].to_numpy(), frame["P"].to_numpy()
        )
        return frame.assign(SE=se)
    raise ValueError(f"Unknown quantization group {group}")
