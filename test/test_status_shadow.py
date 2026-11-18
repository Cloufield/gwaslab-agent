"""STATUS phase 4 gate: every migrated writer keeps ``to_legacy(_STATUS5) == STATUS``.

The golden cases run with the ``_STATUS5`` shadow switched on. After each step whose writers
are migrated (``MIGRATED``) the shadow must convert back to the 7-digit STATUS on every row;
after any other step the shadow is re-synced from STATUS, so later steps start from a
consistent state (ARCHITECTURE §8 step 18).
"""
import sys
import warnings
from pathlib import Path

import pandas as pd
import pytest

from gwaslab.schema import status

sys.path.insert(0, str(Path(__file__).resolve().parent / "golden"))
import status_cases  # noqa: E402

#: Golden steps whose STATUS writers also write ``_STATUS5`` (grows writer by writer).
MIGRATED = {"input", "set_build", "infer_build", "fix_id", "fix_id_fill", "fix_id_overwrite", "fix_chr", "fix_pos", "fix_allele", "normalize_allele", "basic_check", "check_ref", "infer_strand", "flip_allele_stats", "liftover"}


def _report(case, step, data, bad) -> str:
    legacy = status.to_legacy(data.loc[bad, status.SHADOW]).to_numpy()
    pairs = pd.Series(list(zip(data.loc[bad, "STATUS"].to_numpy(), legacy))).value_counts().head(5)
    top = ", ".join(f"STATUS {s} vs shadow {v} x{n}" for (s, v), n in pairs.items())
    return f"{case}/{step}: {int(bad.sum())} rows ({top})"


@pytest.mark.parametrize("case", list(status_cases.CASES))
def test_shadow_matches_status_after_migrated_steps(case):
    failures, gated = [], []

    def hook(step, s):
        data = s.data
        assert status.SHADOW in data.columns, f"{case}/{step}: the shadow column was dropped"
        bad = status.shadow_mismatch(data)
        if step in MIGRATED:
            gated.append(step)
            if bad.any():
                failures.append(_report(case, step, data, bad))
        if bad.any():  # unmigrated (or failing) step: continue from STATUS
            alleles = {k: data[c] for k, c in (("ea", "EA"), ("nea", "NEA")) if c in data.columns}
            data[status.SHADOW] = status.from_legacy(data["STATUS"], **alleles).set_axis(data.index).array

    status_cases.STEP_HOOK = hook
    try:
        with warnings.catch_warnings(), status.shadow_status():
            warnings.simplefilter("ignore")
            status_cases.CASES[case]()
    finally:
        status_cases.STEP_HOOK = None
    assert gated, "no step was gated"
    assert not failures, "\n".join(failures)


def test_shadow_is_off_by_default_and_never_written():
    import gwaslab as gl

    df = pd.DataFrame({"CHR": [1], "POS": [100], "EA": ["A"], "NEA": ["G"], "P": [0.1]})
    assert status.SHADOW not in gl.Sumstats(df, fmt="gwaslab", verbose=False).data.columns
    with status.shadow_status():
        s = gl.Sumstats(df, fmt="gwaslab", verbose=False)
    assert status.SHADOW in s.data.columns
    assert status.SHADOW not in status.frame_for_output(s.data).columns


def _aligned_pair():
    """Study 2 (shadow on) against study 1 alleles: rows 0-1 match, rows 2-3 swapped."""
    mold = pd.Series([1960010, 1960030, 1960000, 1960099], dtype="Int64")  # match, flip, match, unchecked
    df = pd.DataFrame({
        "SNPID": [f"1:{p}" for p in range(4)], "CHR": [1] * 4, "POS": list(range(100, 104)),
        "EA": ["G", "C", "A", "T"], "NEA": ["A", "T", "G", "C"], "BETA": [0.1] * 4, "SE": [0.1] * 4,
        "STATUS": pd.Series([1960099] * 4, dtype="Int64"),
        "EA_MOLD": ["G", "C", "G", "C"], "NEA_MOLD": ["A", "T", "A", "T"], "STATUS_MOLD": mold,
    })
    with status.shadow_status():
        return status.start_shadow(df)


def test_casting_writes_the_shadow():
    from gwaslab.common.log import Log
    from gwaslab.harmonize.casting import _align_with_mold
    from gwaslab.qc.flip import flip_allele_stats

    out = _align_with_mold(_aligned_pair(), log=Log(verbose=False), suffixes=("_MOLD", ""))
    # row 0: v4 copies the mold's digit 6 = 1 ("swapped") though this study was not swapped;
    # v5 records only align=match (known divergence, docs_build/LOG.md E30)
    assert status.shadow_mismatch(out).tolist() == [True, False, False, False]
    assert status.decode(out[status.SHADOW], ["align", "fixed"]).iloc[0].tolist() == ["match", "none"]
    assert status.get(out[status.SHADOW], "source").tolist()[:3] == ["ref_sumstats"] * 3
    out = flip_allele_stats(out, log=Log(verbose=False))
    assert not status.shadow_mismatch(out).iloc[1:].any()


def test_merged_table_has_no_shadow_columns():
    import gwaslab as gl
    from gwaslab.common.log import Log
    from gwaslab.ops.merge import merge_studies

    df = _aligned_pair()[["SNPID", "CHR", "POS", "EA", "NEA", "BETA", "SE"]].assign(P=0.1)
    with status.shadow_status():
        frames = [gl.Sumstats(df, fmt="gwaslab", verbose=False).data for _ in range(2)]
    merged = merge_studies(frames, log=Log(verbose=False))
    assert not [c for c in merged.columns if c.startswith(status.SHADOW)]
