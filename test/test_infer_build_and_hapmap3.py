"""Genome-build inference (ops.infer_build) and HapMap3 selection (ops.hapmap3, filter_variants)."""

import numpy as np
import pandas as pd
import pytest

from gwaslab.common.errors import InputError
from gwaslab.common.frames import to_pandas
from gwaslab.common.log import Log
from gwaslab.ops.filter import filter_variants
from gwaslab.ops.hapmap3 import get_hapmap3, hapmap3_mask
from gwaslab.ops.infer_build import infer_build, match_build_from_hapmap3
from gwaslab.reference.hapmap3 import _get_hapmap_df_polars, _get_hapmap_full_polars
from gwaslab.sumstats.sumstats import Sumstats

LOG = Log()


def _panel_sumstats(build, n=50, alleles=True):
    ref = to_pandas(_get_hapmap_full_polars(build, include_alleles=True)).head(n)
    rng = np.random.default_rng(0)
    return pd.DataFrame({
        "CHR": ref["CHR"].astype(int).to_numpy(),
        "POS": ref["POS"].astype(int).to_numpy(),
        "EA": ref["A1"].to_numpy() if alleles else ["N"] * len(ref),
        "NEA": ref["A2"].to_numpy() if alleles else ["N"] * len(ref),
        "P": rng.uniform(1e-10, 0.05, len(ref)),
        "BETA": rng.uniform(-0.5, 0.5, len(ref)),
        "SE": rng.uniform(0.01, 0.1, len(ref)),
        "STATUS": [9999999] * len(ref),
    }), ref


@pytest.fixture(scope="module")
def hg19():
    return _panel_sumstats("19")


@pytest.fixture(scope="module")
def hg38():
    return _panel_sumstats("38")


def test_match_build_counts(hg19, hg38):
    build, confidence, n19, n38 = match_build_from_hapmap3(hg19[0], log=LOG, verbose=False)
    assert build == "19" and n19 >= n38 and confidence == "low"
    build, _, n19, n38 = match_build_from_hapmap3(hg38[0], log=LOG, verbose=False)
    assert build == "38" and n38 >= n19


def test_match_build_needs_chr_pos():
    with pytest.raises(InputError):
        match_build_from_hapmap3(pd.DataFrame({"P": [0.1]}), log=LOG, verbose=False)


def test_infer_build_updates_status_without_mutating(hg19, hg38):
    df = hg19[0]
    out, build, _ = infer_build(df, log=LOG, verbose=False)
    assert build == "19"
    assert (out["STATUS"].astype(str).str[:2] == "19").all()
    assert (df["STATUS"] == 9999999).all()
    out, build, _ = infer_build(hg38[0], log=LOG, verbose=False)
    assert build == "38"
    assert (out["STATUS"].astype(str).str[:2] == "38").all()


def test_infer_build_tie_is_unknown():
    df = pd.DataFrame({"CHR": [1], "POS": [1], "STATUS": [9999999]})
    out, build, confidence = infer_build(df, log=LOG, verbose=False)
    assert build == "99" and confidence == "unknown"
    assert out["STATUS"].iloc[0] == 9999999


def test_sumstats_infer_build_syncs_meta(hg19):
    gl = Sumstats(sumstats=hg19[0].copy(), build="99", verbose=False)
    gl.fix_chr(verbose=False)
    gl.fix_pos(verbose=False)
    assert gl.infer_build(verbose=False) is gl
    assert gl.build == "19"
    assert gl.meta["genome_assembly"] == "GRCh37/hg19"
    assert gl.meta["gwaslab"]["genome_build_source"] == "infer"
    assert gl.meta["gwaslab"]["genome_build_confidence"] in ("high", "low")
    report = gl.validate_meta()
    assert report["valid"], report.get("issues")


def test_get_hapmap3_by_chr_pos(hg19):
    df, ref = hg19
    extra = pd.DataFrame({"CHR": [1], "POS": [1], "EA": ["A"], "NEA": ["G"], "P": [0.5],
                          "BETA": [0.0], "SE": [0.1], "STATUS": [9999999]})
    out = get_hapmap3(pd.concat([df, extra], ignore_index=True), build="19", log=LOG, verbose=False)
    assert len(out) == len(df)
    assert "rsID" in out.columns
    assert set(out["rsID"]) <= set(ref["rsid"])


def test_get_hapmap3_match_allele(hg19):
    df, _ = _panel_sumstats("19", n=20, alleles=False)
    assert len(get_hapmap3(df, build="19", match_allele=True, log=LOG, verbose=False)) == 0
    assert len(get_hapmap3(df, build="19", match_allele=False, log=LOG, verbose=False)) == len(df)


def test_get_hapmap3_flipped_alleles(hg19):
    df = hg19[0].rename(columns={"EA": "NEA", "NEA": "EA"})
    assert len(get_hapmap3(df, build="19", log=LOG, verbose=False)) == len(df)


def test_get_hapmap3_by_rsid():
    ref = to_pandas(_get_hapmap_full_polars("19", include_alleles=True)).head(5)
    df = pd.DataFrame({"rsID": list(ref["rsid"]) + ["rs_not_hm3"], "EA": list(ref["A1"]) + ["A"],
                       "NEA": list(ref["A2"]) + ["G"]})
    out = get_hapmap3(df, build="19", log=LOG, verbose=False)
    assert list(out["rsID"]) == list(ref["rsid"])


def test_hapmap3_bad_build(hg19):
    with pytest.raises(InputError):
        hapmap3_mask(hg19[0], build="37", log=LOG, verbose=False)


def test_filter_variants_hapmap3(hg19):
    df = hg19[0]
    kept = filter_variants(df, kind="hapmap3", build="19", log=LOG, verbose=False)
    assert len(kept) == len(df)
    dropped = filter_variants(df, kind="hapmap3", build="19", keep=False, log=LOG, verbose=False)
    assert len(dropped) == 0


def test_sumstats_filter_variants_hapmap3_uses_build(hg19):
    gl = Sumstats(sumstats=hg19[0].copy(), build="19", verbose=False)
    n = len(gl.data)
    gl.filter_variants(kind="hapmap3", verbose=False)
    assert len(gl.data) == n


def test_build_sync_after_set_build(hg19):
    gl = Sumstats(sumstats=hg19[0].copy(), verbose=False)
    gl.set_build(build="38", verbose=False)
    assert gl.build == "38"
    assert gl.meta["gwaslab"]["genome_build"] == "38"
    assert gl.meta["genome_assembly"] == "GRCh38/hg38"


def test_build_property_does_not_auto_infer(hg19):
    gl = Sumstats(sumstats=hg19[0].copy(), build="99", verbose=False)
    assert gl.build == "99"
    assert gl.meta["gwaslab"]["genome_build"] == "99"


def test_hapmap_df_has_chr_pos():
    ref = to_pandas(_get_hapmap_df_polars("38"))
    assert {"CHR", "POS"} <= set(ref.columns)


def test_hapmap3_ops_have_no_how_parameter():
    """The HapMap3 selection of the ldsc/prscs ops always keeps the matched rows; `how` is gone."""
    import inspect

    for name in ("run_prscs", "estimate_h2_by_ldsc", "estimate_rg_by_ldsc", "estimate_h2_cts_by_ldsc",
                 "estimate_partitioned_h2_by_ldsc"):
        assert "how" not in inspect.signature(getattr(Sumstats, name)).parameters, name


def test_hapmap3_rows_of_ldsc_ops(hg19):
    """Rows fed to ldsc/prscs are exactly the HapMap3 matches, with rsID added; sumstats unchanged."""
    sumstats, ref = hg19
    extra = pd.DataFrame({"CHR": [1], "POS": [1], "EA": ["A"], "NEA": ["G"], "P": [0.5], "BETA": [0.1],
                          "SE": [0.1], "STATUS": [9999999]})
    gl = Sumstats(sumstats=pd.concat([sumstats, extra], ignore_index=True), build="19", verbose=False)
    n = len(gl.data)
    rows = gl._hapmap3_rows(build=None, match_allele=True, verbose=False)
    assert len(rows) == len(sumstats)
    assert rows["rsID"].tolist() == ref["rsid"].tolist()
    assert len(gl.data) == n
