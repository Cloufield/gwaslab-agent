"""Run SMR and HEIDI through the registered Python and CLI entry points."""

import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.sparse import csr_matrix

import gwaslab_agent as gl
from _support.smr_case import compare_smr_results, make_smr_case
from gwaslab_agent.analysis.smr import SmrOptions, _heidi_instruments
from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.io.formats.ld import VariantCorrelation
from gwaslab_agent.io.ld import write_ld


@pytest.fixture
def case(tmp_path):
    return make_smr_case(tmp_path)


def _study(case):
    return gl.load(case.gwas, fmt="gwaslab", build="19", verbose=False)


def _signed_bundle(case, tmp_path, *, statistic="r", invalid=False):
    variants = pd.read_csv(case.gwas, sep="\t")[["CHR", "POS", "SNPID"]].iloc[:7]
    calls = case.calls[:7].astype(float)
    calls[calls < 0] = np.nan
    centered = np.nan_to_num(calls - np.nanmean(calls, axis=1, keepdims=True))
    matrix = np.corrcoef(centered)
    if statistic == "r2":
        matrix = matrix**2
    if invalid:
        matrix[1, 5] = 0.1
    order = np.array([2, 1, 0, 4, 6, 5, 3])
    variants = variants.assign(EA="A", NEA="G", EAF=np.nanmean(calls, axis=1) / 2).iloc[order]
    path = tmp_path / f"{statistic}-{invalid}.ld.zip"
    write_ld(path, VariantCorrelation(csr_matrix(matrix[np.ix_(order, order)]), variants, statistic,
                                      allele_coding="ea"))
    return path


def test_signed_bundle_uses_coordinate_order_and_alleles(case, tmp_path):
    study = _study(case)
    before = study.data.copy(deep=True)
    kwargs = {"qtl_build": "GRCh37", "ld": _signed_bundle(case, tmp_path), "verbose": False}
    qtl = pd.read_csv(case.qtl, sep="\t").assign(SNPID=lambda df: "xqtl-" + df.SNPID)
    path = tmp_path / "qtl.parquet"
    qtl.to_parquet(path, index=False)
    result = study.run_smr(qtl=path, **kwargs).set_index("PROBE_ID")
    assert result.index.tolist() == ["shared_0_0", "heterogeneous_0_0", "few_0_0"]
    assert result.SNPID.tolist() == ["xqtl-rs1000"] * 3
    assert result.EA.tolist() == ["A"] * 3
    assert result.BETA_GWAS.tolist() == pytest.approx([.28] * 3)
    assert result.EAF_GWAS.tolist() == pytest.approx(result.EAF_QTL.tolist())
    assert result.EAF_LD.tolist() == pytest.approx(result.EAF_QTL.tolist())
    assert result.N_HEIDI.iloc[:2].tolist() == [4, 4]
    assert result.loc["shared_0_0", "P_HEIDI"] > .5
    assert result.loc["heterogeneous_0_0", "P_HEIDI"] < .001
    assert result.loc["few_0_0", "HEIDI_STATUS"] == "insufficient_snps"
    assert pd.isna(result.loc["few_0_0", "P_HEIDI"])
    pd.testing.assert_frame_equal(study.data, before)


def test_no_heidi_and_bad_inputs(case, tmp_path):
    study = _study(case)
    kwargs = {"qtl": case.qtl, "qtl_build": "19", "verbose": False}
    result = study.run_smr(**kwargs, heidi=False)
    assert result.HEIDI_STATUS.tolist() == ["disabled"] * 3
    assert result[["P_HEIDI", "N_HEIDI"]].isna().all().all()
    with pytest.raises(UsageError, match="exactly one of qtl or besd"):
        study.run_smr(**kwargs, besd=case.besd, heidi=False)
    with pytest.raises(UsageError, match="exactly one of bfile, pfile or ld"):
        study.run_smr(**kwargs)
    with pytest.raises(InputError, match="disagrees with GWAS build"):
        study.run_smr(**(kwargs | {"qtl_build": "38"}), heidi=False)
    with pytest.raises(InputError, match="r² LD matrix"):
        study.run_smr(**kwargs, ld=_signed_bundle(case, tmp_path, statistic="r2"))
    bad = study.run_smr(**kwargs, ld=_signed_bundle(case, tmp_path, invalid=True))
    assert bad.HEIDI_STATUS.tolist() == ["invalid_ld", "invalid_ld", "insufficient_snps"]
    assert bad.P_SMR.notna().all()


def test_frequency_qc_and_inclusive_same_chromosome_window(case, tmp_path):
    qtl = pd.read_csv(case.qtl, sep="\t")
    qtl.loc[qtl.PROBE_ID.eq("few_0_0"), "EAF"] = 0.99
    qtl.loc[qtl.PROBE_ID.eq("heterogeneous_0_0"), "PROBE_POS"] += 2_001_000
    qtl.loc[qtl.PROBE_ID.eq("shared_0_0"), "PROBE_CHR"] = 2
    path = tmp_path / "qtl.csv"
    qtl.to_csv(path, index=False)
    result = _study(case).run_smr(qtl=path, qtl_build="19", heidi=False, verbose=False)
    assert result.PROBE_ID.tolist() == ["heterogeneous_0_0"]
    assert result.SNPID.tolist() == ["rs1001"]


@pytest.mark.extra("pgenlib")
def test_native_smr_matches_frozen_official_1_4_3(case):
    golden = Path(__file__).resolve().parents[1] / "golden" / "smr-1.4.3.smr"
    official = pd.read_csv(golden, sep="\t")
    native = _study(case).run_smr(besd=case.besd, bfile=case.bed, qtl_build="19", verbose=False)
    compared = compare_smr_results(native, official)
    assert (compared["probes_tested"], compared["probes_with_heidi"]) == (3, 2)
    assert compared["heidi_same_snp_count"] == 2
    assert compared["heidi_same_decision_at_0.01"] == compared["heidi_same_decision_at_0.05"] == 2
    # Null probe: SMR 1.4.3 0.8566124; exact tail on the same variants 0.8569577 (Ruben's
    # series); GWASLab differs only through the selected variants and the exact tail.
    assert compared["max_abs_p_heidi_difference"] < 1e-3


@pytest.mark.parametrize("kind", [0, 5, 0x40400000])
def test_besd_analysis_supports_dense_and_legacy_sparse(kind, tmp_path):
    case = make_smr_case(tmp_path, kind=kind)
    study = _study(case)
    kw = {"qtl_build": "19", "ld": _signed_bundle(case, tmp_path), "verbose": False}
    pd.testing.assert_frame_equal(study.run_smr(besd=case.besd, **kw), study.run_smr(qtl=case.qtl, **kw),
                                  rtol=1e-11, atol=1e-14)


@pytest.mark.parametrize(("z", "expected"), [
    ([12, 11, 10, 9, 8, 7, 6], [0, 1, 5]),
    ([12, 10, 11, 9, 8, 7, 6], [0, 2, 5]),
])
def test_heidi_full_filter_retains_expected_instruments(z, expected):
    """Hand-worked selection.

    With the lead (variant 0), r² is .16, .25, .04, .94, .36 and .49, so the bounds
    [.05, .9] drop variants 3 and 4. Variants 1 and 2 have r² = .9216 > .9; pruning drops
    the weaker of the two. The cap of three keeps the strongest remaining variants.
    """
    class LD:
        def lead_ld(self, lead, rows):
            return matrix[lead, rows]

        def square_ld(self, rows):
            return matrix[np.ix_(rows, rows)]

    matrix = np.eye(7)
    matrix[0, :] = matrix[:, 0] = [1, .4, -.5, .2, .97, .6, -.7]
    matrix[1, 2] = matrix[2, 1] = -.96
    z = np.array(z, dtype=float)
    options = SmrOptions(True, 2000, 5e-8, .0015654, .05, .9, 3, 3, 7, .2, 2)
    retained, ld = _heidi_instruments(z, LD(), np.arange(7), options)
    np.testing.assert_array_equal(retained, expected)
    np.testing.assert_array_equal(ld, matrix[np.ix_(retained, retained)])


@pytest.mark.extra("pgenlib")
def test_bed_pgen_and_besd_long_agree(case, tmp_path):
    import pgenlib

    prefix = case.bed
    bim = pd.read_csv(prefix.with_suffix(".bim"), sep="\t", header=None)
    bim[[0, 3, 1, 5, 4]].to_csv(prefix.with_suffix(".pvar"), sep="\t", index=False,
                                 header=["#CHROM", "POS", "ID", "REF", "ALT"])
    prefix.with_suffix(".psam").write_text("#IID\n" + "".join(f"s{i}\n" for i in range(case.calls.shape[1])))
    with pgenlib.PgenWriter(os.fsencode(prefix.with_suffix(".pgen")), case.calls.shape[1],
                           variant_ct=len(case.calls), nonref_flags=False) as writer:
        writer.append_biallelic_batch(case.calls)
    study = _study(case)
    kw = {"qtl_build": "19", "verbose": False}
    bed = study.run_smr(bfile=prefix, besd=case.besd, batch_size=2, **kw)
    pgen = study.run_smr(pfile=prefix, qtl=case.qtl, batch_size=3, **kw)
    bundle = study.run_smr(ld=_signed_bundle(case, tmp_path), qtl=case.qtl, **kw)
    pd.testing.assert_frame_equal(bed, pgen, rtol=1e-11, atol=1e-14)
    pd.testing.assert_frame_equal(bed, bundle, rtol=1e-11, atol=1e-14)


def test_cli_analysis_run_smr(case, tmp_path):
    out = tmp_path / "result.tsv"
    src = Path(__file__).resolve().parents[2] / "src"
    env = os.environ | {"PYTHONPATH": os.pathsep.join(filter(None, [str(src), os.getenv("PYTHONPATH")]))}
    subprocess.run([sys.executable, "-m", "gwaslab_agent", "analysis", "run-smr", "--in", str(case.gwas),
                    "--input-format", "gwaslab", "--input-build", "19", "--qtl-build", "19",
                    "--besd", str(case.besd), "--no-heidi", "--out", str(out), "--quiet"],
                   env=env, check=True, capture_output=True)
    result = pd.read_csv(out, sep="\t")
    expected = _study(case).run_smr(qtl=case.qtl, qtl_build="19", heidi=False, verbose=False)
    pd.testing.assert_frame_equal(result, expected, check_dtype=False, check_index_type=False)
