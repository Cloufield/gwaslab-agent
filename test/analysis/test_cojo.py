"""Exercise native COJO through its Python API, CLI and upstream reference."""

import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.special import erfc

import gwaslab_agent as gl
from gwaslab_agent.common.errors import InputError, UsageError

pytestmark = pytest.mark.extra("pgenlib")


def _write_case(tmp_path, calls, summary, *, chromosomes=None, positions=None):
    n_variants, n_ref = calls.shape
    chromosomes = [1] * n_variants if chromosomes is None else chromosomes
    positions = range(1_000, 1_000 * (n_variants + 1), 1_000) if positions is None else positions
    prefix = tmp_path / "reference"
    code = np.array([3, 2, 0], dtype=np.uint8)[np.maximum(calls, 0)]
    code[calls < 0] = 1
    code = np.pad(code, ((0, 0), (0, -n_ref % 4)))
    packed = np.bitwise_or.reduce(code.reshape(n_variants, -1, 4)
                                  << np.array([0, 2, 4, 6], dtype=np.uint8), axis=2)
    prefix.with_suffix(".bed").write_bytes(b"\x6c\x1b\x01" + packed.tobytes())
    prefix.with_suffix(".bim").write_text(
        "".join(f"{chrom} rs{j} 0 {pos} A G\n"
                for j, (chrom, pos) in enumerate(zip(chromosomes, positions, strict=True))))
    prefix.with_suffix(".fam").write_text("".join(f"0 s{i} 0 0 0 -9\n" for i in range(n_ref)))
    path = tmp_path / "study.ma"
    summary.to_csv(path, sep=" ", index=False)
    return prefix, path


def _summary(beta, n, eaf):
    se = np.sqrt((1 / (2 * eaf * (1 - eaf)) - beta**2) / n)
    p = erfc(np.abs(beta / se) / np.sqrt(2))
    return pd.DataFrame({"SNP": [f"rs{j}" for j in range(len(beta))], "A1": "A", "A2": "G", "freq": eaf,
                         "b": beta, "se": se, "p": p, "N": n})


@pytest.fixture
def cojo_case(tmp_path):
    rng = np.random.default_rng(103)
    n_ref = 512
    haplotypes = np.tile(np.array(list(np.ndindex(2, 2, 2, 2))), (n_ref // 16, 1))
    x2 = haplotypes[:, :2].sum(axis=1)
    x3 = haplotypes[:, 2:].sum(axis=1)
    lead = np.clip(x2 + x3 - 1, 0, 2)
    x4 = rng.binomial(2, 0.5, n_ref)
    x5 = np.where(rng.random(n_ref) < 0.8, x4, rng.binomial(2, 0.5, n_ref))
    x5[:20] = -9
    calls = np.array([lead, x2, x3, x4, x5, x4, rng.binomial(2, 0.5, n_ref), np.zeros(n_ref)], dtype=np.int8)
    # rs0 has the strongest marginal effect, then drops when its two drivers enter.
    # rs4 has a weak marginal effect and becomes significant after conditioning on rs3.
    beta = np.array([np.sqrt(0.45), 0.5, 0.5, 0.10, 0.001, 0.095, -0.005, -0.01])
    n_gwas = np.array([40000, 40000, 40000, 40000, 37400, 41200, 45600, 41200])
    eaf = np.array([0.5] * 7 + [0.005])
    table = _summary(beta, n_gwas, eaf)
    table.loc[4, ["A1", "A2"]] = ["G", "A"]
    prefix, summary = _write_case(tmp_path, calls, table, chromosomes=[1] * 3 + [2] * 5,
                                  positions=range(10_000, 90_000, 10_000))
    return prefix, summary, calls


def test_fixed_selection_and_batch_parity(cojo_case):
    prefix, summary, _ = cojo_case
    study = gl.load(summary, fmt="cojo", verbose=False)
    before = study.data.copy(deep=True)
    condition = ["rs0", "rs3"]
    kwargs = {"bfile": prefix, "collinear": 0.95, "verbose": False}
    cond = study.run_cojo(**kwargs, condition_on=condition).set_index("SNPID")
    assert cond.index.tolist() == ["rs1", "rs2", "rs4", "rs5", "rs6", "rs7"]
    assert cond.loc[["rs5", "rs7"], "P_COND"].isna().all()
    assert cond.loc["rs4", "EA"] == "G"
    assert cond.loc["rs4", "P"] > 5e-8 > cond.loc["rs4", "P_COND"]
    for mode in ({"cojo_slct": True}, {"condition_on": condition}):
        first = study.run_cojo(**kwargs, **mode, batch_size=1)
        second = study.run_cojo(**kwargs, **mode, batch_size=3)
        pd.testing.assert_frame_equal(first, second, rtol=1e-12, atol=1e-14)
    selected = study.run_cojo(**kwargs, cojo_slct=True).set_index("SNPID")
    assert selected.index.tolist() == ["rs1", "rs2", "rs3", "rs4"]
    assert (selected["P_JOINT"] < 5e-8).all()
    pd.testing.assert_frame_equal(study.data, before)


def test_pgen_agrees_with_bed(cojo_case):
    import pgenlib

    prefix, summary, calls = cojo_case
    prefix.with_suffix(".pvar").write_text("#CHROM\tPOS\tID\tREF\tALT\n" + "".join(
        f"{1 if j < 3 else 2}\t{10000 * (j + 1)}\trs{j}\tG\tA\n" for j in range(len(calls))))
    prefix.with_suffix(".psam").write_text("#IID\n" + "".join(f"s{i}\n" for i in range(calls.shape[1])))
    with pgenlib.PgenWriter(os.fsencode(prefix.with_suffix(".pgen")), calls.shape[1],
                           variant_ct=len(calls), nonref_flags=False) as writer:
        writer.append_biallelic_batch(calls)
    study = gl.load(summary, fmt="cojo", verbose=False)
    for mode in ({"cojo_slct": True}, {"condition_on": ["rs0", "rs3"]}):
        bed = study.run_cojo(bfile=prefix, collinear=0.95, **mode, verbose=False)
        pgen = study.run_cojo(pfile=prefix, collinear=0.95, **mode, verbose=False)
        pd.testing.assert_frame_equal(bed, pgen)


def test_cojo_empty_selection_and_invalid_conditions(cojo_case):
    prefix, summary, _ = cojo_case
    study = gl.load(summary, fmt="cojo", verbose=False)
    study.data["BETA"] *= 1e-5
    selected = study.run_cojo(bfile=prefix, cojo_slct=True, verbose=False)
    assert selected.empty
    assert selected.columns[-3:].tolist() == ["BETA_JOINT", "SE_JOINT", "P_JOINT"]
    with pytest.raises(InputError, match="conditioning SNPs missing"):
        study.run_cojo(bfile=prefix, condition_on=["rs404"], verbose=False)
    with pytest.raises(InputError, match="singular or exceed"):
        study.run_cojo(bfile=prefix, condition_on=["rs3", "rs5"], verbose=False)
    with pytest.raises(InputError, match="must vary"):
        study.run_cojo(bfile=prefix, condition_on=["rs7"], verbose=False)
    with pytest.raises(UsageError, match="exactly one of condition_on or cojo_slct"):
        study.run_cojo(bfile=prefix, condition_on=["rs3"], cojo_slct=True, verbose=False)


def test_cojo_cli(cojo_case, tmp_path):
    prefix, summary, _ = cojo_case
    out = tmp_path / "conditional.tsv"
    src = Path(__file__).resolve().parents[2] / "src"
    env = os.environ | {"PYTHONPATH": os.pathsep.join(filter(None, [str(src), os.getenv("PYTHONPATH")]))}
    subprocess.run([sys.executable, "-m", "gwaslab_agent", "loci", "run-cojo", "--in", str(summary),
                    "--input-format", "cojo", "--bfile", str(prefix), "--condition-on", "rs0", "rs3",
                    "--out", str(out)], env=env, check=True, capture_output=True)
    assert "BETA_COND" in pd.read_csv(out, sep="\t")


def _assert_gcta_reference(prefix, summary, tmp_path, mode, fixed, *, collinear=0.9,
                           sig_level=5e-8, window_kb=10_000, diff_freq=0.2):
    condition = tmp_path / "condition.txt"
    condition.write_text("\n".join(fixed) + "\n")
    out = tmp_path / f"gcta-{mode}"
    switch = ["--cojo-cond", str(condition)] if mode == "cond" else ["--cojo-slct"]
    subprocess.run([shutil.which("gcta64"), "--cojo-file", str(summary), "--bfile", str(prefix),
                    "--cojo-collinear", str(collinear), "--cojo-p", str(sig_level),
                    "--cojo-wind", str(window_kb), "--diff-freq", str(diff_freq),
                    "--thread-num", "1", *switch, "--out", str(out)],
                   check=True, capture_output=True)
    args = {"condition_on": fixed} if mode == "cond" else {"cojo_slct": True}
    result = gl.load(summary, fmt="cojo", verbose=False).run_cojo(
        bfile=prefix, collinear=collinear, sig_level=sig_level, window_kb=window_kb, diff_freq=diff_freq,
        batch_size=3, **args, verbose=False).set_index("SNPID")
    gcta = pd.read_csv(out.with_suffix(".cma.cojo" if mode == "cond" else ".jma.cojo"),
                      sep=r"\s+", float_precision="round_trip").set_index("SNP")
    gcta_suffix, gl_suffix = ("C", "COND") if mode == "cond" else ("J", "JOINT")
    assert result.index.tolist() == gcta.index.tolist()
    assert result["EA"].tolist() == gcta["refA"].tolist()
    for upstream, native in zip((f"b{gcta_suffix}", f"b{gcta_suffix}_se"), ("BETA", "SE"), strict=True):
        np.testing.assert_allclose(result[f"{native}_{gl_suffix}"], gcta[upstream], rtol=1e-5, atol=1e-10)
    p_native, p_ref = result[f"P_{gl_suffix}"], gcta[f"p{gcta_suffix}"]
    np.testing.assert_array_equal(p_native.isna(), p_ref.isna())
    np.testing.assert_array_equal(p_native.eq(0), p_ref.eq(0))
    mask = p_ref > 0
    np.testing.assert_allclose(np.log10(p_native[mask]), np.log10(p_ref[mask]), atol=2e-5, rtol=0)
    for native, upstream in zip(("BETA", "SE", "P"), (f"b{gcta_suffix}", f"b{gcta_suffix}_se", f"p{gcta_suffix}"),
                                strict=True):
        values = result[f"{native}_{gl_suffix}"]
        rounded = np.array([float(f"{value:.6g}") for value in values])
        np.testing.assert_array_equal(rounded, gcta[upstream])


@pytest.mark.tool("gcta64")
@pytest.mark.parametrize("mode", ["cond", "slct"])
def test_gcta_cojo_reference(cojo_case, tmp_path, mode):
    prefix, summary, _ = cojo_case
    _assert_gcta_reference(prefix, summary, tmp_path, mode, ["rs0", "rs3"], collinear=0.95)


@pytest.mark.tool("gcta64")
@pytest.mark.parametrize(("seed", "n_ref", "sig_level"), [(19, 11, 5e-8), (413, 23, 5e-4), (716, 61, 0.002)])
def test_small_sample_simulations_agree_with_gcta(tmp_path, seed, n_ref, sig_level):
    rng = np.random.default_rng(seed)
    calls = rng.binomial(2, 0.5, size=(15, n_ref)).astype(np.int8)
    beta = rng.normal(0, 0.055, len(calls))
    for lead, effect in zip((0, 5, 10), (1.05, -1.0, 0.9), strict=True):
        shared = rng.random(n_ref) < 0.7
        calls[lead + 1, shared] = 2 - calls[lead, shared]
        beta[lead:lead + 2] = [effect, -0.6 * effect]
    calls[rng.random(calls.shape) < 0.11] = -9
    eaf = np.ma.masked_less(calls, 0).mean(axis=1).filled(0.5) / 2
    n = rng.integers(60, 151, len(calls))
    table = _summary(beta, n, eaf)
    flipped = [1, 5, 9]
    table.loc[flipped, ["A1", "A2"]] = ["G", "A"]
    table.loc[flipped, "b"] *= -1
    table.loc[flipped, "freq"] = 1 - table.loc[flipped, "freq"]
    prefix, summary = _write_case(tmp_path, calls, table.sample(frac=1, random_state=seed),
                                  chromosomes=np.repeat([1, 2, 3], 5))
    for mode in ("cond", "slct"):
        _assert_gcta_reference(prefix, summary, tmp_path, mode, ["rs0", "rs5", "rs10"],
                               sig_level=sig_level, window_kb=4)


def test_ld_and_frequency_cutoffs_are_strict(tmp_path):
    calls = np.tile([0, 1, 2, 1], (8, 3))
    calls[7] = -9
    eaf = np.array([0.5, 0.5, 0.5, 0.5, 0.375001, 0.375, 0.374999, 0.05])
    table = _summary(np.linspace(0.2, 0.06, 8), np.arange(16, 24), eaf)
    prefix, summary = _write_case(tmp_path, calls, table, chromosomes=[1, 1, 1, 2, 2, 2, 2, 2],
                                  positions=[1000, 5999, 6000, 1000, 2000, 3000, 4000, 5000])
    study = gl.load(summary, fmt="cojo", verbose=False)
    result = study.run_cojo(bfile=prefix, condition_on=["rs0"], window_kb=5, diff_freq=0.125,
                            verbose=False).set_index("SNPID")
    assert result.index.tolist() == ["rs1", "rs2", "rs3", "rs4", "rs7"]
    assert result.loc[["rs1", "rs7"], ["BETA_COND", "SE_COND", "P_COND"]].isna().all().all()
    np.testing.assert_array_equal(result.loc[["rs2", "rs3", "rs4"], "BETA_COND"],
                                  result.loc[["rs2", "rs3", "rs4"], "BETA"])


def test_stepwise_ties_follow_reference_order(tmp_path):
    calls = np.tile([0, 1, 2, 1], (3, 3))
    table = _summary(np.array([0.9, 0.9, 0.9]), np.array([120, 120, 120]), np.full(3, 0.5))
    prefix, summary = _write_case(tmp_path, calls, table.iloc[::-1], chromosomes=[1, 1, 2])
    study = gl.load(summary, fmt="cojo", verbose=False)
    selected = study.run_cojo(bfile=prefix, cojo_slct=True, window_kb=10, batch_size=1, verbose=False)
    assert selected["SNPID"].tolist() == ["rs0", "rs2"]


def test_invalid_summary_rows_and_ambiguous_ids(tmp_path):
    calls = np.tile([0, 1, 2, 1], (6, 3))
    table = _summary(np.linspace(0.2, 0.1, 6), np.full(6, 23), np.full(6, 0.5))
    table.loc[2, "N"] = 9
    table.loc[3, "se"] = 0
    table.loc[4, "A2"] = "C"
    table.loc[5, "b"] = np.nan
    prefix, summary = _write_case(tmp_path, calls, table, chromosomes=[1, 2, 2, 2, 2, 2])
    study = gl.load(summary, fmt="cojo", verbose=False)
    result = study.run_cojo(bfile=prefix, condition_on=["rs0"], verbose=False)
    assert result["SNPID"].tolist() == ["rs1"]
    study.data = pd.concat([study.data, study.data.iloc[[1]]], ignore_index=True)
    with pytest.raises(InputError, match="duplicate SNP IDs"):
        study.run_cojo(bfile=prefix, condition_on=["rs0"], verbose=False)


def test_one_reference_sample_is_rejected(tmp_path):
    calls = np.array([[0], [2]])
    table = _summary(np.array([0.2, 0.1]), np.array([23, 23]), np.array([0.5, 0.5]))
    prefix, summary = _write_case(tmp_path, calls, table)
    study = gl.load(summary, fmt="cojo", verbose=False)
    with pytest.raises(InputError, match="at least two reference samples"):
        study.run_cojo(bfile=prefix, cojo_slct=True, verbose=False)


@pytest.mark.parametrize(("collinear", "estimable"), [(0.24, False), (0.25, False), (0.26, True)])
def test_multiple_r2_at_the_collinearity_cutoff(tmp_path, collinear, estimable):
    # Balanced hardcalls with r = 0.5 and exact reference variances of one.
    calls = np.array([[0, 0, 0, 0, 2, 2, 2, 2], [0, 0, 0, 2, 0, 2, 2, 2]])
    table = _summary(np.array([0.2, 0.1]), np.array([32, 32]), np.array([0.5, 0.5]))
    prefix, summary = _write_case(tmp_path, calls, table)
    study = gl.load(summary, fmt="cojo", verbose=False)
    result = study.run_cojo(bfile=prefix, condition_on=["rs0"], collinear=collinear, verbose=False)
    assert bool(pd.notna(result.loc[0, "P_COND"])) is estimable


def test_two_reference_samples_can_condition_across_chromosomes(tmp_path):
    calls = np.array([[0, 2], [0, 2]])
    table = _summary(np.array([0.2, -0.1]), np.array([23, 31]), np.array([0.5, 0.5]))
    prefix, summary = _write_case(tmp_path, calls, table, chromosomes=[1, 2])
    study = gl.load(summary, fmt="cojo", verbose=False)
    result = study.run_cojo(bfile=prefix, condition_on=["rs0"], batch_size=1, verbose=False)
    assert result["SNPID"].tolist() == ["rs1"]
    assert result.loc[0, "BETA_COND"] == -0.1
    assert np.isfinite(result.loc[0, ["SE_COND", "P_COND"]].to_numpy(dtype=float)).all()
