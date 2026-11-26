"""Offline C+T comparison with https://choishingwan.github.io/PRS-Tutorial/plink/."""

import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import gwaslab_agent as gl


THRESHOLDS = (0.001, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5)
KEY = ["FID", "IID"]


def _target(directory):
    rng = np.random.default_rng(407)
    p = [0.0001, 0.0002, *THRESHOLDS, 0.8, 0.9, 0.95]
    variants = [f"rs{i}" for i in range(len(p))]
    pos = np.arange(1, len(p) + 1) * 500_000
    pos[1] = pos[0] + 10
    dosage = rng.binomial(2, 0.35, (160, len(p)))
    dosage[:, 1] = dosage[:, 0]  # nearby perfect-LD proxy must drop out
    beta = np.resize([0.25, -0.5, -0.125, 0.375], len(p))
    effect_g = np.arange(len(p)) % 2 == 0
    weight = pd.DataFrame({"SNPID": variants, "CHR": 1, "POS": pos,
                           "EA": np.where(effect_g, "G", "A"), "NEA": np.where(effect_g, "A", "G"),
                           "OR": np.exp(beta), "P": p})
    weight.to_csv(directory / "base.tsv", sep="\t", index=False)
    iid = [f"I{i:03}" for i in range(len(dosage))]
    sex = rng.integers(1, 3, len(iid))
    signal = (np.array(p) <= 0.2) & (np.arange(len(p)) != 1)
    effects = np.where(effect_g, dosage, 2 - dosage)
    height = 165 + 3 * sex + effects[:, signal] @ beta[signal] + rng.normal(0, 0.5, len(sex))
    samples = pd.DataFrame({"FID": "F", "IID": iid, "Sex": sex, "Height": height})
    samples.sample(frac=1, random_state=42).to_csv(directory / "traits.tsv", sep="\t", index=False)
    pd.DataFrame({0: 1, 1: variants, 2: 0, 3: pos}).to_csv(
        directory / "target.map", sep="\t", header=False, index=False)
    with (directory / "target.ped").open("w") as ped:
        for i, calls in enumerate(np.array(["A A", "A G", "G G"])[dosage]):
            print("F", iid[i], 0, 0, sex[i], -9, *calls, file=ped)
    return weight


@pytest.mark.tool("plink", "plink2", "Rscript")
@pytest.mark.extra("statsmodels")
def test_clump_threshold_scores_and_height_models(tmp_path):
    def run(*args):
        subprocess.run(args, cwd=tmp_path, stdout=subprocess.DEVNULL, check=True)

    weights = _target(tmp_path)
    run("plink", "--file", "target", "--make-bed", "--out", "eur")
    run("Rscript", "-e", 'x <- read.delim("base.tsv"); x$BETA <- log(x$OR); '
        'write.table(x[c("SNPID","EA","BETA")], "weights", quote=FALSE, row.names=FALSE)')
    run("plink", "--bfile", "eur", "--clump", "base.tsv", "--clump-snp-field", "SNPID",
        "--clump-p1", "1", "--clump-r2", "0.1", "--clump-kb", "250", "--out", "native")
    native_leads = pd.read_csv(tmp_path / "native.clumped", sep=r"\s+").SNP
    assert set(native_leads) == set(weights.SNPID) - {"rs1"}
    native_leads.to_csv(tmp_path / "lead.ids", header=False, index=False)
    weights[["SNPID", "P"]].to_csv(tmp_path / "pvals", sep="\t", header=False, index=False)
    (tmp_path / "ranges").write_text("".join(f"{p} 0 {p}\n" for p in THRESHOLDS))
    run("plink", "--bfile", "eur", "--extract", "lead.ids", "--score", "weights", "1", "2", "3", "header",
        "--q-score-range", "ranges", "pvals", "--out", "native")
    run("plink", "--bfile", "eur", "--indep-pairwise", "200", "50", "0.25", "--out", "ld")
    run("plink", "--bfile", "eur", "--extract", "ld.prune.in", "--pca", "6", "--out", "pcs")
    run("Rscript", str(Path(__file__).resolve().parents[1] / "_support" / "prs_tutorial.R"))

    bfile = str(tmp_path / "eur")
    study = gl.Sumstats(weights, fmt="gwaslab", build="37", verbose=False)
    study.fill_data(cols=["BETA"], verbose=False)
    leads = study.clump(bfile=bfile, backend="native", clump_p1=1, clump_p2=0.01, clump_r2=0.1,
                        clump_kb=250, verbose=False)
    assert set(leads.SNPID) == set(native_leads)
    scores = {}
    for p in THRESHOLDS:
        subset = leads.loc[leads.P <= p]
        score = study.calculate_prs(bfile=bfile, weights=subset, verbose=False)
        score = score.rename(columns={"#FID": "FID"}).set_index(KEY)
        profile = pd.read_csv(tmp_path / f"native.{p}.profile", sep=r"\s+").set_index(KEY)
        score, profile = score.sort_index(), profile.sort_index()
        assert score.index.tolist() == profile.index.tolist()
        np.testing.assert_array_equal(score.DENOM, profile.CNT)
        np.testing.assert_allclose(score.SCORE1_AVG, profile.SCORE, rtol=1e-5, atol=1e-8)
        scores[str(p)] = score.SCORE1_AVG

    pcs = [f"PC{i}" for i in range(1, 7)]
    cov = pd.read_csv(tmp_path / "pcs.eigenvec", sep=r"\s+", names=KEY + pcs)
    traits = pd.read_csv(tmp_path / "traits.tsv", sep="\t")
    result = gl.evaluate_prs(pd.DataFrame(scores).reset_index(), phenotypes=traits[KEY + ["Height"]],
                             covariates=cov.merge(traits[KEY + ["Sex"]], on=KEY), covars=["Sex", *pcs],
                             traits={"Height": "quantitative"}, scores=list(scores), standardize=False)
    actual = result.metrics.set_index("SCORE").loc[list(scores)]
    reference = pd.read_csv(tmp_path / "models.tsv", sep="\t", dtype={"SCORE": str})
    reference = reference.set_index("SCORE").loc[list(scores)]
    np.testing.assert_array_equal(actual.N, reference.N)
    for col in ["R2_NULL", "R2_FULL", "DELTA_R2", "BETA", "SE"]:
        np.testing.assert_allclose(actual[col], reference[col], rtol=3e-5, atol=1e-8, err_msg=col)
    np.testing.assert_allclose(np.log10(actual.P), np.log10(reference.P), atol=1e-4)
    assert actual.DELTA_R2.idxmax() == reference.DELTA_R2.idxmax()
