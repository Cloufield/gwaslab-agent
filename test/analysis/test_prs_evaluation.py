import json
from unittest.mock import patch

import numpy as np
import pandas as pd
import pytest
from scipy.integrate import trapezoid

import gwaslab_agent as gl
from gwaslab_agent.analysis import prs_evaluation
from gwaslab_agent.common.errors import InputError
from gwaslab_agent_cli.v5 import main

pytestmark = pytest.mark.extra("statsmodels")


@pytest.fixture
def samples():
    i = np.arange(1, 61)
    age, x = i*13 % 31, i*17 % 61
    return pd.DataFrame({"IID": [f"{j:03}" for j in i], "x": x, "age": age,
                         "height": 80+2*x+age+i*7 % 19, "case": (i*11 % 29+x/7 > 18).astype(int)})


def test_cli_and_memory_evaluation(samples, tmp_path, capsys):
    samples["#FID"] = "01"
    samples["ALLELE_CT"] = 2
    samples["DENOM"] = 4
    samples = samples.rename(columns={"x": "SCORE1_SUM"})
    path, pheno, cov = (tmp_path / n for n in ["x.sscore", "traits.tsv", "covars.tsv"])
    samples[["#FID", "IID", "ALLELE_CT", "DENOM", "SCORE1_SUM"]].to_csv(path, sep="\t", index=False)
    samples[["#FID", "IID", "height", "case"]].to_csv(pheno, sep="\t", index=False)
    samples[["IID", "age"]].to_csv(cov, sep="\t", index=False)
    types = {"height": "quantitative", "case": "binary"}
    memory = gl.evaluate_prs(samples, scores=["SCORE1_SUM"], covars=["age"], traits=types,
                             groups=3, prevalence={"case": .1}, standardize=False)
    capsys.readouterr()
    out = tmp_path / "results"
    assert main(["analysis", "evaluate-prs", "--data", str(path), "--traits", json.dumps(types),
                 "--scores", "SCORE1_SUM", "--phenotypes", str(pheno), "--covariates", str(cov),
                 "--covars", "age", "--groups", "3", "--no-standardize", "--out", str(out),
                 "--prevalence", '{"case":0.1}', "--quiet"]) == 0
    paths = json.loads(capsys.readouterr().out)["outputs"]
    assert set(paths) == set(memory._fields)
    for name, table in memory._asdict().items():
        cli = pd.read_csv(paths[name], sep="\t")
        pd.testing.assert_frame_equal(cli[table.columns], table, check_dtype=False)
    assert memory.metrics.DELTA_R2.tolist() == pytest.approx([.9054805743, .06108632356])
    cases = memory.quantiles.query("TRAIT == 'case'")
    assert cases.N_CASE.sum() == samples.case.sum()
    assert cases.CASE_SHARE.sum() == pytest.approx(1)


@pytest.mark.extra("matplotlib", "statsmodels")
def test_cli_renders_serialized_roc(samples, tmp_path, capsys):
    path = tmp_path / "scores.tsv"
    samples.to_csv(path, sep="\t", index=False)
    out = tmp_path / "evaluation"
    outputs = gl.evaluate_prs(path, scores=["x"], traits={"case": "binary"}, out=out)
    png = tmp_path / "roc.png"
    assert main(["viz", "plot-prs-roc", "--data", str(outputs["roc"]),
                 "--out", str(png), "--quiet"]) == 0
    assert png.read_bytes().startswith(b"\x89PNG")


def test_matching_and_complete_samples(samples):
    scores = samples[["IID", "x"]].copy()
    scores["z"] = scores.x**2
    scores.loc[1, "z"] = np.nan
    traits = samples[["IID", "height"]].iloc[:-1].copy()
    traits["IID"] = "p" + traits.IID
    ids = pd.DataFrame({"IID": scores.IID, "TARGET_IID": "p" + scores.IID})
    r = gl.evaluate_prs(scores, scores=["x", "z"], traits={"height": "quantitative"},
                        phenotypes=traits, id_map=ids)
    assert list(r.metrics.N) == [58, 58]
    assert list(r.metrics.N_UNMATCHED) == list(r.metrics.N_MISSING) == [1, 1]
    scores["FID"] = np.where(scores.index % 2, "02", "01")
    scores.loc[1, "IID"] = scores.loc[0, "IID"]
    with pytest.raises(InputError, match="Duplicate sample keys"):
        gl.evaluate_prs(scores, scores=["x"], traits={"height": "quantitative"}, phenotypes=traits)
    traits = scores[["IID", "FID"]].assign(height=samples.height)
    r = gl.evaluate_prs(scores, scores=["x"], traits={"height": "quantitative"}, phenotypes=traits)
    assert r.metrics.iloc[0].N == len(samples)


def test_multi_score_reuses_baseline_metrics_and_roc(samples):
    samples = samples.assign(z=samples.x**2, w=(samples.x + samples.age)**2)
    scores = ["x", "z", "w"]
    args = dict(traits={"case": "binary"}, covars=["age"], prevalence={"case": .1})
    separate = [gl.evaluate_prs(samples, scores=[score], **args) for score in scores]
    with (patch.object(prs_evaluation, "prs_model_r2", wraps=prs_evaluation.prs_model_r2) as r2,
          patch.object(prs_evaluation, "prs_roc", wraps=prs_evaluation.prs_roc) as roc,
          patch.object(prs_evaluation, "prs_liability_r2", wraps=prs_evaluation.prs_liability_r2) as liability):
        combined = gl.evaluate_prs(samples, scores=scores, **args)
    assert r2.call_count == roc.call_count == liability.call_count == 1 + len(scores)
    for name in ("metrics", "roc"):
        expected = pd.concat([getattr(result, name) for result in separate], ignore_index=True)
        pd.testing.assert_frame_equal(getattr(combined, name), expected)


def test_model_failures_and_reference(samples):
    args = dict(scores=["x"], traits={"case": "binary"})
    with pytest.raises(InputError, match="two observed classes"):
        gl.evaluate_prs(samples.assign(case=1), **args)
    with pytest.raises(InputError, match="separation"):
        gl.evaluate_prs(samples.assign(case=(samples.x > 30).astype(int)), **args)
    with pytest.raises(InputError, match="fewer groups"):
        gl.evaluate_prs(samples.assign(x=samples.x % 2), groups=4, **args)
    with pytest.raises(InputError, match="case label"):
        gl.evaluate_prs(samples.assign(case=samples.case + 1), **args)
    result = gl.evaluate_prs(samples.assign(case=samples.case + 1), cases={"case": "2"},
                             probabilities=[0, .25, .75, 1], reference_group=2, **args)
    assert result.quantiles.EFFECT.iloc[1] == 1
    assert result.metrics.AUC_NULL.iloc[0] == .5


@pytest.mark.extra("matplotlib", "statsmodels")
@pytest.mark.tool("plink2")
def test_score_pgs_to_evaluation(samples, tmp_path):
    vcf = tmp_path / "target.vcf"
    genotypes = np.array(["0/0", "0/1", "1/1"])[samples.x % 3]
    vcf.write_text("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422,assembly=GRCh38>\n"
                   '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                   "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" +
                   "\t".join(samples.IID) + "\nchr1\t101\trs1\tA\tG\t.\tPASS\t.\tGT\t" +
                   "\t".join(genotypes) + "\n")
    model = tmp_path / "model.tsv"
    model.write_text("###PGS CATALOG SCORING FILE\n#format_version=2.0\n#pgs_id=PGS000001\n"
                     "#genome_build=GRCh38\n#weight_type=beta\n"
                     "chr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\n1\t101\tG\tA\t1\n")
    scores = gl.score_pgs(model, target_build="38", vcf=vcf)
    result = gl.evaluate_prs(scores, traits={"case": "binary"}, scores=["SCORE1_SUM"],
                             phenotypes=samples[["IID", "case"]])
    assert result.metrics.N.iloc[0] == 60
    fig = gl.plot_prs_roc(result.roc)
    line = fig.axes[0].lines[1]
    assert trapezoid(line.get_ydata(), line.get_xdata()) == pytest.approx(result.metrics.AUC_FULL.iloc[0])


@pytest.mark.tool("plink2")
@pytest.mark.parametrize("mode", ["", "no-mean-imputation", "center", "variance-standardize",
                                  "dominant", "recessive", "se", "se no-mean-imputation"])
def test_scoring_matches_native_plink(samples, tmp_path, mode, capsys):
    from gwaslab_agent.common.process import run_process

    path = tmp_path / "raw.vcf"
    genotype = np.array(["0/0", "0/1", "1/1"])
    first, second = genotype[samples.x % 3], genotype[samples.age % 3]
    first[:2] = "./."
    second[1] = "./."
    path.write_text("##fileformat=VCFv4.2\n##contig=<ID=1>\n##contig=<ID=2>\n"
                    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" +
                    "\t".join(samples.IID) + "\n1\t101\trs1\tA\tG\t.\tPASS\t.\tGT\t" +
                    "\t".join(first) + "\n2\t101\trs2\tC\tT\t.\tPASS\t.\tGT\t" +
                    "\t".join(second) + "\n")
    target = str(tmp_path / "target")
    run_process(["plink2", "--vcf", str(path), "--make-bed", "--out", target], check=True)
    se = "se" in mode.split()
    beta, errors = [1.5, -.5], [.3, .4]
    weight = errors if se else beta
    model = tmp_path / "weights.txt"
    model.write_text(f"rs1 G {weight[0]}\nrs2 T {weight[1]}\n")
    prefix = str(tmp_path / "native")
    score_args = ["--score", str(model), *mode.split(), "cols=+scoresums,+denom"]
    run_process(["plink2", "--bfile", target, *score_args, "--out", prefix], check=True)
    # Read the oracle independently of the GWASLab importer.
    native = pd.read_csv(prefix + ".sscore", sep=r"\s+", dtype=dict.fromkeys(["IID", "#IID", "FID", "#FID"], str))
    effects = pd.DataFrame({"CHR": [1, 2], "POS": [101, 101], "EA": ["G", "T"],
                            "NEA": ["A", "C"], "BETA": beta, "SE": errors})
    study = gl.Sumstats(effects, fmt="gwaslab", build="38", verbose=False)
    whole = study.calculate_prs(bfile=target, mode=mode)
    files = []
    for chrom in ("1", "2"):
        split = target + chrom
        run_process(["plink2", "--bfile", target, "--chr", chrom, "--make-bed", "--out", split], check=True)
        run_process(["plink2", "--bfile", split, *score_args, "--out", split], check=True)
        files.append(split + ".sscore")
    split = study.calculate_prs(bfile=target + "@", mode=mode)
    imported = gl.read_prs(files[0], chromosomes=files[1:], se=se)
    for result in (whole, split, imported):
        for col in native.columns.intersection(["#FID", "#IID", "IID", "DENOM", "ALLELE_CT"]):
            assert result[col].tolist() == native[col].tolist()
        for col in ["SCORE1_SUM", "SCORE1_AVG", "NAMED_ALLELE_DOSAGE_SUM"]:
            np.testing.assert_allclose(result[col], native[col], rtol=1e-5, atol=5e-6, equal_nan=True)
        np.testing.assert_allclose(result.SCORE1_AVG_recal, native.SCORE1_AVG, rtol=1e-5, atol=5e-6, equal_nan=True)
    if not mode:
        assert whole.loc[0, "DENOM"] != whole.loc[0, "ALLELE_CT"]
    if "no-mean-imputation" in mode:
        assert whole.loc[1, "DENOM"] == 0
        assert pd.isna(whole.loc[1, "SCORE1_AVG"])
    if mode == "no-mean-imputation":
        pheno, cov = tmp_path / "pheno.tsv", tmp_path / "cov.tsv"
        samples[["IID", "case"]].to_csv(pheno, sep="\t", index=False)
        samples[["IID", "age"]].to_csv(cov, sep="\t", index=False)
        memory = gl.evaluate_prs(split, scores=["SCORE1_SUM"], traits={"case": "binary"},
                                 covars=["age"], phenotypes=pheno, covariates=cov)
        capsys.readouterr()
        assert main(["analysis", "evaluate-prs", "--data", prefix + ".sscore", "--scores", "SCORE1_SUM",
                     "--traits", '{"case":"binary"}', "--phenotypes", str(pheno), "--covariates", str(cov),
                     "--covars", "age", "--out", str(tmp_path / "results"), "--quiet"]) == 0
        outputs = json.loads(capsys.readouterr().out)["outputs"]
        pd.testing.assert_frame_equal(pd.read_csv(outputs["metrics"], sep="\t"), memory.metrics, check_dtype=False)
        pd.testing.assert_frame_equal(pd.read_csv(outputs["roc"], sep="\t"), memory.roc, check_dtype=False)
        assert memory.metrics.N.iloc[0] == len(samples) - 1
        assert memory.metrics.R2_TYPE.iloc[0] == "nagelkerke"


def test_zero_denominator_only_excludes_unobserved_plink_scores(samples):
    data = samples.rename(columns={"x": "SCORE1_SUM"}).assign(DENOM=2)
    data.loc[0, ["SCORE1_SUM", "DENOM"]] = [-1000, 0]
    data.loc[1, "SCORE1_SUM"] = 0
    args = dict(scores=["SCORE1_SUM"], traits={"height": "quantitative"}, groups=3)
    result = gl.evaluate_prs(data, **args)
    observed = gl.evaluate_prs(data.iloc[1:], **args)
    assert result.metrics.N.iloc[0] == len(data) - 1
    assert result.metrics.N_MISSING.iloc[0] == 1
    assert result.metrics.BETA.iloc[0] == pytest.approx(observed.metrics.BETA.iloc[0])
    pd.testing.assert_frame_equal(result.quantiles, observed.quantiles)
    generic = gl.evaluate_prs(data, scores=["age"], traits={"height": "quantitative"})
    assert generic.metrics.N.iloc[0] == len(data)
    assert generic.metrics.R2_TYPE.iloc[0] == "ordinary"


def test_quantile_contrasts_match_independent_r():
    # Independent type=7 quantiles and relevelled factor models in prs_reference.R.
    i = np.arange(1, 61)
    x, age = i // 2, i*7 % 13
    frame = pd.DataFrame(dict(IID=i, x=x, age=age, case=(i*11 % 23 > 11).astype(int),
                              y=20 + 1.4*x + .3*age + i*5 % 9))
    frame.loc[3, "y"] = np.nan
    options = dict(scores=["x"], covars=["age"], traits={"y": "quantitative", "case": "binary"},
                   probabilities=[0, .1, .9, 1], reference_group=2)
    q = gl.evaluate_prs(frame, **options).quantiles
    pd.testing.assert_frame_equal(q, gl.evaluate_prs(frame, standardize=False, **options).quantiles)
    quant, binary = [q.loc[q.TRAIT == t].set_index("GROUP") for t in ("y", "case")]
    assert quant.N.tolist() == [6, 48, 5]
    assert binary.N.tolist() == [7, 48, 5]
    assert binary.N_CASE.tolist() == [3, 23, 3]
    assert binary.CASE_FRACTION.tolist() == pytest.approx([3/7, 23/48, 3/5])
    assert binary.CASE_SHARE.tolist() == pytest.approx([3/29, 23/29, 3/29])
    for table in (quant, binary):
        assert table.LOWER.tolist() == [0, 3, 27] and table.UPPER.tolist() == [3, 27, 30]
        assert table.Q_LOW.tolist() == [0, .1, .9] and table.Q_HIGH.tolist() == [.1, .9, 1]
        assert table.EFFECT_STATUS.tolist() == ["estimated", "reference", "estimated"]
    cols = ["EFFECT", "CI_L", "CI_U"]
    np.testing.assert_allclose(quant.loc[[1, 3], cols], [
        [-18.2830109918, -26.5933239724, -9.9726980112], [18.4571131901, 9.4375586994, 27.4766676809]])
    np.testing.assert_allclose(binary.loc[[1, 3], cols], [
        [.8105109243, .1633259927, 4.0221886761], [1.6185444998, .2474088387, 10.5884911440]], rtol=1e-5)


@pytest.mark.parametrize("pure_class", [0, 1])
def test_quantile_separation_preserves_metrics_roc_and_counts(samples, pure_class):
    samples.loc[samples.x <= 15, "case"] = pure_class
    options = dict(scores=["x"], traits={"case": "binary"})
    expected = gl.evaluate_prs(samples, **options)
    r = gl.evaluate_prs(samples, groups=4, **options)
    pd.testing.assert_frame_equal(r.metrics, expected.metrics)
    pd.testing.assert_frame_equal(r.roc, expected.roc)
    q = r.quantiles
    assert q.EFFECT_STATUS.eq("separation").all() and q.EFFECT.isna().all()
    assert q.loc[0, "CASE_FRACTION"] == pure_class
    assert q.N_CASE.sum() == samples.case.sum()
    assert q.CASE_SHARE.sum() == pytest.approx(1)


@pytest.mark.parametrize("ref", [1, 2])
def test_empty_quantiles_use_shared_cutpoints(samples, ref):
    samples.loc[(samples.x > 15) & (samples.x <= 30), "case"] = np.nan
    r = gl.evaluate_prs(samples, scores=["x"], traits={"case": "binary"}, groups=4, reference_group=ref)
    q = r.quantiles
    assert q.N.tolist() == [15, 0, 15, 15]
    assert q.N_CASE.iloc[1] == 0 and np.isnan(q.CASE_FRACTION.iloc[1]) and q.CASE_SHARE.iloc[1] == 0
    if ref == 2:
        assert q.EFFECT_STATUS.eq("empty_reference").all() and q.OR.isna().all()
    else:
        assert q.EFFECT_STATUS.tolist() == ["reference", "empty_group", "estimated", "estimated"]
        assert q.EFFECT.notna().tolist() == [True, False, True, True]
