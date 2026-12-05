"""Local PGS Catalog scores use the same PLINK 2 engine as PRS."""

import json

import pytest

import gwaslab_agent as gl
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.process import run_process
from gwaslab_agent.io import read_table


def _catalog(path, rows, *, build="GRCh38", extra=""):
    path.write_text(
        "###PGS CATALOG SCORING FILE\n#format_version=2.0\n#pgs_id=PGS000001\n"
        f"#genome_build={build}\n#weight_type=beta\n"
        f"chr_name\tchr_position\teffect_allele\tother_allele\teffect_weight{extra}\n{rows}"
    )
    return path


@pytest.fixture
def target_vcf(tmp_path):
    path = tmp_path / "target with spaces.vcf"
    path.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422,assembly=GRCh38>\n"
        "##contig=<ID=chr2,length=242193529,assembly=GRCh38>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t001\tNA\t003\n"
        "chr1\t101\trs1\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/1\t1/1\n"
        "chr2\t101\trs2\tC\tT\t.\tPASS\t.\tGT\t1/1\t0/1\t0/0\n"
    )
    return path


def _target(source, tmp_path, kind):
    if kind == "vcf":
        return source
    prefix = tmp_path / f"target {kind}"
    flag = ["--make-bed"] if kind == "bfile" else ["--make-pgen", "vzs"]
    run_process(["plink2", "--vcf", str(source), *flag, "--out", str(prefix), "--threads", "1"], check=True)
    return prefix


def _check_scores(table):
    assert table.set_index(next(column for column in ("#IID", "IID") if column in table))["SCORE1_SUM"].to_dict() == {
        "001": pytest.approx(-0.25), "NA": pytest.approx(0.375), "003": pytest.approx(1.0),
    }


@pytest.mark.tool("plink2")
@pytest.mark.parametrize("kind", ["bfile", "pfile", "vcf"])
def test_catalog_scores_match_hand_calculation(tmp_path, target_vcf, kind):
    score = _catalog(tmp_path / "model.tsv", "1\t101\tg\ta\t0.5\nchr2\t101\tT\t\t-0.125\n")
    target = _target(target_vcf, tmp_path, kind)
    out = tmp_path / "out.parquet"
    result = gl.score_pgs(score, target_build="GRCh38", **{kind: target}, out=out)
    _check_scores(result)
    _check_scores(read_table(out))


@pytest.mark.tool("plink2")
def test_score_pgs_cli(tmp_path, target_vcf, capsys):
    from gwaslab_agent_cli.v5 import main

    score = _catalog(tmp_path / "model.tsv", "1\t101\tG\tA\t0.5\n2\t101\tT\tC\t-0.125\n")
    prefix = _target(target_vcf, tmp_path, "bfile")
    out = tmp_path / "out.tsv"
    assert main(["analysis", "score-pgs", "--path", str(score), "--target-build", "38",
                 "--bfile", str(prefix), "--out", str(out), "--quiet"]) == 0
    assert json.loads(capsys.readouterr().out)["outputs"]["out"] == str(out)
    _check_scores(read_table(out, dtype={"IID": "string", "#IID": "string"}, keep_default_na=False))


def _validate(path, *, target_build, bfile=None, vcf=None, allow_partial=False):
    """Run the Catalog checks of score_pgs without the op's up-front plink2 requirement.

    The op wrapper checks ``requires`` before the function runs, so these input checks are
    called at L2, where they run before PLINK; tests that score genotypes keep the tool mark.
    """
    from gwaslab_agent.analysis.pgs import score_catalog_file
    from gwaslab_agent.common.log import Log

    return score_catalog_file(path, target_build=target_build, score_build=None, bfile=bfile, pfile=None,
                              vcf=vcf, allow_partial=allow_partial, log=Log(verbose=False))


def test_score_build_and_non_additive_fail_before_plink(tmp_path, target_vcf, monkeypatch):
    import gwaslab_agent.analysis.pgs as pgs

    def unexpected(*args, **kwargs):
        pytest.fail("PLINK was called before validating the model")

    monkeypatch.setattr(pgs, "_score_fileset", unexpected)
    score = _catalog(tmp_path / "model.tsv", "1\t101\tG\tA\t0.5\tTrue\n", extra="\tis_dominant")
    with pytest.raises(InputError, match="conflicts"):
        _validate(score, target_build="19", vcf=target_vcf)
    with pytest.raises(InputError, match="is_dominant"):
        _validate(score, target_build="38", vcf=target_vcf)
    score = _catalog(score, "1\t101\tG\tA\t0.5\n", build="GRCh37")
    with pytest.raises(InputError, match="Conflicting build"):
        _validate(score, target_build="19", vcf=target_vcf)


@pytest.mark.tool("plink2")
def test_partial_matching_is_explicit_and_zero_matches_always_fail(tmp_path, target_vcf):
    target = _target(target_vcf, tmp_path, "bfile")
    path = _catalog(tmp_path / "model.tsv", "1\t101\tG\tA\t0.5\n\t\tC\tG\t1\n2\t102\tT\tC\t1\n")
    with pytest.raises(InputError, match="1 missing coordinates, 1 unmatched"):
        gl.score_pgs(path, target_build="38", bfile=target)
    result = gl.score_pgs(path, target_build="38", bfile=target, allow_partial=True)
    assert sorted(result["SCORE1_SUM"]) == [0, 0.5, 1]
    _catalog(path, "1\t101\tG\tA\t0.5\n1\t101\tG\tA\t0.2\n")
    with pytest.raises(InputError, match="0/2 matched.*2 ambiguous"):
        gl.score_pgs(path, target_build="38", bfile=target, allow_partial=True)


@pytest.mark.tool("plink2")
def test_score_pgs_uses_observed_dosages(tmp_path, target_vcf):
    target_vcf.write_text(target_vcf.read_text().replace("0/0\t0/1\t1/1", "./.\t0/1\t1/1"))
    score = _catalog(tmp_path / "model.tsv", "1\t101\tG\tA\t0.5\n2\t101\tT\tC\t-0.125\n")
    scores = gl.score_pgs(score, target_build="38", vcf=target_vcf).set_index("#IID")
    assert scores.loc["001", "SCORE1_SUM"] == -0.25
    assert scores.loc["001", "DENOM"] == 2
    assert scores.loc["003", "DENOM"] == 4


def test_duplicate_target_id_is_ambiguous_even_outside_the_score(tmp_path):
    import pandas as pd

    from gwaslab_agent.analysis.pgs import _match_score_rows
    from gwaslab_agent.common.log import Log

    path = _catalog(tmp_path / "model.tsv", "1\t101\tG\tA\t0.5\n2\t101\tT\tC\t-0.125\n")
    score = gl.io.read_score(path)
    target = pd.DataFrame({
        "CHR": [1, 2, 3], "POS": [101, 101, 101], "ID": ["rs1", "rs2", "rs1"],
        "COUNTED_ALLELE": ["G", "T", "G"], "OTHER_ALLELE": ["A", "C", "A"],
        "REF": ["A", "C", "A"], "ALTS": [("G",), ("T",), ("G",)],
    })
    model = _match_score_rows(score.data, target, allow_partial=True, log=Log())
    assert model["ID"].tolist() == ["rs2"]


@pytest.mark.tool("plink2")
def test_legacy_sumstats_prs_uses_shared_score_runner(tmp_path, target_vcf):
    import pandas as pd

    target_vcf.write_text(target_vcf.read_text().replace("\t001\tNA\t003\n", "\ts1\ts2\ts3\n"))
    prefix = _target(target_vcf, tmp_path, "bfile")
    effects = gl.Sumstats(
        pd.DataFrame({"CHR": [1, 2], "POS": [101, 101], "EA": ["G", "T"],
                      "NEA": ["A", "C"], "BETA": [0.5, -0.125]}),
        fmt="gwaslab", build="38", verbose=False,
    )
    result = effects.calculate_prs(bfile=str(prefix), mode="no-mean-imputation")
    assert result["SCORE1_SUM"].tolist() == [-0.25, 0.375, 1.0]



@pytest.mark.parametrize("partial", [False, True])
def test_truncated_catalog_rejected_before_matching(tmp_path, partial):
    path = _catalog(tmp_path / "model.tsv", "1\t101\tG\tA\t0.5\n")
    path.write_text(path.read_text().replace("#weight_type", "#variants_number=2\n#weight_type"))
    with pytest.raises(InputError, match="variants_number.*1 scoring rows"):
        _validate(path, target_build="38", bfile=tmp_path / "unused", allow_partial=partial)


@pytest.mark.tool("plink2")
def test_prs_matching_ambiguity_and_id_alleles(target_vcf):
    import pandas as pd

    original = target_vcf.read_text()
    row = next(s for s in original.splitlines() if s.startswith("chr1\t"))
    target_vcf.write_text(original.replace(row, row + "\n" + row.replace("rs1", "alias")))
    data = pd.DataFrame({"CHR": [1, 2], "POS": [101, 101], "EA": ["G", "T"], "NEA": ["A", "C"],
                         "rsID": ["rs1", "rs2"], "BETA": [2., .5]})

    def score(data, **opts):
        study = gl.Sumstats(data, fmt="gwaslab", build="38", verbose=False)
        return study.calculate_prs(vcf=str(target_vcf), **opts)["SCORE1_SUM"].tolist()

    assert score(data, mode="no-mean-imputation") == [1., .5, 0.]
    data.loc[0, "NEA"] = "T"
    assert score(data, mode="no-mean-imputation", id_to_use="rsID") == [1., .5, 0.]
    data.loc[0, "NEA"] = "A"
    target_vcf.write_text(original.replace(row, row + "\n" + row.replace("101", "150")))
    with pytest.raises(InputError, match="Duplicate target ID"):
        score(data, mode="no-mean-imputation")
    assert score(data, mode="ignore-dup-ids no-mean-imputation") == [1., .5, 0.]
    with pytest.raises(InputError, match="SE"):
        score(data, mode="se")



@pytest.mark.tool("plink2")
def test_se_only_model_with_pgen_id_match(tmp_path, target_vcf):
    import pandas as pd

    target = _target(target_vcf, tmp_path, "pfile")
    study = gl.Sumstats(pd.DataFrame({"CHR": [1, 2], "rsID": ["rs1", "rs2"],
                                     "EA": ["G", "T"], "SE": [.3, .4]}),
                        fmt="gwaslab", build="38", verbose=False)
    result = study.calculate_prs(pfile=str(target), id_to_use="rsID",
                                 mode="se no-mean-imputation cols=scoreavgs,denom")
    assert result.SCORE1_SUM.tolist() == pytest.approx([.8, .5, .6])
    assert result.DENOM.tolist() == [4, 4, 4]
