"""PGS Catalog scoring files preserve coordinate and weight declarations."""

import gzip

import pytest

from gwaslab_agent import io
from gwaslab_agent.common.errors import InputError


def test_original_score_keeps_weights_and_metadata(tmp_path):
    path = tmp_path / "catalog.data.gz"
    with gzip.open(path, "wt") as stream:
        stream.write(
            "###PGS CATALOG SCORING FILE\n#format_version=2.0\n#pgs_id=PGS000001\n"
            "#genome_build=GRCh37\n#weight_type=OR/HR\n#citation=Smith, 2020\n"
            "rsID\tchr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\tis_haplotype\n"
            "rs09\tchr1\t100\tA\tC\t-1.234567890123456e-6\tFalse\n"
            "rs01\t\t\tA;T\t\t0.2\tTrue\n"
        )
    score = io.read_score(path)
    assert isinstance(score, io.ScoreData)
    assert score.metadata["pgs_id"] == "PGS000001"
    assert score.metadata["original_build"] == "GRCh37"
    assert score.metadata["weight_type"] == "OR/HR"
    assert score.metadata["header"]["citation"] == "Smith, 2020"
    assert score.data["WEIGHT"].tolist() == [-1.234567890123456e-6, 0.2]
    assert score.data["rsID"].tolist() == ["rs09", "rs01"]
    assert score.data["is_haplotype"].tolist() == ["False", "True"]
    assert score.data["CHR"].isna().tolist() == [False, True]


def test_legacy_catalog_reference_allele_and_weight_type(tmp_path):
    path = tmp_path / "old.txt"
    path.write_text(
        "### PGS CATALOG SCORING FILE\n# PGS ID = PGS000002\n# Original Genome Build = hg38\n"
        "chr_name\tchr_position\teffect_allele\treference_allele\teffect_weight\tweight_type\n"
        "X\t101\tT\tG\t0.2\tbeta\n"
    )
    score = io.read_score(path)
    assert score.metadata["format_version"] == "1.0"
    assert score.metadata["weight_type"] == "beta"
    assert score.data.loc[0, ["CHR", "NEA"]].tolist() == [23, "G"]


def test_hmpos_uses_harmonized_coordinates_and_preserves_both_sources(tmp_path):
    path = tmp_path / "hmpos.tsv"
    path.write_text(
        "###PGS CATALOG SCORING FILE\n#genome_build=GRCh37\n#HmPOS_build=GRCh38\n"
        "rsID\tchr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\t"
        "hm_rsID\thm_chr\thm_pos\thm_inferOtherAllele\thm_source\n"
        "rs1\t1\t100\tA\tC\t0.1\trs2\t2\t110\tG\tliftover\n"
        "rs3\t3\t99\tT\t\t0.2\t\t\t\tG\t\n"
    )
    result = io.read_score(path, format="pgscatalog", build="hg38")
    assert result.metadata["original_build"] == "GRCh37"
    assert result.metadata["harmonized_build"] == "GRCh38"
    assert result.metadata["genomic"].build.code == "38"
    assert result.data.loc[0, ["CHR", "POS", "RSID", "NEA"]].tolist() == [2, 110, "rs2", "C"]
    assert result.data.loc[0, ["chr_name", "chr_position", "rsID"]].tolist() == ["1", "100", "rs1"]
    assert result.data.loc[1, ["CHR", "POS"]].isna().all()
    assert result.data.loc[1, "NEA"] == "G"
    with pytest.raises(InputError, match="Conflicting build"):
        io.read_score(path, build="GRCh37")


@pytest.mark.parametrize(("data", "error"), [
    ("A\tnan\n", "effect_weight"),
    ("A\tinf\n", "effect_weight"),
    ("A\t0.2\textra\n", "fields"),
    ("A\n", "fields"),
    ("", "no variant"),
])
def test_invalid_scoring_rows(tmp_path, data, error):
    path = tmp_path / "malformed.tsv"
    path.write_text("###PGS CATALOG SCORING FILE\neffect_allele\teffect_weight\n" + data)
    with pytest.raises(InputError, match=error):
        io.read_score(path)


def test_auto_detection_requires_catalog_header(tmp_path):
    path = tmp_path / "plain.tsv"
    path.write_text("effect_allele\teffect_weight\nA\t0.5\n")
    with pytest.raises(InputError, match="format="):
        io.read_score(path)
    assert io.read_score(path, format="pgscatalog").data["WEIGHT"].tolist() == [0.5]
