"""Regression checks through the public GWAS Catalog operations."""

from types import SimpleNamespace

import pandas as pd
import pytest

import gwaslab_agent as gl
from gwaslab_agent.common.download import NetworkError
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.reference.gwascatalog import client as catalog_module


def _response(items=(), *, page=0, pages=1, total=None, status=200):
    payload = {
        "_embedded": {"associations": list(items)},
        "page": {"number": page, "totalPages": pages,
                 "totalElements": len(items) if total is None else total},
    }
    return SimpleNamespace(status_code=status, url="https://www.ebi.ac.uk/gwas/rest/api/v2/associations",
                           json=lambda: payload)


def _sumstats():
    return gl.Sumstats(pd.DataFrame({
        "rsID": ["rs1", "rs2", "rs2", "rs3", "rs4"],
        "CHR": [1, 1, 1, 1, 1],
        "POS": [1000000, 3000000, 3000000, 6000000, 9000000],
        "EA": ["A", "A", "G", "A", "A"],
        "NEA": ["G", "G", "A", "G", "G"],
        "P": [1e-10] * 5,
    }), fmt="gwaslab", build="38", verbose=False)


def _association(association_id, rsid, allele, beta, trait):
    return {
        "association_id": association_id,
        "snp_effect_allele": [f"{rsid}-{allele}"],
        "snp_allele": [{"rs_id": rsid, "effect_allele": allele}],
        "multi_snp_haplotype": False,
        "snp_interaction": False,
        "beta": beta,
        "p_value": 1e-10,
        "locations": ["1:1000000"],
        "efo_traits": [{"efo_id": "EFO_1", "efo_trait": trait}],
        "reported_trait": trait,
        "accession_id": "GCST000001",
        "mapped_genes": ["GENE1"],
    }


@pytest.fixture(autouse=True)
def _fast_requests(monkeypatch):
    monkeypatch.setattr(catalog_module.time, "sleep", lambda _: None)


@pytest.mark.parametrize("fail_after_first_page", [False, True])
def test_novelty_never_uses_a_failed_catalog_lookup(monkeypatch, tmp_path, fail_after_first_page):
    calls = []

    def get(url, *, params, **kwargs):
        calls.append(params["page"])
        if fail_after_first_page and params["page"] == 0:
            return _response([_association(1, "rs1", "A", 0.2, "Trait A")], pages=2, total=2)
        raise NetworkError("simulated timeout")

    monkeypatch.setattr(catalog_module, "http_get", get)
    output = tmp_path / "novelty.tsv"
    with pytest.raises(NetworkError, match="simulated timeout"):
        _sumstats().get_novel(efo=["MONDO_0005148"], if_get_lead=False, cache_dir=tmp_path, out=output)
    assert calls == ([0, 1, 1, 1] if fail_after_first_page else [0, 0, 0])
    assert list(tmp_path.iterdir()) == []


def test_novelty_rejects_outdated_trait_id(monkeypatch, tmp_path):
    def get(url, **kwargs):
        if url.endswith("/efo-traits/EFO_0001360"):
            return _response(status=404)
        return _response()

    monkeypatch.setattr(catalog_module, "http_get", get)
    with pytest.raises(InputError, match="EFO_0001360"):
        _sumstats().get_novel(efo=["EFO_0001360"], if_get_lead=False, cache_dir=tmp_path)
    assert list(tmp_path.iterdir()) == []


def test_novelty_requires_the_input_genome_build(monkeypatch):
    def get(*args, **kwargs):
        pytest.fail("An input with unknown genome build made a Catalog request")

    monkeypatch.setattr(catalog_module, "http_get", get)
    sumstats = _sumstats()
    sumstats.build = "99"
    with pytest.raises(InputError, match="explicit GRCh37 or GRCh38"):
        sumstats.get_novel(efo=["MONDO_0005148"], if_get_lead=False)


def test_trait_lookup_returns_grch38_sumstats_from_v2(monkeypatch):
    requested = []

    def get(url, **kwargs):
        requested.append(url)
        association = _association(1, "rs1", "G", "2.5e-3 unit decrease", "Trait A")
        association.update(ci_lower=0.001, ci_upper=0.003)
        return _response([association])

    monkeypatch.setattr(catalog_module, "http_get", get)
    result = gl.gwascatalog_trait("MONDO_0005148", use_cache=False, verbose=False)
    assert len(requested) == 1 and requested[0].endswith("/v2/associations")
    assert result.build == "38"
    assert result.data.iloc[0][["SNPID", "CHR", "POS", "BETA", "MAPPED_GENES"]].tolist() == [
        "rs1", 1, 1000000, -0.0025, "GENE1",
    ]
    assert result.data.columns.is_unique
    assert result.data.iloc[0][["BETA_TEXT", "BETA_UNIT", "CI_LOWER"]].tolist() == [
        "2.5e-3 unit decrease", "unit", 0.001,
    ]
    assert pd.isna(result.data.iloc[0]["BETA_95L"])


def test_gcv2_summary_keeps_whole_rows_and_aligns_to_input_alleles(monkeypatch, tmp_path):
    queries = []
    hits = {
        "rs1": [_association(1, "rs1", "G", "-", "Trait A"),
                _association(2, "rs1", "G", 0.3, "Trait B")],
        "rs2": [_association(3, "rs2", "G", "0.4 unit increase", "Trait C")],
        "rs3": [_association(4, "rs3", "?", 0.5, "Trait D")],
        "rs4": [],
    }

    hits["rs2"][0]["locations"] = ["1:3000000"]

    def get(url, *, params, **kwargs):
        queries.append(params["rs_id"])
        return _response(hits[params["rs_id"]])

    monkeypatch.setattr(catalog_module, "http_get", get)
    sumstats = _sumstats()
    summary = sumstats.get_associations()
    assert queries == ["rs1", "rs2", "rs3", "rs4"]
    assert len(summary) == len(sumstats.data)
    assert len(sumstats.associations) == 4
    assert summary.loc[0, "associationId_GCV2"] == 1
    assert summary.loc[0, "efo_traits_GCV2"] == "Trait A"
    assert pd.isna(summary.loc[0, "BETA_GCV2"])
    assert summary.loc[[1, 2], "BETA_GCV2"].tolist() == [0.4, 0.4]
    assert summary["GC_Beta_GL_EA"].isna().all()
    assert summary.loc[1, "BETA_UNIT_GCV2"] == "unit"
    evidence = tmp_path / "alignment.tsv"
    records = [_evidence(association_id=3, rs_id="rs2", position=3000000, input_ea=ea, input_nea=nea)
               for ea, nea in (("A", "G"), ("G", "A"))]
    pd.DataFrame(records).to_csv(evidence, sep="\t", index=False)

    projected = sumstats.get_associations(
        alignment_evidence=evidence, gcv2_columns=["BETA_GCV2", "GC_Beta_GL_EA"],
    )
    assert "rsID_GCV2" not in projected
    assert projected.loc[[1, 2], "GC_Beta_GL_EA"].tolist() == [-0.4, 0.4]


def test_gcv2_associations_with_requested_metadata(monkeypatch):
    def get(url, *, params, **kwargs):
        if url.endswith("/studies/GCST000001"):
            return SimpleNamespace(status_code=200, json=lambda: {
                "accession_id": "GCST000001", "cohort": ["UKB"], "initial_sample_size": "1 cohort",
            })
        if url.endswith("/single-nucleotide-polymorphisms/rs1"):
            return SimpleNamespace(status_code=200, json=lambda: {"functional_class": "intron_variant"})
        return _response([_association(1, "rs1", "G", 0.3, "Trait A")])

    monkeypatch.setattr(catalog_module, "http_get", get)
    sumstats = _sumstats()
    sumstats.data = sumstats.data.iloc[:1]
    summary = sumstats.get_associations(fetch_metadata=True)
    assert summary.iloc[0][["cohort_GCV2", "functionalClass_GCV2", "trait_ids_GCV2"]].tolist() == [
        "UKB", "intron_variant", "EFO_1",
    ]


def _evidence(**changes):
    return {
        "association_id": 7, "accession_id": "GCST000001", "rs_id": "rs1",
        "chromosome": 1, "position": 1000000, "catalog_ea": "G", "catalog_nea": "A",
        "input_ea": "A", "input_nea": "G", "strand_relation": "same",
        "effect_model": "additive_per_allele", "source": "verified study methods and harmonised alleles",
        **changes,
    }


@pytest.mark.parametrize("gcv2", [True, False])
def test_reported_effects_preserve_catalog_units_and_distinguish_beta_from_or(monkeypatch, gcv2):
    beta = _association(221394146, "rs1050316", "?", "0.047695 unit decrease", "protein amount")
    beta.update(ci_lower=0.037, ci_upper=0.058, range="[0.037-0.058]", risk_frequency="NR")
    odds = _association(6161, "rs380390", "C", "-", "macular degeneration")
    odds.update(or_value="4.6", or_per_copy_num=4.6, ci_lower=2.0, ci_upper=11.0, range="[2.0-11]",
                risk_frequency="0.70 (HapMap CEU)")
    cases = {"rs1050316": beta, "rs380390": odds}
    monkeypatch.setattr(catalog_module, "http_get", lambda url, params, **kwargs: _response([cases[params["rs_id"]]]))
    sumstats = gl.Sumstats(pd.DataFrame({"rsID": list(cases), "EA": ["A", "G"], "NEA": ["G", "C"]}),
                           fmt="gwaslab", build="38", verbose=False)

    table = sumstats.get_associations(use_gcv2_format=gcv2)
    col = (lambda name: f"{name}_GCV2") if gcv2 else (lambda name: name)
    beta_col, unit_col = ("BETA_GCV2", "BETA_UNIT_GCV2") if gcv2 else ("Beta", "Unit")
    assert table.loc[0, beta_col] == -0.047695
    assert table.loc[0, unit_col] == "unit"
    assert table.loc[0, col("BETA_TEXT")] == "0.047695 unit decrease"
    assert table.loc[0, col("CI_LOWER")] == 0.037
    assert pd.isna(table.loc[0, col("BETA_95L")])
    assert pd.isna(table.loc[1, beta_col])
    assert table.loc[1, col("OR")] == 4.6
    assert table.loc[1, col("OR_95L")] == 2.0
    assert table.loc[1, col("OR_95U")] == 11.0
    assert table.loc[1, col("RAF_TEXT")] == "0.70 (HapMap CEU)"
    assert table["GC_Beta_GL_EA"].isna().all()
    assert table["GC_OR_GL_EA"].isna().all()


@pytest.mark.parametrize("changes, expected, status", [
    ({}, 0.4, "swapped_effect_allele"),
    ({"input_ea": "G", "input_nea": "A"}, -0.4, "same_effect_allele"),
    ({"input_ea": "T", "input_nea": "C", "strand_relation": "reverse"}, 0.4, "swapped_effect_allele"),
    ({"accession_id": "GCST000002"}, None, "evidence_mismatch"),
    ({"position": 2000000}, None, "evidence_mismatch"),
    ({"catalog_ea": "A", "catalog_nea": "G"}, None, "evidence_mismatch"),
    ({"effect_model": "dominant"}, None, "unsupported_model"),
])
def test_catalog_alignment_needs_matching_study_alleles_and_model(monkeypatch, tmp_path, changes, expected, status):
    association = _association(7, "rs1", "G", "0.4 cm decrease", "Height")
    association.update(ci_lower=-0.6, ci_upper=-0.2)
    monkeypatch.setattr(catalog_module, "http_get", lambda *args, **kwargs: _response([association]))
    record = _evidence(**changes)
    evidence = tmp_path / "alignment.tsv"
    pd.DataFrame([record]).to_csv(evidence, sep="\t", index=False)
    sumstats = gl.Sumstats(pd.DataFrame({
        "rsID": ["rs1"], "CHR": [1], "POS": [1000000], "EA": [record["input_ea"]], "NEA": [record["input_nea"]],
    }), fmt="gwaslab", build="38", verbose=False)

    row = sumstats.get_associations(alignment_evidence=evidence).iloc[0]
    assert row["BETA_GCV2"] == -0.4
    assert row["BETA_UNIT_GCV2"] == "cm"
    assert row["GC_Alignment_Status"] == status
    if expected is None:
        assert pd.isna(row["GC_Beta_GL_EA"])
    else:
        assert row["GC_Beta_GL_EA"] == expected
        interval = (0.2, 0.6) if expected > 0 else (-0.6, -0.2)
        assert (row["GC_Beta_95L_GL_EA"], row["GC_Beta_95U_GL_EA"]) == interval


def test_palindromic_snp_requires_strand_evidence_and_inverts_or_bounds(monkeypatch, tmp_path):
    association = _association(7, "rs1", "T", "-", "Trait")
    association.update(or_value="2", ci_lower=1.25, ci_upper=4.0)
    monkeypatch.setattr(catalog_module, "http_get", lambda *args, **kwargs: _response([association]))
    sumstats = gl.Sumstats(pd.DataFrame({
        "rsID": ["rs1"], "CHR": [1], "POS": [1000000], "EA": ["A"], "NEA": ["T"],
    }), fmt="gwaslab", build="38", verbose=False)
    assert pd.isna(sumstats.get_associations().loc[0, "GC_OR_GL_EA"])

    evidence = tmp_path / "alignment.tsv"
    for strand, ratio, bounds in (("same", 0.5, (0.25, 0.8)), ("reverse", 2, (1.25, 4.0))):
        record = _evidence(catalog_ea="T", catalog_nea="A", input_nea="T", strand_relation=strand)
        pd.DataFrame([record]).to_csv(evidence, sep="\t", index=False)
        row = sumstats.get_associations(alignment_evidence=evidence, use_gcv2_format=False).iloc[0]
        assert pd.isna(row["Beta"])
        assert row["GC_OR_GL_EA"] == ratio
        assert (row["GC_OR_95L_GL_EA"], row["GC_OR_95U_GL_EA"]) == bounds


@pytest.mark.parametrize("rows, message", [
    ([_evidence(source="")], "Invalid Catalog alignment evidence"),
    ([_evidence(), _evidence(strand_relation="reverse")], "Duplicate Catalog alignment evidence"),
])
def test_malformed_alignment_evidence_fails_before_catalog_request(monkeypatch, tmp_path, rows, message):
    def get(*args, **kwargs):
        pytest.fail("Invalid evidence should fail before a Catalog request")

    monkeypatch.setattr(catalog_module, "http_get", get)
    path = tmp_path / "alignment.tsv"
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    with pytest.raises(InputError, match=message):
        _sumstats().get_associations(alignment_evidence=path)


def test_catalog_alignment_cli_matches_python(monkeypatch, tmp_path, capsys):
    from gwaslab_agent_cli.v5 import main

    association = _association(7, "rs1", "G", "0.4 SD decrease", "Trait")
    association.update(ci_lower=-0.6, ci_upper=-0.2)
    monkeypatch.setattr(catalog_module, "http_get", lambda *args, **kwargs: _response([association]))
    input_path, evidence_path, output_path = (tmp_path / name for name in ("input.tsv", "evidence.tsv", "output.tsv"))
    pd.DataFrame({"rsID": ["rs1"], "CHR": [1], "POS": [1000000], "EA": ["A"], "NEA": ["G"]}).to_csv(
        input_path, sep="\t", index=False,
    )
    pd.DataFrame([_evidence()]).to_csv(evidence_path, sep="\t", index=False)
    sumstats = gl.Sumstats(str(input_path), fmt="gwaslab", build="38", verbose=False)
    expected = sumstats.get_associations(alignment_evidence=evidence_path)

    capsys.readouterr()
    code = main(["annotation", "get-associations", "--in", str(input_path), "--input-format", "gwaslab",
                 "--input-build", "38", "--alignment-evidence", str(evidence_path), "--out", str(output_path), "--quiet"])
    captured = capsys.readouterr()
    assert code == 0, captured.out + captured.err
    result = pd.read_csv(output_path, sep="\t")
    columns = ["BETA_GCV2", "BETA_UNIT_GCV2", "GC_Beta_GL_EA", "GC_Beta_95L_GL_EA", "GC_Beta_95U_GL_EA",
               "GC_Alignment_Status", "GC_Alignment_Source"]
    pd.testing.assert_frame_equal(result[columns], expected[columns])
