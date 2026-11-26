"""Run the published chicken and Arabidopsis workflows offline."""

import json
import socket
from hashlib import sha256
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
WORKFLOWS = ROOT / "examples" / "workflows"
DATA = WORKFLOWS / "non_human_data"


def _species_warnings(study):
    return [record["message"] for record in study.log.records
            if record["level"] == "warning" and "Possible non-human coordinates" in record["message"]]


def test_load_warns_on_chicken_chromosomes_before_qc(capsys):
    import gwaslab_agent as gl

    source = DATA / "chicken-en2.tsv"
    study = gl.load(source, fmt="gwaslab", verbose=False)
    warnings = _species_warnings(study)
    assert len(warnings) == 1 and "25 rows on Z" in warnings[0]
    assert "Specify species= and build=" in capsys.readouterr().out
    assert study.species == "homo sapiens"
    assert study.data["CHR"].eq("Z").sum() == 25

    for species, build in (("gallus gallus", "GRCg6a"), ("homo sapiens", "GRCh38")):
        declared = gl.load(source, fmt="gwaslab", species=species, build=build, verbose=False)
        assert declared.species == species
        assert not _species_warnings(declared)


def test_load_leaves_numeric_chromosome_inputs_unclassified():
    import gwaslab_agent as gl

    for source, options in (
        (DATA / "arabidopsis-ft10.csv.gz", {"sep": ",", "snpid": "snp_id", "p": "p_value"}),
        (ROOT / "test" / "ref" / "bbj_t2d_hm3_chr7_variants.txt.gz", {"nrows": 200, "build": "GRCh37"}),
    ):
        study = gl.load(source, fmt="gwaslab", verbose=False, **options)
        assert study.species == "homo sapiens"
        assert not _species_warnings(study)


@pytest.mark.parametrize("labels,evidence", [
    (["z", "chrz", "chrW"], "3 rows on Z/W"),
    (["chrNC_006126.5"], "non-human RefSeq accession NC_006126.5"),
    (["NC_000001.11", "NC_012920.1", "chrW", "CHRZ", "99", "NC_006126", "NC_006126.99"], None),
])
def test_sumstats_uses_only_specific_non_human_labels(labels, evidence):
    import gwaslab_agent as gl

    table = pd.DataFrame({"CHR": labels, "POS": range(1, len(labels) + 1), "P": 0.01})
    study = gl.Sumstats(table, fmt="gwaslab", verbose=False)
    warnings = _species_warnings(study)
    if evidence is None:
        assert not warnings
    else:
        assert len(warnings) == 1 and evidence in warnings[0]


@pytest.mark.extra("matplotlib")
def test_non_human_workflows_use_real_data_offline(tmp_path, monkeypatch):
    import gwaslab_agent as gl
    from gwaslab_agent.io.formats.regional import read_gene_table
    from gwaslab_agent.schema.region import parse_region

    connect = socket.socket.connect

    def offline(sock, address):
        if sock.family in (socket.AF_INET, socket.AF_INET6):
            pytest.fail(f"Unexpected network connection to {address}")
        return connect(sock, address)

    monkeypatch.setattr(socket.socket, "connect", offline)
    monkeypatch.syspath_prepend(str(WORKFLOWS))
    monkeypatch.chdir(tmp_path)
    from non_human import main

    main(["--out-dir", str(tmp_path)])

    chicken_dir = tmp_path / "chicken"
    chicken = gl.load(chicken_dir / "qc.gsf", verbose=False)
    assert (chicken.species, chicken.build) == ("gallus gallus", "46")
    assert chicken.data["CHR"].value_counts().to_dict() == {29: 25, 24: 1}
    region = pd.read_table(chicken_dir / "region.tsv")
    assert len(region) == 22 and set(region["CHR"]) == {29}
    assert region["POS"].between(10_000_000, 13_200_000).all()
    leads = pd.read_table(chicken_dir / "leads.tsv")
    assert list(leads["rsID"]) == ["rs16131724"]
    assert leads["P"].item() == pytest.approx(2.36e-7, rel=1e-12, abs=0)

    chicken_report = json.loads((chicken_dir / "run.json").read_text())
    assert chicken_report["build"] == "GRCg6a"
    assert chicken_report["before_qc"] == chicken_report["after_qc"] == 26
    assert chicken_report["region_variants"] == len(region)
    gtf = DATA / "chicken-GRCg6a-ensembl104-Z.gtf"
    bounds = parse_region(chicken_report["region"], chicken.species)
    genes = read_gene_table(gtf, bounds, species=chicken.species, protein_coding_only=True)
    assert "PRLR" in set(genes["name"])

    arabidopsis_dir = tmp_path / "arabidopsis"
    arabidopsis = gl.load(arabidopsis_dir / "qc.gsf", verbose=False)
    assert (arabidopsis.species, arabidopsis.build) == ("arabidopsis thaliana", "91")
    assert len(arabidopsis.data) == 45_841 and set(arabidopsis.data["CHR"]) == set(range(1, 6))
    raw = pd.read_csv(DATA / "arabidopsis-ft10.csv.gz").set_index("snp_id").sort_index()
    checkpoint = arabidopsis.data.set_index("SNPID").sort_index()
    pd.testing.assert_series_equal(
        checkpoint["P"], raw["p_value"], check_names=False, check_index_type=False,
        check_exact=False, rtol=1e-12, atol=0,
    )
    assert checkpoint["GWAS_hit"].eq(0).all()
    top = pd.read_table(arabidopsis_dir / "top-variants.tsv")
    assert len(top) == 10 and top["P"].is_monotonic_increasing
    assert (top.iloc[0]["CHR"], top.iloc[0]["POS"]) == (1, 7_853_175)
    assert top.iloc[0]["P"] == pytest.approx(1.323578024212717e-7, rel=1e-12, abs=0)
    arabidopsis_report = json.loads((arabidopsis_dir / "run.json").read_text())
    assert arabidopsis_report["build"] == "TAIR10"
    assert arabidopsis_report["before_qc"] == arabidopsis_report["after_qc"] == 45_841
    assert arabidopsis_report["reported_hits"] == 0

    for report in (chicken_report, arabidopsis_report):
        for inp in report["inputs"]:
            assert inp["sha256"] == sha256((DATA / inp["file"]).read_bytes()).hexdigest()
    for png in (chicken_dir / "region.png", arabidopsis_dir / "manhattan-qq.png"):
        assert png.read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
