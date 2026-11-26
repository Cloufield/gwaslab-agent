"""Exercise the published GWASLab v5 workflow through its example entry point."""

import gzip
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "examples" / "workflows" / "end_to_end.py"


@pytest.fixture
def offline_workflow(tmp_path):
    # Load in both the example and the replay subprocesses. Fail on any Internet connection.
    (tmp_path / "sitecustomize.py").write_text(
        "import socket\n"
        "connect = socket.socket.connect\n"
        "def offline(self, address):\n"
        "    if self.family in (socket.AF_INET, socket.AF_INET6):\n"
        "        raise RuntimeError(f'Unexpected network connection to {address}')\n"
        "    return connect(self, address)\n"
        "socket.socket.connect = offline\n",
        encoding="utf-8",
    )
    env = {**os.environ, "PATH": os.defpath, "MPLCONFIGDIR": str(tmp_path / "matplotlib"),
           "PYTHONPATH": os.pathsep.join([str(tmp_path), str(ROOT / "src"), os.environ.get("PYTHONPATH", "")])}
    out = tmp_path / "demo"

    def run(*args):
        # about 60 s alone; allow for a loaded machine under pytest -n 8
        completed = subprocess.run([sys.executable, str(SCRIPT), "--out-dir", str(out), *args], cwd=tmp_path,
                                   env=env, capture_output=True, check=False, text=True, timeout=600)
        assert completed.returncode == 0, completed.stdout[-2500:] + completed.stderr[-2500:]
    return run, out


@pytest.mark.extra("matplotlib", "pysam")
@pytest.mark.manual_io
def test_default_workflow_uses_real_bbj_sumstats_offline(offline_workflow):
    import gwaslab_agent as gl

    run, out = offline_workflow
    run()
    report = json.loads((out / "run.json").read_text())
    assert report["source"] == "test/ref/bbj_t2d_hm3_chr7_variants.txt.gz"
    assert report["build"] == "GRCh37" and report["after_qc"] == 1_102_246
    assert report["inference"] == {
        "build": "GRCh37", "build_confidence": "high", "ancestry": "EAS", "closest_population": "JPT",
        "ancestry_panel": "PAN.hapmap3.hg19.EAF.core.tsv.gz", "log": "results/inference.log",
    }
    assert report["lead_count"] == 75
    assert report["novelty"] == {"window_kb": 1000, "reference_loci": 10, "within_reference": 10, "outside_reference": 65}
    assert report["cis_trans"] == {"window_kb": 50, "reference_genes": 7,
                                   "counts": {"Cis": 2, "Trans": 2, "NoReference": 1}}
    assert report["lead_rsid"] == "rs2233580" and report["locus_variants"] == 378
    assert report["ssf_valid"] and report["checkpoint_checksum"] == report["replay_checksum"]
    results = out / "results"
    inferred = gl.load(results / "t2d-qc.gsf", verbose=False)
    assert inferred.build == "19" and inferred.ancestry == "EAS"
    assert inferred.meta["gwaslab"]["genome_build_source"] == "infer"
    inference_log = (out / report["inference"]["log"]).read_text()
    assert "num_hg19" in inference_log and "FST_JPT" in inference_log
    lead = pd.read_csv(results / "locus-leads.tsv", sep="\t").iloc[0]
    assert (lead["rsID"], lead["GENE"], lead["EA"], lead["NEA"]) == ("rs2233580", "PAX4", "T", "C")
    assert lead["BETA"] == pytest.approx(0.2761)
    assert lead["EAF"] == pytest.approx(0.0919)
    leads = pd.read_table(results / "leads.tsv")
    novelty = pd.read_table(results / "novelty.tsv").set_index("SNPID")
    assert set(novelty.index) == set(leads["SNPID"])
    assert novelty["NOVEL"].value_counts().to_dict() == {False: 10, True: 65}
    pax4 = novelty.loc[report["lead"]]
    assert pax4["NOVEL"] and pd.isna(pax4["DISTANCE_TO_KNOWN"]) and pax4["LOCATION_OF_KNOWN"] == "NoneOnThisChr"
    assert novelty.loc["11:2858440_G_A", "DISTANCE_TO_KNOWN"] == 0

    genes = pd.read_table(out / "inputs" / "genes-grch37.tsv").set_index("TARGET_GENE")
    assert len(genes) == genes.index.nunique() == 7
    assert genes.loc["PAX4"].tolist() == ["ENSG00000106331", 7, 127250346, 127255982]
    classified = pd.read_table(results / "cis-trans.tsv")
    pairs = pd.read_table(out / "inputs" / "variant-gene-pairs.tsv")
    pd.testing.assert_frame_equal(classified[list(pairs.columns)], pairs)
    assert set(pairs["SNPID"]) <= set(leads["SNPID"])
    assert classified.set_index(["rsID", "TARGET_GENE"])["CIS/TRANS"].to_dict() == {
        ("rs2233580", "PAX4"): "Cis", ("rs2233580", "SND1"): "Cis", ("rs1182389", "PAX4"): "Trans",
        ("rs2237896", "PAX4"): "Trans", ("rs2237896", "KCNQ1"): "NoReference",
    }
    assert classified.loc[classified["TARGET_GENE"].eq("KCNQ1"), ["REF_CHR", "REF_START", "REF_END"]].isna().all().all()
    for model in ("abf", "susie"):
        fit = pd.read_csv(results / f"{model}.tsv", sep="\t")
        assert fit.loc[fit["PIP"].idxmax(), "SNPID"] == report["lead"]
    h2 = pd.read_csv(results / "h2.tsv", sep="\t").iloc[0]
    assert h2[["h2_obs", "h2_se", "Intercept", "Intercept_se"]].tolist() == pytest.approx(
        [0.10145015, 0.00656893, 1.10579006, 0.01143978], abs=1e-6
    )
    assert report["heritability"]["observed_h2"] == pytest.approx(h2["h2_obs"])
    assert report["heritability"]["se"] == pytest.approx(h2["h2_se"])
    assert report["heritability"]["intercept"] == pytest.approx(h2["Intercept"])
    lifted = gl.load(results / "locus-grch38.gsf", verbose=False)
    assert lifted.build == "38" and len(lifted.data) == 378
    assert lifted.data.loc[lifted.data["rsID"].eq("rs2233580"), "POS"].item() == 127613496
    assert report["liftover"] == {
        "gsf": "results/locus-grch38.gsf", "from_build": "GRCh37", "to_build": "GRCh38",
        "input_variants": 378, "retained_variants": 378,
        "lead_rsid": "rs2233580", "lead_from": "7:127253550", "lead_to": "7:127613496",
    }
    assert (out / "figures" / "manhattan-qq.png").read_bytes().startswith(b"\x89PNG")
    assert (out / "figures" / "cis-trans.png").read_bytes().startswith(b"\x89PNG")
    assert (out / "figures" / "locus.svg").read_bytes().startswith(b"<?xml")
    tables = [out / "inputs" / name for name in ("known-loci.tsv", "genes-grch37.tsv", "variant-gene-pairs.tsv")]
    tables += [results / name for name in ("novelty.tsv", "cis-trans.tsv")]
    first = {path: path.read_bytes() for path in tables}
    run()
    repeated = json.loads((out / "run.json").read_text())
    assert repeated == report
    assert {path: path.read_bytes() for path in tables} == first


def test_catalog_novelty_checks_existing_bbj_leads_in_grch38(tmp_path, monkeypatch):
    import gwaslab_agent as gl
    from gwaslab_agent.reference.gwascatalog.client import GWASCatalogClient

    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    from _end_to_end_bbj import LEAD, check_catalog_novelty

    leads = gl.Sumstats(pd.DataFrame({"SNPID": [LEAD], "CHR": [7], "POS": [127253550]}),
                        fmt="gwaslab", build="19", verbose=False)

    def associations(self, trait, *, sig_level, show_child_traits, cache_dir, size):
        assert trait == "MONDO_0005148" and sig_level == 5e-8 and show_child_traits is False
        assert Path(cache_dir) == tmp_path
        return pd.DataFrame({"CHR": ["7", "7", "X"], "POS": [127613496, 127613496, 10000],
                             "SNPID": ["rs2233580", "rs2233580", "rs789"]})

    monkeypatch.setattr(GWASCatalogClient, "get_known_variants_for_trait", associations)
    report = check_catalog_novelty(leads, tmp_path, tmp_path)
    assert (report["compared"], report["within_reference"], report["unmapped"]) == (1, 1, 0)
    assert (report["reference_associations"], report["reference_loci"]) == (3, 2)
    result = pd.read_table(tmp_path / "novelty-catalog.tsv").iloc[0]
    assert (result["SNPID"], result["POS"], result["KNOWN_ID"], result["DISTANCE_TO_KNOWN"]) == (
        LEAD, 127613496, "rs2233580", 0,
    )
    assert not result["NOVEL"]
    assert leads.build == "19" and leads.data["POS"].item() == 127253550


@pytest.mark.extra("pysam", "statsmodels")
def test_full_mode_reports_missing_inputs(tmp_path, monkeypatch, capsys):
    import shutil

    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    from end_to_end import main

    monkeypatch.setattr(shutil, "which", lambda name: name)
    assert main(["--section", "full", "--out-dir", str(tmp_path)]) == 1
    assert "Missing --koges-dm" in capsys.readouterr().err


@pytest.mark.extra("pysam", "statsmodels")
def test_full_mode_reports_truncated_koges_file(tmp_path, monkeypatch, capsys):
    import shutil

    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    from end_to_end import main

    monkeypatch.setattr(shutil, "which", lambda name: name)
    dm = tmp_path / "truncated.tsv.gz"
    dm.write_bytes(gzip.compress(b"chrom\tpos\n1\t100\n")[:5])
    assert main(["--section", "full", "--out-dir", str(tmp_path), "--koges-dm", str(dm),
                 "--koges-bmi", str(dm), "--ld-vcf", str(dm), "--gtf", str(dm)]) == 1
    report = json.loads((tmp_path / "full" / "run.json").read_text())
    assert report["status"] == "error"
    assert f"--koges-dm ({dm})" in report["error"] and "Compressed file ended" in report["error"]
    assert report["error"] in capsys.readouterr().err


@pytest.mark.extra("pysam", "statsmodels")
def test_full_mode_rejects_a_regional_mr_reference(tmp_path, monkeypatch, capsys):
    import shutil

    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    from _end_to_end_bbj import VCF
    from end_to_end import main

    monkeypatch.setattr(shutil, "which", lambda name: name)
    header = "chrom\tpos\tref\talt\trsids\tpval\tbeta\tsebeta\t"
    dm, bmi, gtf = [tmp_path / file for file in ("dm.tsv", "bmi.tsv", "annotation.gtf")]
    dm.write_text(header + "case_af\tcontrol_af\n")
    bmi.write_text(header + "af\n")
    gtf.touch()
    assert main(["--section", "full", "--out-dir", str(tmp_path), "--koges-dm", str(dm),
                 "--koges-bmi", str(bmi), "--ld-vcf", str(VCF), "--gtf", str(gtf)]) == 1
    assert "--ld-vcf requires an indexed GRCh37 VCF with sample genotypes and all 22 autosomes" in capsys.readouterr().err


@pytest.mark.extra("pysam")
def test_koges_loader_preserves_alt_frequency_and_sample_sizes(tmp_path, monkeypatch):
    import gwaslab_agent as gl
    from gwaslab_agent.common.errors import InputError

    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    from _end_to_end_full import load_koges

    anchor = gl.Sumstats(pd.DataFrame({"SNPID": ["1:101:A:G"], "CHR": [1], "POS": [101], "EA": ["G"], "NEA": ["A"]}),
                         fmt="gwaslab", build="19", verbose=False)
    core = "chrom\tpos\tref\talt\trsids\tpval\tbeta\tsebeta\t"
    row = "1\t101\tA\tG\trs123\t1e-10\t0.2\t0.03\t"
    path = tmp_path / "koges.tsv"
    path.write_text(core + "case_af\tcontrol_af\n" + row + "0.2\t0.1\n")
    dm = load_koges(path, "koges_dm", anchor).data.iloc[0]
    assert (dm["EA"], dm["NEA"], dm["N"]) == ("G", "A", 72210)
    assert dm["EAF"] == pytest.approx((5083 * 0.2 + 67127 * 0.1) / 72210)
    with pytest.raises(InputError, match=r"missing KoGES koges_bmi column\(s\): af"):
        load_koges(path, "koges_bmi", anchor)
    path.write_text(core + "af\tac\n" + row + "0.2\t20000.5\n")
    bmi = load_koges(path, "koges_bmi", anchor).data.iloc[0]
    assert bmi["N"] == 72282 and bmi["EAF"] == pytest.approx(0.2)
    path.write_text(core + "af\n" + row.replace("101", "101.5") + "0.2\n")
    with pytest.raises(InputError, match=r"--koges-bmi .*non-integer coordinates"):
        load_koges(path, "koges_bmi", anchor)


@pytest.mark.extra("pysam", "requests")
def test_bbj_trait_inputs_download_once_and_validate_local_files(tmp_path, monkeypatch):
    from argparse import Namespace

    from gwaslab_agent.common.errors import InputError
    from gwaslab_agent.reference.gwascatalog import sumstats_download

    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    from _end_to_end_traits import BBJ_TRAITS, load_bbj_trait, resolve_bbj_traits
    from end_to_end import registry_environment

    registry_environment(tmp_path / "registry")
    args = Namespace(bbj_height=None, bbj_sbp=None, download_inputs=False)
    with pytest.raises(InputError, match="Missing --bbj-height"):
        resolve_bbj_traits(args, tmp_path)

    prefix = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000"
    urls = []

    def find_url(accession, timeout, log, harmonised):
        assert harmonised is False
        return f"{prefix}/{accession}/{accession}_buildGRCh37.tsv.gz"

    contents = ("chromosome\tbase_pair_location\teffect_allele\tother_allele\tbeta\tstandard_error\t"
                "effect_allele_frequency\tp_value\tn\n"
                "7\t100\tT\tC\t0.2\t0.01\t0.1\t1e-12\t\n"
                "1\t101\tA\tG\t0.2\t0.01\t0.1\t1e-12\t1234\n"
                "1\t102\tC\tG\t0.2\t0.01\t0.1\t1e-12\t\n")

    def download(url, output_path, **kwargs):
        urls.append(url)
        Path(output_path).write_bytes(gzip.compress(contents.encode()))

    monkeypatch.setattr(sumstats_download, "_find_sumstats_download_url", find_url)
    monkeypatch.setattr(sumstats_download, "stream_download", download)
    monkeypatch.setattr(sumstats_download, "_fetch_sidecars", lambda *args: ({"build": "GRCh37"}, {}))
    args.download_inputs = True
    inputs, _ = resolve_bbj_traits(args, tmp_path)
    assert [record["acquisition"] for record in inputs.values()] == ["downloaded", "downloaded"]
    assert len(urls) == 2
    cached, _ = resolve_bbj_traits(args, tmp_path)
    assert [record["acquisition"] for record in cached.values()] == ["cached", "cached"]
    assert len(urls) == 2
    for name, (_, _, sample_size) in BBJ_TRAITS.items():
        trait, counts = load_bbj_trait(Path(cached[name]["path"]), name, pd.Index([1_000_000_101]))
        assert counts["input_variants"] == 3 and counts["selected_after_qc"] == 2
        assert counts["sample_size_filled"] == 1
        assert trait.data.set_index("CHR")["N"].to_dict() == {1: 1234, 7: sample_size}

    args.download_inputs = False
    args.bbj_height = Path(cached["height"]["path"])
    metadata = args.bbj_height.with_name(args.bbj_height.name + "-meta.yaml")
    metadata.write_text("genome_assembly: GRCh38\n")
    with pytest.raises(InputError, match="Expected GRCh37"):
        resolve_bbj_traits(args, tmp_path)
    metadata.unlink()
    args.bbj_height.write_bytes(gzip.compress(contents.encode())[:-8])
    with pytest.raises(InputError, match=r"--bbj-height .*Compressed file ended"):
        load_bbj_trait(args.bbj_height, "height", pd.Index([]))
    args.bbj_height.write_bytes(gzip.compress(contents.replace("1e-12", "NA").encode()))
    with pytest.raises(InputError, match=r"--bbj-height .*required columns: P"):
        load_bbj_trait(args.bbj_height, "height", pd.Index([]))


@pytest.mark.extra("pysam")
def test_bbj_chr7_alignment_flips_beta_and_frequency(tmp_path, monkeypatch):
    import gwaslab_agent as gl

    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    from _end_to_end_bbj import align_chr7

    anchored = pd.DataFrame({"CHR": [7], "POS": [127253550], "EA": ["T"], "NEA": ["C"],
                             "P": [1e-12], "BETA": [0.2761], "SE": [0.0152], "EAF": [0.0919]})
    reversed_alleles = anchored.assign(EA="C", NEA="T", BETA=-0.023, EAF=0.91)
    pair = []
    for table in (anchored, reversed_alleles):
        study = gl.Sumstats(table, fmt="gwaslab", build="19", verbose=False)
        study.basic_check(verbose=False)
        align_chr7(study)
        pair.append(study)
    row = gl.SumstatsMulti(pair, names=["BBJ T2D", "Reversed example"], verbose=False).data.iloc[0]
    assert (row["EA"], row["NEA"]) == ("T", "C")
    assert row["BETA_1"] == pytest.approx(0.2761)
    assert row["BETA_2"] == pytest.approx(0.023)
    assert row["EAF_2"] == pytest.approx(0.09)


@pytest.mark.tool("plink2")
@pytest.mark.extra("pysam", "statsmodels", "matplotlib")
@pytest.mark.manual_io
def test_participant_scores_use_real_bbj_weights_and_1kg_ids(tmp_path, monkeypatch):
    import gwaslab_agent as gl

    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    import _end_to_end_bbj as bbj
    from _end_to_end_score import regional_prs

    study = gl.load(bbj.RAW, fmt="gwaslab", build="19", chrom_pat="^7$", verbose=False)
    study.basic_check(remove=True, remove_dup=True, verbose=False)
    results, figures = tmp_path / "results", tmp_path / "figures"
    results.mkdir()
    figures.mkdir()
    report = regional_prs(study, tmp_path, results, figures)
    weights = pd.read_csv(results / "prs-weights.tsv", sep="\t").set_index("SNPID")
    original = study.data.set_index("SNPID").loc[weights.index]
    orientation = np.where(weights["EA"].eq(original["EA"]), 1, -1)
    np.testing.assert_allclose(weights["BETA"], orientation * original["BETA"])
    samples = gl.io.open_genotypes(bbj.VCF).samples["IID"]
    scores = pd.read_csv(results / "prs-scores.tsv", sep="\t")
    assert sorted(scores["IID"]) == sorted(samples)
    assert report["scored"] == 504 and report["evaluated"] == 500
    assert report["auc_full"] > report["auc_null"]
    assert 0 < report["simulated_cases"] < report["evaluated"]


@pytest.mark.extra("matplotlib", "pysam", "statsmodels")
def test_simulated_workflow_runs_offline_and_can_be_repeated(offline_workflow):
    import gwaslab_agent as gl

    run, out = offline_workflow
    run("--section", "simulated")
    out = out / "simulated"
    report = json.loads((out / "run.json").read_text())
    results = out / "results"
    cohorts = report["cohorts"]
    assert [cohort["complete"] for cohort in cohorts.values()] == [798, 848, 998, 498]
    assert {(cohort["before_qc"], cohort["after_qc"], cohort["aligned"])
            for name, cohort in cohorts.items() if name != "target"} == {(186, 184, 184)}
    sample_ids = []
    for name, cohort in cohorts.items():
        gwas = results / name / "gwas"
        keep = pd.read_csv(gwas / "keep.tsv", sep="\t")["#IID"]
        assert len(keep) == keep.nunique() == cohort["complete"]
        assert keep.iloc[0] == f"{name}-0002"
        for table in ("phenotype", "covariates"):
            assert pd.read_csv(gwas / f"{table}.tsv", sep="\t")["#IID"].equals(keep)
        sample_ids.extend(keep)
    assert len(sample_ids) == len(set(sample_ids))

    flipped = cohorts["discovery_a"]["flipped_variant"]
    raw = pd.read_csv(out / "inputs" / "discovery_a" / "sumstats.tsv", sep="\t").set_index("SNPID").loc[flipped]
    aligned = gl.load(results / "discovery_a" / "aligned.gsf", verbose=False).data.set_index("SNPID").loc[flipped]
    assert (aligned["EA"], aligned["NEA"]) == (raw["NEA"], raw["EA"])
    assert aligned["BETA"] == pytest.approx(-raw["BETA"])
    assert aligned["EAF"] == pytest.approx(1 - raw["EAF"])
    status = pd.read_csv(results / "discovery_a" / "status-aligned.tsv", sep="\t")
    assert status.loc[status["fixed"].eq("swapped"), "Count"].tolist() == [1]

    call = json.loads((results / "example-call.json").read_text())
    assert call == {"IID": "discovery_a-0002", "SNPID": report["lead"], "GT": "0/0"}
    novelty = pd.read_csv(results / "novelty.tsv", sep="\t")
    assert set(novelty["NOVEL"]) == {False, True}
    ld = gl.io.read_ld(results / "locus.ld.zip")
    assert ld.statistic == "r" and ld.allele_coding == "ea"
    assert ld.values.shape == (12, 12) and np.min(ld.values) < 0
    for method, credible in (("abf", "CREDIBLE_SET"), ("susie", "CREDIBLE_SET_INDEX")):
        fit = pd.read_csv(results / f"{method}.tsv", sep="\t")
        assert fit.loc[fit[credible].gt(0), "SNPID"].tolist() == [report["lead"]]

    meta = pd.read_csv(results / "meta.tsv", sep="\t")
    assert set(meta["N"]) == {1646}
    coloc = pd.read_csv(results / "coloc.tsv", sep="\t")
    assert coloc["PP.H4.abf"].iloc[0] > 0.5
    mr = pd.read_csv(out / report["mr"]["mr"])
    assert mr["nsnp"].tolist() == [6, 6]
    prs = pd.read_csv(results / "prs" / "metrics.tsv", sep="\t").set_index("TRAIT")
    assert set(prs["N_SCORED"]) == {500} and set(prs["N"]) == {498}
    assert prs.loc["SBP_adj", "DELTA_R2"] > 0.2
    assert prs.loc["High_SBP", "AUC_FULL"] > prs.loc["High_SBP", "AUC_NULL"]

    assert report["ssf_valid"]
    assert report["checkpoint_checksum"] == report["replay_checksum"]
    assert (out / "figures" / "locus.svg").read_bytes().startswith(b"<?xml")
    for name in ("manhattan-qq", "regional-ld", "locus", "miami", "prs-roc", "prs-quantiles"):
        assert (out / "figures" / f"{name}.png").read_bytes().startswith(b"\x89PNG")
    run("--section", "simulated")
    repeated = json.loads((out / "run.json").read_text())
    for key in ("cohorts", "lead", "fine_mapping", "checkpoint_checksum", "replay_checksum"):
        assert repeated[key] == report[key]


@pytest.mark.extra("requests", "matplotlib")
def test_catalog_example_records_a_partial_batch(tmp_path, monkeypatch):
    from gwaslab_agent.common.download import NetworkError
    from gwaslab_agent.reference import pgscatalog
    from gwaslab_agent.reference.gwascatalog import sumstats_download
    from gwaslab_agent.reference.gwascatalog.client import GWASCatalogClient

    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    from end_to_end import main
    from _end_to_end_catalog import TUTORIAL_GWAS

    def get_associations(self, *, rs_id, size):
        assert (rs_id, size) == ("rs2233580", 20)
        return pd.DataFrame({"association_id": [101, 102], "p_value": [1e-12, 2e-9],
                             "reported_trait": [["Type 2 diabetes"], ["Type 2 diabetes"]]})

    def find_sumstats(accession, *args, **kwargs):
        if accession != TUTORIAL_GWAS:
            raise NetworkError("GWAS test endpoint unavailable")
        return f"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/{accession}/harmonised/{accession}.h.tsv.gz"

    score_url = "https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/PGS000001/ScoringFiles/Harmonized/PGS000001_hmPOS_GRCh38.txt.gz"

    def get_score(url, **kwargs):
        assert url == "https://www.pgscatalog.org/rest/score/PGS000001"
        return {"id": "PGS000001", "ftp_harmonized_scoring_files": {"GRCh38": {"positions": score_url}}}

    def download_score(url, output_path, **kwargs):
        assert url == score_url
        score = ("###PGS CATALOG SCORING FILE\n#pgs_id=PGS000001\n#genome_build=GRCh37\n#HmPOS_build=GRCh38\n"
                 "hm_chr\thm_pos\teffect_allele\teffect_weight\n1\t100\tA\t0.5\n")
        Path(output_path).write_bytes(gzip.compress(score.encode()))

    sumstats = ("chromosome\tbase_pair_location\teffect_allele\tother_allele\tbeta\tstandard_error\t"
                "effect_allele_frequency\tp_value\trsid\n"
                "1\t100\tA\tC\t0.5\t0.04\tNA\t1e-10\trs1\n"
                "1\t200\tA\tG\t0.1\t0.04\t0.1\t0.02\trs2\n")

    def download_sumstats(url, output_path, **kwargs):
        Path(output_path).write_bytes(gzip.compress(sumstats.encode()))

    monkeypatch.setattr(GWASCatalogClient, "get_associations", get_associations)
    monkeypatch.setattr(sumstats_download, "_find_sumstats_download_url", find_sumstats)
    monkeypatch.setattr(sumstats_download, "stream_download", download_sumstats)
    monkeypatch.setattr(sumstats_download, "_fetch_sidecars", lambda *args: ({"build": "GRCh38"}, {}))
    monkeypatch.setattr(pgscatalog, "get_json", get_score)
    monkeypatch.setattr(pgscatalog, "stream_download", download_score)
    args = ["--section", "catalog", "--out-dir", str(tmp_path),
            "--catalog-sumstats", TUTORIAL_GWAS, "GCST000000"]
    assert main(args) == 5
    out = tmp_path / "catalog"
    report = json.loads((out / "run.json").read_text())
    assert report["query"]["rows"] == 2 and report["query"]["plotted_traits"] == 1
    assert (out / report["query"]["figure"]).read_bytes().startswith(b"\x89PNG")
    gwas, failed, saved = report["downloads"]
    assert gwas["processing"]["status"] == "ok" and gwas["processing"]["missing_eaf"] == 1
    assert not gwas["cache_hit"] and not saved["cache_hit"]
    assert failed["error"]["message"] == "GWAS test endpoint unavailable"
    assert (saved["key"], saved["variant"], saved["build"]) == ("PGS000001:GRCh38", "harmonised", "GRCh38")
    assert saved["path"] == saved["registered_path"]
    assert Path(saved["path"]).is_file()
    registry = json.loads((out / "registry" / "config.json").read_text())
    assert set(registry["downloaded"]) == {gwas["key"], saved["key"]}
    assert main(args) == 5
    repeated = json.loads((out / "run.json").read_text())["downloads"]
    assert repeated[0]["cache_hit"] and repeated[2]["cache_hit"]
    assert repeated[0]["processing"]["checksum"] == gwas["processing"]["checksum"]
    Path(gwas["path"]).write_bytes(b"not a gzip")
    assert main(args) == 5
    damaged = json.loads((out / "run.json").read_text())["downloads"]
    assert damaged[0]["status"] == "ok" and damaged[0]["processing"]["status"] == "error"
    assert damaged[2]["status"] == "ok"
    Path(gwas["path"]).write_bytes(gzip.compress(sumstats.replace("1e-10", "NA").replace("0.02", "NA").encode()))
    assert main(args) == 5
    invalid = json.loads((out / "run.json").read_text())["downloads"]
    assert "No usable values in required columns: P" in invalid[0]["processing"]["error"]
    assert invalid[2]["status"] == "ok"
