"""Evidence exported for the STROBE-MR checklist."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

from _support.two_sample_mr_case import mr_reference, multi  # noqa: F401 — pytest fixtures

from gwaslab_agent.analysis.two_sample_mr import MR_TABLE_COLUMNS


def test_strobe_mr_schema_and_instrument_evidence(multi, tmp_path):
    data = multi.data.copy()
    data.loc[0, "SE_2"] = np.nan
    data.loc[2, "EAF_1"] = np.nan
    multi.data = data
    paths = multi.run_two_sample_mr(out=tmp_path, methods=["mr_ivw"], n_outcome=15000,
                                    binary_outcome=True, strobe_mr=True, verbose=False)
    checklist = pd.read_csv(paths["strobe_mr"], sep="\t", keep_default_na=False)
    assert list(checklist) == ["item_id", "topic", "status", "evidence", "source",
                               "manuscript_page", "manuscript_excerpt"]
    assert " ".join(checklist["item_id"]) == (
        "1 2 3 4a 4b 4c 4d 4e 5 6a 6b 6c 6d 6e 7 8 9a 9b 10a 10b 10c 10d.i 10d.ii "
        "11a 11b 11c 11d 12a 12b 13a 13b 13c 13d 13e 14 15 16a 16b 16c 17 18 19 20"
    )
    assert set(checklist["status"]) == {"recorded", "partial", "needs_input"}
    assert checklist[["manuscript_page", "manuscript_excerpt"]].eq("").all().all()
    checklist = checklist.set_index("item_id")
    unknown = checklist.loc[["4d", "4e", "9b", "10a", "10c", "10d.ii", "20"]]
    assert unknown["status"].eq("needs_input").all()
    assert unknown[["evidence", "source"]].eq("").all().all()
    assert "1 unpaired/invalid" in checklist.loc["4c", "evidence"]
    assert "1 rows failing" in checklist.loc["4c", "evidence"]
    assert "Prepared 4 SNPs" in checklist.loc["4c", "evidence"]
    assert "N override=15000" in checklist.loc["4b", "evidence"]
    assert checklist.loc["13c", "status"] == "partial"
    assert "snp_r2.outcome=NA" in checklist.loc["13c", "evidence"]
    assert checklist.loc["11b", "source"] == "mr"
    assert "Stored GWAS effect scale" in checklist.loc["11b", "evidence"]

    retained = pd.read_csv(paths["strobe_mr_instruments"], sep="\t")
    assert list(retained) == ["SNPID", "EA", "NEA", "BETA_1", "SE_1", "EAF_1", "N_1", "P_1",
                              "BETA_2", "SE_2", "EAF_2", "N_2", "P_2", "F"]
    expected = multi.data.iloc[[1, 3, 4, 5]].set_index("SNPID")
    assert retained["SNPID"].tolist() == list(expected.index)
    np.testing.assert_allclose(retained["BETA_2"], expected["BETA_2"])
    np.testing.assert_allclose(retained["EAF_2"], expected["EAF_2"])
    assert retained["EA"].eq("A").all() and retained["NEA"].eq("G").all()
    assert retained["N_2"].eq(15000).all()
    assert retained[["P_1", "P_2"]].isna().all().all()
    r2 = 2 * retained["EAF_1"] * (1 - retained["EAF_1"]) * retained["BETA_1"]**2
    np.testing.assert_allclose(retained["F"], r2 / (1 - r2) * (retained["N_1"] - 2))


def test_strobe_mr_uses_r_retained_subset(multi, monkeypatch, tmp_path):
    from gwaslab_agent.analysis.r import twosample_mr

    def execute(_runner, script, *, expected_outputs, **kwargs):
        assert "R.version$major" in script
        for file in map(Path, expected_outputs):
            if file.name == "r-version.txt":
                file.write_text("4.5.3\n")
                continue
            name = file.suffix[1:]
            table = pd.DataFrame(columns=MR_TABLE_COLUMNS[name])
            if name == "singlesnp":
                table["SNP"] = ["rs102", "rs105", "All - Inverse variance weighted"]
            table.to_csv(file, index=False)
        return SimpleNamespace(success=True)

    monkeypatch.setattr(twosample_mr, "require_r_package", lambda *args, **kwargs: "0.7.14")
    monkeypatch.setattr(twosample_mr.RScriptRunner, "execute", execute)
    paths = multi.run_two_sample_mr(out=tmp_path, backend="R", strobe_mr=True, methods=["mr_ivw"], verbose=False)
    retained = pd.read_csv(paths["strobe_mr_instruments"], sep="\t")
    assert retained["SNPID"].tolist() == ["rs102", "rs105"]
    assert retained["F"].gt(10).all()
    checklist = pd.read_csv(paths["strobe_mr"], sep="\t").set_index("item_id")
    assert "Prepared 6 SNPs" in checklist.loc["4c", "evidence"]
    assert "represent 2 SNPs" in checklist.loc["4c", "evidence"]
    assert "TwoSampleMR 0.7.14" in checklist.loc["9a", "evidence"]
    assert "4.5.3" in checklist.loc["9a", "evidence"]
    assert "6 prepared SNPs" in checklist.loc["13c", "evidence"]
