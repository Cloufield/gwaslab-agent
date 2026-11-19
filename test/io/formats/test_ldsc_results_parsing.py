"""Parsing tests for gwaslab.io.formats.ldsc_results.

Covers read_ldsc (h2 / rg), read_popcorn, read_greml, parse_ldsc_summary and
parse_partitioned_ldsc_summary. Expected numbers are copied by hand from the
log text (committed logs in test/ref/ldsc_logs or hand-made logs below).
Basic smoke tests live in test/io/formats/test_read_functions.py and
test/viz/test_plot_rg_heatmap.py.
"""
import os

import pandas as pd
import pytest

from gwaslab.io.formats.ldsc_results import (
    parse_ldsc_summary,
    parse_partitioned_ldsc_summary,
    read_greml,
    read_ldsc,
    read_popcorn,
)

LDSC_DIR = os.path.join(os.path.dirname(__file__), "..", "..", "ref", "ldsc_logs")

H2_HEADER = (
    "*********************************************************************\n"
    "* LD Score Regression (LDSC)\n"
    "*********************************************************************\n"
    "Call:\n./ldsc.py --h2 x.sumstats.gz --out x\n\n"
    "Read LD scores for 45000 SNPs\n\n"
)
H2_FOOTER = "\nAnalysis finished at Mon Jan 15 10:35:00 2024\n"

RG_HEADER_LINE = (
    "p1  p2  rg  se  z  p  h2_obs  h2_obs_se  h2_int  h2_int_se  gcov_int  gcov_int_se\n"
)


def _write(tmp_path, name, text, newline=None):
    path = tmp_path / name
    with open(path, "w", newline=newline) as fh:
        fh.write(text)
    return str(path)


def _h2_log(tmp_path, name, body, newline=None):
    return _write(tmp_path, name, H2_HEADER + body + H2_FOOTER, newline=newline)


# ---------------------------------------------------------------------------
# read_ldsc, h2 mode
# ---------------------------------------------------------------------------
class TestReadLdscH2:
    def test_committed_logs_all_fields(self):
        paths = [os.path.join(LDSC_DIR, "simulated_h2_1.log"),
                 os.path.join(LDSC_DIR, "simulated_h2_2.log")]
        df = read_ldsc(paths, mode="h2")
        assert list(df.columns) == ['Filename', 'h2_obs', 'h2_se', 'Lambda_gc', 'Mean_chi2',
                                    'Intercept', 'Intercept_se', 'Ratio', 'Ratio_se']
        assert df.iloc[0].tolist() == ["simulated_h2_1.log", "0.1583", "0.0281", "1.1523",
                                       "1.2843", "1.0563", "0.0114", "0.1981", "0.0402"]
        assert df.iloc[1].tolist() == ["simulated_h2_2.log", "0.0743", "0.0123", "1.0833",
                                       "1.1465", "1.0296", "0.0107", "0.2019", "0.0727"]

    def test_default_filelist_is_empty(self):
        df = read_ldsc()
        assert len(df) == 0
        assert "h2_obs" in df.columns

    def test_negative_h2_and_scientific_values(self, tmp_path):
        p = _h2_log(tmp_path, "neg.log",
                    "Total Observed scale h2: -0.0123 (0.0081)\n"
                    "Lambda GC: 0.9876\n"
                    "Mean Chi^2: 1.0021\n"
                    "Intercept: 0.9912 (0.0067)\n"
                    "Ratio: 1.2e-05 (3.4e-03)\n")
        row = read_ldsc([p], mode="h2").iloc[0]
        assert row["Filename"] == "neg.log"
        assert row["h2_obs"] == "-0.0123"
        assert row["h2_se"] == "0.0081"
        assert row["Lambda_gc"] == "0.9876"
        assert row["Mean_chi2"] == "1.0021"
        assert row["Intercept"] == "0.9912"
        assert row["Intercept_se"] == "0.0067"
        assert row["Ratio"] == "1.2e-05"
        assert row["Ratio_se"] == "3.4e-03"

    def test_ratio_na(self, tmp_path):
        p = _h2_log(tmp_path, "ratio_na.log",
                    "Total Observed scale h2: 0.0012 (0.0034)\n"
                    "Lambda GC: 0.9512\n"
                    "Mean Chi^2: 0.9876\n"
                    "Intercept: 0.9811 (0.0072)\n"
                    "Ratio: NA (mean chi^2 < 1)\n")
        row = read_ldsc([p], mode="h2").iloc[0]
        assert row["h2_obs"] == "0.0012"
        assert row["Mean_chi2"] == "0.9876"
        assert row["Intercept"] == "0.9811"
        # 'NA' is checked before '<', so the '<' in the message does not matter
        assert row["Ratio"] == "NA"
        assert row["Ratio_se"] == "NA"

    def test_ratio_below_zero(self, tmp_path):
        p = _h2_log(tmp_path, "ratio_lt0.log",
                    "Total Observed scale h2: 0.2345 (0.0210)\n"
                    "Lambda GC: 1.0012\n"
                    "Mean Chi^2: 1.0456\n"
                    "Intercept: 0.8765 (0.0099)\n"
                    "Ratio < 0 (usually indicates GC correction).\n")
        row = read_ldsc([p], mode="h2").iloc[0]
        assert row["h2_obs"] == "0.2345"
        assert row["Intercept"] == "0.8765"
        assert row["Intercept_se"] == "0.0099"
        assert row["Ratio"] == "Ratio < 0"
        assert row["Ratio_se"] == "NA"

    def test_windows_line_endings(self, tmp_path):
        body = ("Total Observed scale h2: 0.3141 (0.0271)\n"
                "Lambda GC: 1.2011\n"
                "Mean Chi^2: 1.3344\n"
                "Intercept: 1.0101 (0.0123)\n"
                "Ratio: 0.0302 (0.0367)\n")
        p = _h2_log(tmp_path, "crlf.log", body, newline="\r\n")
        with open(p, "rb") as fh:
            assert b"\r\n" in fh.read()
        row = read_ldsc([p], mode="h2").iloc[0]
        assert row["h2_obs"] == "0.3141"
        assert row["h2_se"] == "0.0271"
        assert row["Ratio"] == "0.0302"
        assert row["Ratio_se"] == "0.0367"

    def test_missing_h2_section_gives_na_row(self, tmp_path):
        p = _write(tmp_path, "nosection.log", H2_HEADER + "ERROR: something failed\n")
        df = read_ldsc([p], mode="h2")
        assert len(df) == 1
        row = df.iloc[0]
        assert row["Filename"] == "nosection.log"
        for col in ['h2_obs', 'h2_se', 'Lambda_gc', 'Mean_chi2',
                    'Intercept', 'Intercept_se', 'Ratio', 'Ratio_se']:
            assert row[col] == "NA"

    def test_truncated_file_gives_na_row(self, tmp_path):
        p = _write(tmp_path, "trunc.log",
                   H2_HEADER + "Total Observed scale h2: 0.1583 (0.0281)\nLambda GC: 1.1523\n")
        row = read_ldsc([p], mode="h2").iloc[0]
        assert row["Filename"] == "trunc.log"
        assert row["h2_obs"] == "NA"
        assert row["Lambda_gc"] == "NA"
        assert row["Ratio"] == "NA"

    def test_bad_file_does_not_affect_good_file(self, tmp_path):
        bad = _write(tmp_path, "bad.log", "nothing here\n")
        good = os.path.join(LDSC_DIR, "simulated_h2_2.log")
        df = read_ldsc([bad, good], mode="h2")
        assert df["Filename"].tolist() == ["bad.log", "simulated_h2_2.log"]
        assert df["h2_obs"].tolist() == ["NA", "0.0743"]
        assert df["Ratio_se"].tolist() == ["NA", "0.0727"]

    @pytest.mark.xfail(strict=True, reason="read_ldsc h2: a constrained-intercept log "
                       "('Intercept: constrained to 1.0', no Ratio line) raises IndexError "
                       "internally and the whole row, including h2, becomes NA")
    def test_constrained_intercept_keeps_h2(self, tmp_path):
        p = _h2_log(tmp_path, "constrained.log",
                    "Total Observed scale h2: 0.1777 (0.0222)\n"
                    "Lambda GC: 1.1111\n"
                    "Mean Chi^2: 1.2222\n"
                    "Intercept: constrained to 1.0\n")
        row = read_ldsc([p], mode="h2").iloc[0]
        assert row["h2_obs"] == "0.1777"
        assert row["h2_se"] == "0.0222"
        assert row["Lambda_gc"] == "1.1111"
        assert row["Mean_chi2"] == "1.2222"

    @pytest.mark.xfail(strict=True, reason="read_ldsc h2 only looks for 'Total Observed "
                       "scale h2'; a liability-scale log ('Total Liability scale h2') "
                       "is parsed as all NA")
    def test_liability_scale_log(self, tmp_path):
        p = _h2_log(tmp_path, "liab.log",
                    "Total Liability scale h2: 0.4321 (0.0456)\n"
                    "Lambda GC: 1.1523\n"
                    "Mean Chi^2: 1.2843\n"
                    "Intercept: 1.0563 (0.0114)\n"
                    "Ratio: 0.1981 (0.0402)\n")
        df = read_ldsc([p], mode="h2")
        h2_col = "h2_liab" if "h2_liab" in df.columns else "h2_obs"
        assert df.iloc[0][h2_col] == "0.4321"


# ---------------------------------------------------------------------------
# read_ldsc, rg mode
# ---------------------------------------------------------------------------
class TestReadLdscRg:
    def test_committed_multiple_pairs_values(self):
        df = read_ldsc([os.path.join(LDSC_DIR, "simulated_rg_multiple.log")], mode="rg")
        assert df["p1"].tolist() == ["trait1.sumstats.gz", "trait1.sumstats.gz",
                                     "trait2.sumstats.gz"]
        assert df["p2"].tolist() == ["trait2.sumstats.gz", "trait3.sumstats.gz",
                                     "trait3.sumstats.gz"]
        last = df.iloc[2]
        assert last["rg"] == pytest.approx(-0.1234, abs=1e-6)
        assert last["se"] == pytest.approx(0.1456, abs=1e-6)
        assert last["z"] == pytest.approx(-0.8478, abs=1e-6)
        assert last["p"] == pytest.approx(0.3967, abs=1e-6)
        assert last["h2_obs"] == pytest.approx(0.0743, abs=1e-6)
        assert last["h2_obs_se"] == pytest.approx(0.0123, abs=1e-6)
        assert last["h2_int"] == pytest.approx(1.0296, abs=1e-6)
        assert last["h2_int_se"] == pytest.approx(0.0107, abs=1e-6)
        assert last["gcov_int"] == pytest.approx(-0.0123, abs=1e-6)
        assert last["gcov_int_se"] == pytest.approx(0.0089, abs=1e-6)
        assert df.iloc[1]["p"] == pytest.approx(0.0002, abs=1e-7)
        for col in ['rg', 'se', 'z', 'p', 'h2_obs', 'h2_obs_se', 'h2_int',
                    'h2_int_se', 'gcov_int', 'gcov_int_se']:
            assert df[col].dtype == "float32"

    def test_rows_from_several_files_concatenate(self):
        df = read_ldsc([os.path.join(LDSC_DIR, "simulated_rg.log"),
                        os.path.join(LDSC_DIR, "simulated_rg_multiple.log")], mode="rg")
        assert len(df) == 4
        assert df["rg"].tolist() == pytest.approx([0.1601, 0.1601, 0.4523, -0.1234], abs=1e-6)

    def test_na_rg_rows_dropped(self, tmp_path):
        p = _write(tmp_path, "rg_na.log",
                   "Summary of Genetic Correlation Results\n" + RG_HEADER_LINE +
                   "a.gz  b.gz  0.5000  0.1000  5.0000  5.7e-07  0.1000  0.0100  1.0100  0.0100  0.0200  0.0050\n"
                   "a.gz  c.gz  NA  NA  NA  NA  0.1000  0.0100  1.0100  0.0100  NA  NA\n"
                   "\nAnalysis finished\n")
        df = read_ldsc([p], mode="rg")
        assert len(df) == 1
        assert df.iloc[0]["p2"] == "b.gz"
        assert df.iloc[0]["rg"] == pytest.approx(0.5, abs=1e-6)
        assert df.iloc[0]["p"] == pytest.approx(5.7e-07, rel=1e-5)

    def test_missing_summary_section_gives_empty(self, tmp_path):
        p = _write(tmp_path, "rg_missing.log", "Call:\n./ldsc.py --rg a,b\nERROR\n")
        df = read_ldsc([p], mode="rg")
        assert len(df) == 0
        assert "gcov_int_se" in df.columns

    def test_truncated_after_first_row(self, tmp_path):
        p = _write(tmp_path, "rg_trunc.log",
                   "Summary of Genetic Correlation Results\n" + RG_HEADER_LINE +
                   "a.gz  b.gz  -0.2500  0.0500  -5.0000  5.7e-07  0.1000  0.0100  1.0100  0.0100  -0.0200  0.0050")
        df = read_ldsc([p], mode="rg")
        assert len(df) == 1
        assert df.iloc[0]["rg"] == pytest.approx(-0.25, abs=1e-6)
        assert df.iloc[0]["gcov_int_se"] == pytest.approx(0.005, abs=1e-6)

    def test_windows_line_endings(self, tmp_path):
        p = _write(tmp_path, "rg_crlf.log",
                   "Summary of Genetic Correlation Results\n" + RG_HEADER_LINE +
                   "a.gz  b.gz  0.3000  0.1000  3.0000  0.0027  0.1000  0.0100  1.0100  0.0100  0.0200  0.0050\n"
                   "\n", newline="\r\n")
        df = read_ldsc([p], mode="rg")
        assert len(df) == 1
        assert df.iloc[0]["p2"] == "b.gz"
        assert df.iloc[0]["gcov_int_se"] == pytest.approx(0.005, abs=1e-6)

    def test_liability_header_renames_h2_column(self, tmp_path):
        header = RG_HEADER_LINE.replace("h2_obs  h2_obs_se", "h2_liab  h2_liab_se")
        p = _write(tmp_path, "rg_liab.log",
                   "Summary of Genetic Correlation Results\n" + header +
                   "a.gz  b.gz  0.3000  0.1000  3.0000  0.0027  0.4200  0.0300  1.0100  0.0100  0.0200  0.0050\n\n")
        df = read_ldsc([p], mode="rg")
        assert "h2_liab" in df.columns
        assert "h2_obs" not in df.columns
        assert df.iloc[0]["h2_liab"] == pytest.approx(0.42, abs=1e-6)


# ---------------------------------------------------------------------------
# read_popcorn
# ---------------------------------------------------------------------------
POPCORN_TABLE = (
    "       Val (Obs)  SE        Z         P (Z)\n"
    "h1^2   0.1234     0.0110    11.2182   3.3e-29\n"
    "h2^2   0.2345     0.0220    10.6591   1.6e-26\n"
    "pge    0.8765     0.0450    2.7444    0.0061\n"
)


class TestReadPopcorn:
    def test_parses_all_fields(self, tmp_path):
        p = _write(tmp_path, "pop.log",
                   "Popcorn version 0.9.6\n"
                   "Invoking command: popcorn fit -v 1 --cfile scores.txt --gen_effect "
                   "--sfile1 EAS.txt --sfile2 EUR.txt out.txt\n"
                   "Analysis took 10s\n" + POPCORN_TABLE)
        df = read_popcorn([p])
        assert len(df) == 1
        row = df.iloc[0]
        assert row["Filename"] == "pop.log"
        assert row["sfile1"] == "EAS.txt"
        assert row["sfile2"] == "EUR.txt"
        assert row["h1^2"] == "0.1234"
        assert row["h1^2_se"] == "0.0110"
        assert row["h1^2_z"] == "11.2182"
        assert row["h1^2_p"] == "3.3e-29"
        assert row["h2^2"] == "0.2345"
        assert row["h2^2_p"] == "1.6e-26"
        assert row["mode"] == "pge"
        assert row["pg"] == "0.8765"
        assert row["pg_se"] == "0.0450"
        assert row["pg_z"] == "2.7444"
        assert row["pg_p"] == "0.0061"

    def test_missing_and_malformed_files_skipped(self, tmp_path):
        good = _write(tmp_path, "good.log",
                      "Invoking command: popcorn fit --sfile1 A.txt --sfile2 B.txt out\n"
                      + POPCORN_TABLE)
        no_cmd = _write(tmp_path, "nocmd.log", POPCORN_TABLE)
        truncated = _write(tmp_path, "trunc.log",
                           "Invoking command: popcorn fit --sfile1 A.txt --sfile2 B.txt out\n"
                           "       Val (Obs)  SE        Z         P (Z)\n"
                           "h1^2   0.1234     0.0110    11.2182   3.3e-29\n")
        missing = str(tmp_path / "does_not_exist.log")
        df = read_popcorn([missing, no_cmd, good, truncated])
        assert df["Filename"].tolist() == ["good.log"]
        assert df.iloc[0]["sfile1"] == "A.txt"
        assert df.iloc[0]["pg"] == "0.8765"

    @pytest.mark.xfail(strict=True, reason="_SFILE_RE ends with '[ /n]' (typo for \\n): "
                       "when --sfile2 is the last argument on the line the file is "
                       "silently skipped")
    def test_sfile2_at_end_of_line(self, tmp_path):
        p = _write(tmp_path, "pop_end.log",
                   "Invoking command: popcorn fit --cfile c.txt --sfile1 EAS.txt --sfile2 EUR.txt\n"
                   + POPCORN_TABLE)
        df = read_popcorn([p])
        assert len(df) == 1
        assert df.iloc[0]["sfile2"] == "EUR.txt"


# ---------------------------------------------------------------------------
# read_greml
# ---------------------------------------------------------------------------
class TestReadGreml:
    def test_multi_component_hsq_with_logl_lines(self, tmp_path):
        p = _write(tmp_path, "multi.hsq",
                   "Source\tVariance\tSE\n"
                   "V(G1)\t0.0500\t0.0100\n"
                   "V(G2)\t0.0300\t0.0090\n"
                   "V(e)\t0.9200\t0.0150\n"
                   "Vp\t1.0000\t0.0060\n"
                   "V(G1)/Vp\t0.0500\t0.0100\n"
                   "V(G2)/Vp\t0.0300\t0.0090\n"
                   "Sum of V(G)/Vp\t0.0800\t0.0130\n"
                   "logL\t-1234.567\n"
                   "logL0\t-1250.000\n"
                   "LRT\t30.866\n"
                   "df\t2\n"
                   "Pval\t1.2e-07\n"
                   "n\t12345\n")
        row = read_greml([p]).iloc[0]
        assert row["Filename"] == "multi.hsq"
        assert row["Sum of V(G)/Vp"] == "0.0800"
        assert row["SE"] == "0.0130"
        assert row["Pval"] == "1.2e-07"
        assert row["n"] == "12345"

    def test_missing_and_malformed_files_skipped(self, tmp_path):
        good = _write(tmp_path, "good.hsq",
                      "Sum of V(G)/Vp\t0.1234\t0.0100\nPval\t0.0005\nn\t500\n")
        no_sum = _write(tmp_path, "nosum.hsq", "Source\tVariance\tSE\nV(G)/Vp\t0.1\t0.01\n")
        missing = str(tmp_path / "nope.hsq")
        df = read_greml([missing, no_sum, good])
        assert df["Filename"].tolist() == ["good.hsq"]
        assert df.iloc[0]["n"] == "500"


# ---------------------------------------------------------------------------
# parse_ldsc_summary (string returned by the vendored LDSC Hsq.summary)
# ---------------------------------------------------------------------------
PREFIX = "                       -"


class TestParseLdscSummary:
    def test_observed_scale(self):
        text = ("Total Observed scale h2: 0.1583 (0.0281)\n"
                f"{PREFIX}Lambda GC: 1.1523\n"
                f"{PREFIX}Mean Chi^2: 1.2843\n"
                f"{PREFIX}Intercept: 1.0563 (0.0114)\n"
                f"{PREFIX}Ratio: 0.1981 (0.0402)")
        df = parse_ldsc_summary(text)
        assert list(df.columns) == ['h2_obs', 'h2_se', 'Lambda_gc', 'Mean_chi2', 'Intercept',
                                    'Intercept_se', 'Ratio', 'Ratio_se', 'Catagories']
        assert df.iloc[0].tolist() == ["0.1583", "0.0281", "1.1523", "1.2843", "1.0563",
                                       "0.0114", "0.1981", "0.0402", "NA"]

    def test_liability_scale_renames_and_categories(self):
        text = ("Total Liability scale h2: 0.4321 (0.0456)\n"
                "  -Categories: base_0 coding_1\n"
                f"{PREFIX}Lambda GC: 1.0500\n"
                f"{PREFIX}Mean Chi^2: 1.1000\n"
                f"{PREFIX}Intercept: 1.0100 (0.0080)\n"
                f"{PREFIX}Ratio: 0.0909 (0.0727)")
        row = parse_ldsc_summary(text).iloc[0]
        assert row["h2_liab"] == "0.4321"
        assert row["h2_liab_se"] == "0.0456"
        assert row["Catagories"] == "base_0 coding_1"
        assert row["Lambda_gc"] == "1.0500"
        assert row["Intercept_se"] == "0.0080"
        assert row["Ratio_se"] == "0.0727"

    def test_ratio_na_and_negative(self):
        base = ("Total Observed scale h2: -0.0050 (0.0040)\n"
                f"{PREFIX}Lambda GC: 0.9900\n"
                f"{PREFIX}Mean Chi^2: 0.9950\n"
                f"{PREFIX}Intercept: 0.9980 (0.0060)\n")
        row = parse_ldsc_summary(base + f"{PREFIX}Ratio: NA (mean chi^2 < 1)").iloc[0]
        assert row["h2_obs"] == "-0.0050"
        assert (row["Ratio"], row["Ratio_se"]) == ("NA", "NA")
        row = parse_ldsc_summary(base + f"{PREFIX}Ratio < 0 (usually indicates GC correction).").iloc[0]
        assert (row["Ratio"], row["Ratio_se"]) == ("Ratio < 0", "NA")

    def test_garbage_gives_all_na(self):
        row = parse_ldsc_summary("").iloc[0]
        for col in ['h2_obs', 'h2_se', 'Lambda_gc', 'Mean_chi2', 'Intercept',
                    'Intercept_se', 'Ratio', 'Ratio_se', 'Catagories']:
            assert row[col] == "NA"

    @pytest.mark.xfail(strict=True, reason="parse_ldsc_summary: 'Intercept: constrained to "
                       "1.0' has no SE and no Ratio line follows; IndexError turns the "
                       "whole row (h2 included) into NA")
    def test_constrained_intercept_keeps_h2(self):
        text = ("Total Observed scale h2: 0.1777 (0.0222)\n"
                f"{PREFIX}Lambda GC: 1.1111\n"
                f"{PREFIX}Mean Chi^2: 1.2222\n"
                f"{PREFIX}Intercept: constrained to 1.0")
        row = parse_ldsc_summary(text).iloc[0]
        assert row["h2_obs"] == "0.1777"
        assert row["Lambda_gc"] == "1.1111"


class TestParsePartitionedLdscSummary:
    TEXT = ("Total Observed scale h2: 0.2468 (0.0135)\n"
            "  -Categories: base_0 coding_1\n"
            f"{PREFIX}Lambda GC: 1.2000\n"
            f"{PREFIX}Mean Chi^2: 1.3000\n"
            f"{PREFIX}Intercept: 1.0200 (0.0090)\n"
            f"{PREFIX}Ratio: 0.0667 (0.0300)")

    def test_values(self):
        row = parse_partitioned_ldsc_summary(self.TEXT).iloc[0]
        assert row["h2_obs"] == "0.2468"
        assert row["h2_se"] == "0.0135"
        assert row["Lambda_gc"] == "1.2000"
        assert row["Mean_chi2"] == "1.3000"
        assert row["Intercept"] == "1.0200"
        assert row["Intercept_se"] == "0.0090"
        assert row["Ratio"] == "0.0667"
        assert row["Ratio_se"] == "0.0300"

    def test_liability_ratio_lt0_and_na(self):
        text = self.TEXT.replace("Observed", "Liability")
        lt0 = text.replace("Ratio: 0.0667 (0.0300)", "Ratio < 0 (usually indicates GC correction).")
        row = parse_partitioned_ldsc_summary(lt0).iloc[0]
        assert row["h2_liab"] == "0.2468"
        assert row["h2_liab_se"] == "0.0135"
        assert (row["Ratio"], row["Ratio_se"]) == ("Ratio < 0", "NA")
        na = self.TEXT.replace("Ratio: 0.0667 (0.0300)", "Ratio: NA (mean chi^2 < 1)")
        row = parse_partitioned_ldsc_summary(na).iloc[0]
        assert (row["Ratio"], row["Ratio_se"]) == ("NA", "NA")

    def test_truncated_gives_all_na(self):
        row = parse_partitioned_ldsc_summary(self.TEXT.split("\n", 3)[0]).iloc[0]
        for col in ['h2_obs', 'h2_se', 'Lambda_gc', 'Mean_chi2',
                    'Intercept', 'Intercept_se', 'Ratio', 'Ratio_se']:
            assert row[col] == "NA"

    @pytest.mark.xfail(strict=True, reason="parse_partitioned_ldsc_summary parses the "
                       "Categories line into row['Categories'] but the output frame's "
                       "fixed column list drops it")
    def test_categories_kept(self):
        df = parse_partitioned_ldsc_summary(self.TEXT)
        assert "Categories" in df.columns
        assert df.iloc[0]["Categories"].strip() == "base_0 coding_1"
