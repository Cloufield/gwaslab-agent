"""``fmt="auto"`` with both SNPID and rsID columns, and clashing column mappings."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

import gwaslab_agent as gl
from gwaslab_agent.common.errors import InputError

ROOT = Path(__file__).resolve().parents[3]


def _table(path: Path) -> str:
    pd.DataFrame({"SNPID": ["1:1000_A_G", "1:2000_C_T"], "rsID": ["rs1", "rs2"], "CHR": [1, 1],
                  "POS": [1000, 2000], "EA": ["G", "T"], "NEA": ["A", "C"], "BETA": [0.1, -0.2],
                  "SE": [0.01, 0.02], "P": [1e-5, 0.3]}).to_csv(path, sep="\t", index=False)
    return str(path)


def test_auto_keeps_snpid_and_rsid(tmp_path):
    s = gl.load(_table(tmp_path / "s.tsv"), fmt="auto", build="19", verbose=False)
    assert list(s.data["SNPID"]) == ["1:1000_A_G", "1:2000_C_T"]
    assert list(s.data["rsID"]) == ["rs1", "rs2"]


def test_pheweb_uses_tab_separator_without_treating_alt_count_as_sample_size(tmp_path):
    path = tmp_path / "koges.tsv"
    path.write_text(
        "chrom\tpos\tref\talt\tpval\tbeta\tsebeta\taf\tac\n"
        "1\t714646\tTTTGAAAC\tT\t0.59\t0.0093\t0.017\t0.026\t3730.8\n",
        encoding="utf-8",
    )
    data = gl.load(path, fmt="pheweb", build="19", other=["ac"], verbose=False).data
    assert data[["EA", "NEA"]].iloc[0].tolist() == ["T", "TTTGAAAC"]
    assert data[["EAF", "ac"]].iloc[0].tolist() == [0.026, 3730.8]
    assert "N" not in data


def test_no_auto_format_maps_rsid_to_snpid():
    book = json.loads((ROOT / "src/gwaslab_agent/data/formatbook.json").read_text(encoding="utf-8"))
    wrong = [name for name, entry in book.items() if entry.get("format_dict", {}).get("rsID") == "SNPID"]
    assert wrong == []


def test_two_columns_to_one_name_is_an_input_error(tmp_path):
    path = tmp_path / "s.tsv"
    table = pd.read_csv(_table(path), sep="\t").assign(MARKER=["m1", "m2"])  # auto maps MARKER and SNPID to SNPID
    table.to_csv(path, sep="\t", index=False)
    with pytest.raises(InputError, match="MARKER, SNPID -> SNPID"):
        gl.load(str(path), fmt="auto", verbose=False)
    s = gl.load(str(path), fmt="auto", snpid="MARKER", verbose=False)  # the fix the message names
    assert list(s.data["SNPID"]) == ["m1", "m2"]


def _write_delimited(path: Path, sep: str) -> str:
    rows = [["SNPID", "CHR", "POS", "EA", "NEA", "BETA", "SE", "P"],
            ["1:1000:A:G", "1", "1000", "G", "A", "0.1", "0.01", "1e-5"],
            ["1:2000:C:T", "1", "2000", "T", "C", "-0.2", "0.02", "0.3"]]
    path.write_text("".join(sep.join(row) + "\n" for row in rows), encoding="utf-8")
    return str(path)


@pytest.mark.parametrize("name, sep", [("s.csv", ","), ("s.txt", " "), ("s_padded.txt", "   ")])
def test_auto_uses_the_separator_detected_from_the_file(tmp_path, name, sep):
    # The auto preset declares a tab separator; it must not override detection.
    data = gl.load(_write_delimited(tmp_path / name, sep), fmt="auto", build="19", verbose=False).data
    assert data["SNPID"].tolist() == ["1:1000:A:G", "1:2000:C:T"]
    assert data["BETA"].tolist() == [0.1, -0.2]
    assert data["P"].tolist() == [1e-5, 0.3]


def test_auto_keeps_an_explicit_separator(tmp_path):
    # Detection only considers comma, tab and space, so a semicolon file loads only via sep=.
    path = _write_delimited(tmp_path / "s.txt", ";")
    data = gl.load(path, fmt="auto", sep=";", build="19", verbose=False).data
    assert data["SNPID"].tolist() == ["1:1000:A:G", "1:2000:C:T"]


def test_public_csv_sumstats_round_trip(tmp_path):
    from gwaslab_agent import io

    source = pd.DataFrame({"SNPID": ["1:100:G:A", "1:200:C:T"], "CHR": [1, 1], "POS": [100, 200],
                           "EA": ["A", "T"], "NEA": ["G", "C"], "BETA": [0.2, -0.05],
                           "SE": [0.05, 0.01], "P": [6.3e-5, 5.7e-7]})
    path = tmp_path / "study.csv"
    io.write_sumstats(path, source)
    for format in (None, "csv"):
        data = io.read_sumstats(path, format=format).data
        assert data["SNPID"].tolist() == source["SNPID"].tolist()
        assert data["BETA"].tolist() == source["BETA"].tolist()
        assert data["P"].tolist() == source["P"].tolist()
