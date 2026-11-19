"""``fmt="auto"`` with both SNPID and rsID columns, and clashing column mappings."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

import gwaslab as gl
from gwaslab.common.errors import InputError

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


def test_no_auto_format_maps_rsid_to_snpid():
    book = json.loads((ROOT / "src/gwaslab/data/formatbook.json").read_text(encoding="utf-8"))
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
