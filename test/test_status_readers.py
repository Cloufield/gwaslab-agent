"""STATUS phase 5: readers use field names and presets (ARCHITECTURE §8 step 18).

Selection readers must pick exactly the rows the 7-digit checks picked, on every golden
snapshot; display readers show v5 codes (16 hex digits) and field value names.
"""
import sys
from pathlib import Path

import pandas as pd
import pytest

import gwaslab as gl
from gwaslab.common.errors import UsageError
from gwaslab.schema import status

sys.path.insert(0, str(Path(__file__).resolve().parent / "golden"))
import status_cases  # noqa: E402


def _digit(codes: pd.Series, d: int) -> pd.Series:
    return (codes // 10 ** (7 - d)) % 10


@pytest.mark.parametrize("case", list(status_cases.CASES))
def test_presets_select_what_the_digit_checks_selected(case):
    from gwaslab.harmonize.harmonize import _rsid_assignment_eligible

    for step, codes in status_cases.read_snapshot(case).items():
        codes = codes.astype("Int64")
        coords = (_digit(codes, 4) == 0).fillna(False).to_numpy()
        alleles = _digit(codes, 5).isin([0, 1, 2, 3, 4]).fillna(False).to_numpy()
        v5 = status.from_legacy(codes)
        assert (status.is_(v5, preset="coords_ok").to_numpy() == coords).all(), step
        assert (_rsid_assignment_eligible(v5).to_numpy() == (coords & alleles)).all(), step


def _sumstats():
    df = pd.DataFrame({"CHR": [1, 1, 1, 2], "POS": [100, 200, 300, 400], "EA": ["G", "AT", "C", "G"],
                       "NEA": ["A", "A", "G", "A"], "BETA": 0.1, "SE": 0.01, "P": 0.01,
                       "STATUS": pd.Series([1960010, 1960364, 1960010, 1999999], dtype="Int64")})
    return gl.Sumstats(df, fmt="gwaslab", verbose=False)


def test_lookup_status_shows_v5_codes_and_field_names():
    table = _sumstats().lookup_status()
    assert all(i.startswith("0x") and len(i) == 18 for i in table.index)
    assert table["Count"].sum() == 4 and table.loc[table["Count"] == 2, "allele"].tolist() == ["snp"]
    assert {"build", "chr", "pos", "allele", "align"} <= set(table.columns)
    assert "dup" not in table.columns  # nothing set on any row


def test_filter_status_by_preset_and_fields():
    assert len(_sumstats().filter_status(preset="coords_ok").data) == 3
    assert len(_sumstats().filter_status(preset="coords_ok", keep=False).data) == 1
    kept = _sumstats().filter_status(fields={"allele": "insertion|deletion"}).data
    assert kept["POS"].tolist() == [200]
    assert len(_sumstats().filter_status(preset="coords_ok,alleles_ok", fields={"align": ["match"]}).data) == 3
    with pytest.raises(UsageError):
        _sumstats().filter_status(fields={"align": "good"})
    with pytest.raises(UsageError):
        _sumstats().filter_status()


def test_summary_status_section_uses_v5_codes():
    s = _sumstats()
    s.summary()
    info = s.meta["gwaslab"]["summary"]["variant_status"]
    assert sum(v["count"] for v in info.values()) == 4
    assert all(k.startswith("0x") for k in info)
    assert any(v["explanation"].get("allele") == "insertion" for v in info.values())
