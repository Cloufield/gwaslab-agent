"""STATUS phase 5: readers use field names and presets (ARCHITECTURE §8 step 18).

Selection readers must pick exactly the rows the 7-digit checks picked, on every golden
snapshot; display readers show v5 codes (16 hex digits) and field value names.
"""
import sys
from pathlib import Path

import pandas as pd
import pytest

import gwaslab_agent as gl
from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.schema import status

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "golden"))
import status_cases  # noqa: E402


def _digit(codes: pd.Series, d: int) -> pd.Series:
    return (codes // 10 ** (7 - d)) % 10


@pytest.mark.parametrize("case", list(status_cases.CASES))
def test_presets_select_what_the_digit_checks_selected(case):
    from gwaslab_agent.harmonize.harmonize import _rsid_assignment_eligible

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


def test_filter_value_reads_status_fields():
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.ops.filter import filter_value
    from gwaslab_agent.schema import status as st

    s = st.set(st.new(4), [True, True, False, False], align="match")
    s = st.set(s, [False, True, False, False], fixed="swapped")
    df = pd.DataFrame({"P": [1e-9, 1e-9, 0.5, 1e-9], "STATUS": s.array})
    log = Log(verbose=False)
    assert filter_value(df, expr="status_align = 'match' AND P < 5e-8", log=log).index.tolist() == [0, 1]
    assert filter_value(df, expr="status_fixed LIKE '%swapped%'", log=log).index.tolist() == [1]
    assert filter_value(df, expr="status_align = 'unchecked'", log=log).index.tolist() == [2, 3]


def test_build_summary_ignores_unchecked_and_unmapped():
    from gwaslab_agent.schema import status

    s = status.new(4)
    hg38 = status.set(s, [True, True, False, False], build="hg38")
    assert status.build_summary(hg38) == "38"
    assert status.build_summary(status.set(hg38, [False, False, True, False], build="unmapped")) == "38"
    assert status.build_summary(status.set(hg38, [False, False, True, False], build="hg19")) == "mixed"
    assert status.build_summary(s) is None
    assert status.build_summary(status.set(s, [True] * 4, build="unknown")) == "99"


def test_load_takes_the_build_the_status_rows_name():
    import pandas as pd

    import gwaslab_agent as gl
    from gwaslab_agent.schema import status
    from gwaslab_agent.sumstats.sumstats import sumstats_from_frame

    code = status.set(status.new(2), [True, True], build="hg38")
    df = pd.DataFrame({"CHR": [1, 2], "POS": [10, 20], "EA": ["A", "C"], "NEA": ["G", "T"],
                       "P": [0.1, 0.2], "STATUS": code.to_numpy()})
    s = gl.Sumstats(df, chrom="CHR", pos="POS", ea="EA", nea="NEA", p="P", status="STATUS", verbose=False)
    assert s.meta["gwaslab"]["genome_build"] == "38" and s._build == "38"

    mixed = status.set(code, [True, False], build="hg19")
    obj = sumstats_from_frame(s.data.assign(STATUS=mixed.to_numpy()), {"gwaslab": {"genome_build": "19"}})
    assert obj.meta["gwaslab"]["genome_build"] == "19"
