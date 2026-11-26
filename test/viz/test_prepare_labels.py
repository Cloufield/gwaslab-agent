"""Label selection shared by every plot (``viz.prepare.labels``)."""

import pandas as pd
import pytest

from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.viz.prepare.labels import CHR_POS, check_anno, select_labels


def _rows():
    return pd.DataFrame({
        "SNPID": ["1:100_A_G", "1:200_C_T", "2:300_G_A", "X:400_T_C"],
        "rsID": ["rs1", "rs2", pd.NA, "rs4"],
        "CHR": [1, 1, 2, 23],
        "POS": [100, 200, 300, 400],
        "y": [9.0, 3.0, 12.0, 7.0],
        "GENE": ["A", pd.NA, "C", "D"],
    })


def _select(rows, **kw):
    kw.setdefault("default", pd.Series([True, False, True, True], index=rows.index))
    kw.setdefault("max_rows", 40)
    return select_labels(rows, rank="y", log=Log(), **kw)


def test_default_candidates_ranked_with_text():
    out = _select(_rows(), anno="rsID")
    # most significant first; the missing rsID falls back to CHR:POS
    assert out["label"].tolist() == ["2:300", "rs1", "rs4"]


def test_anno_set_replaces_default_and_alias_renames():
    out = _select(_rows(), anno="GENE", anno_set=["rs2", "X:400_T_C"], anno_alias={"rs2": "Gene B"})
    assert out["SNPID"].tolist() == ["X:400_T_C", "1:200_C_T"]
    assert out["label"].tolist() == ["D", "Gene B"]


def test_chr_pos_uses_source_chromosome_names():
    rows = _rows()
    source = rows.assign(CHR=["1", "1", "2", "X"])
    out = _select(rows, anno=CHR_POS, source=source)
    assert out["label"].tolist() == ["2:300", "1:100", "X:400"]


def test_cap_keeps_the_top_rows_and_logs():
    log = Log()
    out = select_labels(_rows(), anno="SNPID", default=pd.Series(True, index=range(4)), rank="y",
                        max_rows=2, log=log)
    assert out["SNPID"].tolist() == ["2:300_G_A", "1:100_A_G"]
    assert "labels.max" in log.log_text


def test_column_from_source_and_errors():
    rows = _rows()
    out = _select(rows.drop(columns="GENE"), anno="GENE", source=rows)
    assert out["label"].tolist() == ["C", "A", "D"]
    with pytest.raises(InputError):
        _select(rows, anno="NOPE")
    with pytest.raises(UsageError):
        check_anno(None, rows.columns, op_name="t", anno_set=["rs1"])
    check_anno(CHR_POS, rows.columns, op_name="t")
    check_anno("GENENAME", rows.columns, op_name="t", genename=True)
    with pytest.raises(InputError):
        check_anno("GENENAME", rows.columns, op_name="t")


def test_chr_pos_names_sex_and_mt_chromosomes():
    from gwaslab_agent.viz.prepare.labels import chr_pos

    rows = pd.DataFrame({"CHR": [1, 23, 24, 25], "POS": [10, 20.0, 30, 40]})
    assert chr_pos(rows).tolist() == ["1:10", "X:20", "Y:30", "MT:40"]
    assert chr_pos(pd.DataFrame({"CHR": ["X", "7"], "POS": [1, 2]})).tolist() == ["X:1", "7:2"]
