"""The "gwaslab" text format maps every reserved column, so a GSF -> gwaslab TSV -> load round trip keeps them."""

import pandas as pd
import pytest

from gwaslab_agent import io
from gwaslab_agent.io.formatbook import get_format_dict
from gwaslab_agent.schema import headers


def test_gwaslab_format_maps_every_current_reserved_column_to_itself():
    _, mapping = get_format_dict("gwaslab")
    current = [name for name, header in headers.REGISTRY.headers.items() if header.deprecated is None]
    # Q (FDR q value) stays unmapped: a "Q" header in older GWASLab output can be Cochran's Q
    # (Q_HET), see test/schema/test_headers.py::test_heterogeneity_q_is_not_the_fdr_q
    assert sorted(name for name in current if mapping.get(name) != name) == ["Q"]
    assert "Q" not in mapping
    # the deprecated I2 is still read as I2_HET
    assert mapping["I2"] == "I2_HET"


ADDED = {
    "HWE_P": [0.5, 1e-7],
    "N_EFF": [1000.5, 2000.25],
    "MAC": [12, 34],
    "Q_HET": [1.5, 0.25],
    "PIP": [0.9, 0.01],
    "STUDY": ["s1", "s1"],
}


def test_gsf_to_gwaslab_tsv_round_trip_keeps_reserved_columns(tmp_path):
    frame = pd.DataFrame({
        "SNPID": ["1:100:A:G", "1:200:C:T"], "CHR": [1, 1], "POS": [100, 200],
        "EA": ["G", "T"], "NEA": ["A", "C"], "BETA": [0.1, -0.2], "SE": [0.01, 0.02], "P": [1e-5, 0.3],
        **ADDED,
    })
    io.write_sumstats(tmp_path / "study.gsf", frame, format="gsf")
    io.write_sumstats(tmp_path / "study.tsv", io.read_sumstats(tmp_path / "study.gsf"), format="gwaslab")
    header = (tmp_path / "study.tsv").read_text().splitlines()[0].split("\t")
    assert set(ADDED) <= set(header)

    loaded = io.read_sumstats(tmp_path / "study.tsv", format="gwaslab").data
    for column, values in ADDED.items():
        assert loaded[column].tolist() == values, column
    for column in ("HWE_P", "N_EFF", "Q_HET", "PIP"):
        assert headers.canonical_dtype(column) == "float64"
        assert loaded[column].dtype == "float64", column
    assert pd.api.types.is_integer_dtype(loaded["MAC"])


def test_gwaslab_tsv_neaf_without_eaf_is_read_as_eaf(tmp_path):
    # NEAF follows the loader's NEAF rule (as in every format that maps it): EAF = 1 - NEAF
    path = tmp_path / "neaf.tsv"
    path.write_text("SNPID\tCHR\tPOS\tEA\tNEA\tP\tNEAF\n1:100:A:G\t1\t100\tG\tA\t0.01\t0.75\n"
                    "1:200:C:T\t1\t200\tT\tC\t0.02\t0.6\n")
    loaded = io.read_sumstats(path, format="gwaslab").data
    assert "NEAF" not in loaded
    assert loaded["EAF"].tolist() == pytest.approx([0.25, 0.4], abs=1e-12)


@pytest.mark.parametrize("column", ["HWE_P", "N_EFF", "PIP"])
def test_gwaslab_tsv_load_keeps_reserved_column_without_other(tmp_path, column):
    path = tmp_path / "plain.tsv"
    path.write_text(f"SNPID\tCHR\tPOS\tEA\tNEA\tP\t{column}\n1:100:A:G\t1\t100\tG\tA\t0.01\t0.125\n")
    loaded = io.read_sumstats(path, format="gwaslab").data
    assert loaded[column].tolist() == [0.125]
