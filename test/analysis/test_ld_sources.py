"""PLINK LD panels select region rows by GWASLab chromosome number, whatever the contig spelling."""

import pandas as pd
import pytest

from gwaslab_agent.analysis.ld_sources import match_ld_reference, open_panel
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.schema.region import GenomicInterval

_BIM = [("1", "rs1", 101, "G", "A"), ("1", "rs2", 150, "C", "T"),
        ("{x}", "rsX1", 101, "G", "A"), ("{x}", "rsX2", 150, "C", "T"), ("{x}", "rsX3", 900, "C", "T")]


def _bfile(tmp_path, x_label):
    prefix = tmp_path / f"panel_{x_label}"
    prefix.with_suffix(".bim").write_text("".join(
        f"{chrom.format(x=x_label)}\t{snp}\t0\t{pos}\t{a1}\t{a2}\n" for chrom, snp, pos, a1, a2 in _BIM))
    prefix.with_suffix(".fam").write_text("".join(f"f{i}\ti{i}\t0\t0\t1\t-9\n" for i in range(4)))
    prefix.with_suffix(".bed").write_bytes(bytes([0x6C, 0x1B, 0x01]) + bytes([0b11011000] * len(_BIM)))
    return prefix


@pytest.mark.parametrize("x_label", ["X", "chrX", "23"])
@pytest.mark.parametrize("region_label", ["X", "chrX", "23", 23])
def test_open_panel_selects_x_rows(tmp_path, x_label, region_label):
    region = GenomicInterval.from_inclusive(region_label, 100, 200)
    source = open_panel(_bfile(tmp_path, x_label), "bfile", region=region, species="homo sapiens", build="19")
    assert source.variants["ID"].tolist() == ["rsX1", "rsX2"]
    assert source.variants["CHR"].tolist() == [23, 23]
    locus = pd.DataFrame({"CHR": [23, 23], "POS": [150, 101], "EA": ["T", "A"], "NEA": ["C", "G"]})
    assert match_ld_reference(locus, source).tolist() == [1, 0]


def test_open_panel_numeric_contig(tmp_path):
    region = GenomicInterval.from_inclusive(1, 100, 200)
    source = open_panel(_bfile(tmp_path, "X"), "bfile", region=region, species="homo sapiens", build="19")
    assert source.variants["ID"].tolist() == ["rs1", "rs2"]


def test_open_panel_rejects_unknown_contig(tmp_path):
    region = GenomicInterval.from_inclusive("scaffold_7", 100, 200)
    with pytest.raises(InputError, match="scaffold_7"):
        open_panel(_bfile(tmp_path, "X"), "bfile", region=region, species="homo sapiens", build="19")
