"""PLINK sidecars are decoded through the same public table router."""

from gwaslab_agent import io


def test_fam_preserves_sample_identifiers(tmp_path):
    path = tmp_path / "panel.fam"
    path.write_text("0 001 0 0 1 -9\n")
    assert io.read_table(path)["IID"].tolist() == ["001"]
