"""Staging leaves the previous destination in place when encoding fails."""

import pytest

from gwaslab.io.files import stage_output


def test_failed_encoder_preserves_existing_file(tmp_path):
    path = tmp_path / "output.tsv"
    path.write_text("old")
    with pytest.raises(RuntimeError):
        with stage_output(path) as staged:
            staged.write_text("partial")
            raise RuntimeError("encoding failed")
    assert path.read_text() == "old"
    assert list(tmp_path.iterdir()) == [path]


def test_replace_fileset_rolls_back_partial_publication(tmp_path, monkeypatch):
    from pathlib import Path

    import pytest

    from gwaslab.io.files import replace_fileset

    primary = tmp_path / "study.vcf.gz"
    index = tmp_path / "study.vcf.gz.tbi"
    replacement = tmp_path / "next.vcf.gz"
    replacement_index = tmp_path / "next.vcf.gz.tbi"
    for path, content in ((primary, "old data"), (index, "old index"),
                          (replacement, "new data"), (replacement_index, "new index")):
        path.write_text(content)
    replace = Path.replace

    def fail_on_primary(self, target):
        if self == replacement:
            raise OSError("simulated publication failure")
        return replace(self, target)

    monkeypatch.setattr(Path, "replace", fail_on_primary)
    with pytest.raises(OSError, match="simulated"):
        replace_fileset([(replacement_index, index), (replacement, primary)])
    assert primary.read_text() == "old data"
    assert index.read_text() == "old index"
