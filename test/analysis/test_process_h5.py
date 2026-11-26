"""VCF-to-HDF5 rsID store: input and dependency checks."""
from __future__ import annotations

import pytest

import gwaslab_agent.analysis.process_h5 as process_h5
from gwaslab_agent.common.errors import DependencyError, InputError
from gwaslab_agent.common.log import Log


def test_missing_bcftools_is_a_dependency_error(tmp_path, monkeypatch):
    monkeypatch.setattr(process_h5.shutil, "which", lambda name: None)
    with pytest.raises(DependencyError, match="bcftools"):
        process_h5.process_vcf_to_hfd5(str(tmp_path / "x.vcf.gz"), log=Log(verbose=False))


def test_unindexed_vcf_is_an_input_error(tmp_path, monkeypatch):
    vcf = tmp_path / "x.vcf.gz"
    vcf.write_bytes(b"")
    monkeypatch.setattr(process_h5.shutil, "which", lambda name: "/usr/bin/bcftools")
    with pytest.raises(InputError, match="must be indexed"):
        process_h5.process_vcf_to_hfd5(str(vcf), log=Log(verbose=False))
