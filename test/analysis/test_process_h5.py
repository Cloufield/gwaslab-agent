"""VCF-to-HDF5 rsID store: input and dependency checks."""
from __future__ import annotations

from pathlib import Path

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


REF_VCF = Path(__file__).resolve().parents[1] / "ref" / "b157_2564.vcf.gz"


@pytest.mark.tool("bcftools")
def test_missing_output_directory_is_created(tmp_path):
    out = tmp_path / "new" / "h5"
    got = process_h5.process_vcf_to_hfd5(str(REF_VCF), directory=str(out), chr_list=[1],
                                         log=Log(verbose=False))
    assert got == str(out)
    assert sorted(p.name for p in out.glob("*.h5")) == ["b157_2564.vcf.chr1.rsID_CHR_POS_mod10.h5"]
    assert (out / "b157_2564.vcf.rsID_CHR_POS_mod10.log").exists()


@pytest.mark.tool("bcftools")
def test_bare_vcf_name_writes_beside_it(tmp_path, monkeypatch):
    for suffix in ("", ".tbi"):
        (tmp_path / f"b157_2564.vcf.gz{suffix}").write_bytes(REF_VCF.with_name(REF_VCF.name + suffix).read_bytes())
    monkeypatch.chdir(tmp_path)
    got = process_h5.process_vcf_to_hfd5("b157_2564.vcf.gz", chr_list=[1], log=Log(verbose=False))
    assert got == "."
    assert (tmp_path / "b157_2564.vcf.chr1.rsID_CHR_POS_mod10.h5").exists()
    assert (tmp_path / "b157_2564.vcf.rsID_CHR_POS_mod10.log").exists()
