"""get_gtf against a small local GTF (offline)."""
from __future__ import annotations

import gzip

import pytest

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.reference import gene_annotation

GTF = "\n".join([
    '1\tensembl\tgene\t100\t200\t.\t+\t.\tgene_id "G1"; gene_name "AAA"; gene_biotype "protein_coding";',
    '1\tensembl\tgene\t300\t450\t.\t-\t.\tgene_id "G2"; gene_name "BBB"; gene_biotype "lncRNA";',
    '2\tensembl\tgene\t10\t20\t.\t+\t.\tgene_id "G3"; gene_name "CCC"; gene_biotype "protein_coding";',
]) + "\n"


@pytest.fixture
def gtf_file(tmp_path, monkeypatch):
    path = tmp_path / "genes.gtf.gz"
    with gzip.open(path, "wt") as f:
        f.write(GTF)
    monkeypatch.setattr(gene_annotation, "check_and_download", lambda name: str(path))
    monkeypatch.setattr(gene_annotation, "_GTF_CACHE", {})
    monkeypatch.setattr(gene_annotation, "_GTF_PATH_CACHE", {})
    return path


def test_get_gtf_reads_one_chromosome(gtf_file):
    out, path = gene_annotation.get_gtf("1", "19", if_return_path=True)
    assert path == str(gtf_file)
    assert out["gene_name"].tolist() == ["AAA", "BBB"]
    assert out["start"].tolist() == [100, 300]  # 1-based inclusive, as in the file
    assert out["end"].tolist() == [200, 450]
    assert (gtf_file.parent / "genes.gtf.gz.genes.parquet").exists()
    # cached: same rows without reading again
    assert gene_annotation.get_gtf("1", "19")["gene_id"].tolist() == ["G1", "G2"]


@pytest.mark.parametrize("build,source", [("hg19", "ensembl"), (19, "ensembl"), ("19", "Ensembl"), ("37", "ensembl")])
def test_get_gtf_rejects_unsupported_build_or_source(gtf_file, build, source):
    with pytest.raises(InputError):
        gene_annotation.get_gtf("1", build, source=source)
