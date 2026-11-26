"""Public region reads preserve the file's ordering and metadata."""

from pathlib import Path

import numpy as np
import pytest

from gwaslab_agent import io
from gwaslab_agent.common.errors import InputError


@pytest.mark.extra("pysam")
def test_vcf_variant_and_sample_order_and_build_conflict(tmp_path):
    path = tmp_path / "panel.vcf"
    path.write_text(
        "##fileformat=VCFv4.2\n##reference=GRCh38\n##contig=<ID=chr1,length=50>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts2\ts1\n"
        "chr1\t1\trs1\tC\tA,G\t.\t.\t.\tGT\t1/2\t./.\n"
        "chr1\t2\trs2\tT\tC\t.\t.\t.\tGT\t1/1\t0/0\n"
    )
    dataset = io.open_genotypes(path)
    assert dataset.samples["IID"].tolist() == ["s2", "s1"]
    assert dataset.variants["ID"].tolist() == ["rs1", "rs2"]
    block = dataset.read(region="1:1-1", sample_ids=["s1", "s2"])
    assert block.samples["IID"].tolist() == ["s2", "s1"]
    assert block.variants.data["CONTIG"].tolist() == ["chr1"]
    assert block.variants.data["ALTS"].tolist() == [("A", "G")]
    assert block.variants.data["COUNTED_ALLELE"].tolist() == ["A"]
    assert block.variants.metadata.build.code == "38"
    np.testing.assert_array_equal(block.values, [[1, np.nan]])
    with pytest.raises(InputError, match="Conflicting build.*caller.*header"):
        io.open_genotypes(path, build="hg19").read(region="1:1-1")


@pytest.mark.extra("pgenlib")
def test_plink_region_and_sample_subset(tmp_path):
    prefix = tmp_path / "panel"
    Path(f"{prefix}.bim").write_text("1 rs1 0 10 A G\n1 rs2 0 20 C T\n")
    Path(f"{prefix}.fam").write_text("".join(f"0 {i:03} 0 0 1 -9\n" for i in range(1, 5)))
    Path(f"{prefix}.bed").write_bytes(bytes.fromhex("6c 1b 01 4b ff"))
    block = io.open_genotypes(prefix, build="hg19").read(region="1:10-10", sample_indices=[1, 3])
    assert block.samples["IID"].tolist() == ["002", "004"]
    assert block.variants.data["SNPID"].tolist() == ["rs1"]
    assert block.variants.data["COUNTED_ALLELE"].tolist() == ["A"]
    np.testing.assert_array_equal(block.values, [[1, np.nan]])


def test_plink_block_uses_native_indices_and_preserves_raw_labels(tmp_path, monkeypatch):
    from gwaslab_agent.io.formats import genotypes

    prefix = tmp_path / "panel"
    Path(f"{prefix}.pvar").write_text("##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\nchr1\t20\trs1\tC\tA,G\n")
    Path(f"{prefix}.psam").write_text("#IID\ns1\ns2\n")
    Path(f"{prefix}.pgen").touch()

    def read_subset(files, *, sample_count, variant_indices, sample_indices, dosage):
        assert files.fmt == "pfile" and sample_count == 2 and dosage
        assert list(variant_indices) == [0] and list(sample_indices) == [1]
        return np.array([[1.25]], dtype=np.float32)

    monkeypatch.setattr(genotypes, "read_plink_genotypes", read_subset)
    block = io.open_genotypes(prefix).read(region="1:20-20", sample_indices=[1], dosage=True)
    assert block.samples["IID"].tolist() == ["s2"]
    assert block.variants.metadata.build.code == "38"
    assert block.variants.data["CONTIG"].tolist() == ["chr1"]
    assert block.variants.data["ALTS"].tolist() == [("A", "G")]
    assert block.variants.data["COUNTED_ALLELE"].tolist() == ["A"]
    np.testing.assert_array_equal(block.values, [[1.25]])
