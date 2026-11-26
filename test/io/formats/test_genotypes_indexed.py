"""The VCF block reader uses the actual contig and interval in the index."""

import pytest

from gwaslab_agent.io.formats.genotypes import read_vcf_block
from gwaslab_agent.schema.genomic import MetadataSource
from gwaslab_agent.schema.region import GenomicInterval


@pytest.mark.extra("pysam")
def test_indexed_and_streaming_queries_agree(tmp_path):
    import pysam

    source = tmp_path / "indexed.vcf"
    source.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=NC_000001.11,length=248956422>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "NC_000001.11\t1\trs1\tA\tC\t.\t.\t.\n"
        "NC_000001.11\t2\trs2\tG\tT\t.\t.\t.\n"
    )
    indexed = pysam.tabix_index(str(source), preset="vcf", keep_original=True)
    binary = tmp_path / "indexed.bcf"
    with pysam.VariantFile(str(source)) as original:
        with pysam.VariantFile(str(binary), "wb", header=original.header) as out:
            for record in original:
                out.write(record)
    declarations = (MetadataSource("caller", "human"),)
    for path in (source, indexed, binary):
        block = read_vcf_block(path, GenomicInterval("chr1", 1, 2), declarations=declarations)
        assert block.variants.data["ID"].tolist() == ["rs2"]
        assert block.variants.metadata.build.code == "38"
        assert block.values.shape == (1, 0)


@pytest.mark.tool("bcftools")
@pytest.mark.extra("pysam")
def test_public_handle_fetches_indexed_bcf_by_signature(tmp_path):
    from gwaslab_agent import io
    from gwaslab_agent.common.process import run_process

    source = tmp_path / "input.vcf"
    source.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t1\trs1\tA\tC\t.\t.\t.\nchr1\t2\trs2\tG\tT\t.\t.\t.\n"
    )
    binary = tmp_path / "genotypes"
    run_process(["bcftools", "view", "-Ob", "-o", str(binary), str(source)], check=True)
    run_process(["bcftools", "index", str(binary)], check=True)
    handle = io.open_genotypes(binary, build="38")
    assert handle.format == "bcf"
    assert handle.read(region="1:2-2").variants.data["ID"].tolist() == ["rs2"]
