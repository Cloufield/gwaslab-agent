"""Public sample-call reads against small, real genotype files."""

from math import comb
from struct import pack
from zlib import compress

import numpy as np
import pytest

from gwaslab_agent import io
from gwaslab_agent.common.errors import InputError, UsageError


@pytest.fixture
def calls_vcf(tmp_path):
    path = tmp_path / "calls.vcf"
    path.write_text(
        "##fileformat=VCFv4.2\n##reference=GRCh38\n##contig=<ID=chr1,length=100>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=GP,Number=G,Type=Float,Description="Probabilities">\n'
        '##FORMAT=<ID=DS,Number=A,Type=Float,Description="Dosages">\n'
        '##FORMAT=<ID=HDS,Number=.,Type=Float,Description="Haplotype dosages">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts2\ts1\ts3\n"
        "chr1\t10\tmulti\tC\tA,G\t.\t.\t.\tGT:DS:GP\t1|2:1,1:0,0,0,0,1,0"
        "\t0|1/2:0.5,.:.\t0/.:.,0:0.25,.,0.75\n"
        "chr1\t11\thaploid\tC\tA\t.\t.\t.\tGT\t1\t.\t0\n"
        "chr1\t12\tno_gt\tC\tA\t.\t.\t.\tDS:GP\t0.25:0.75,0.25,0\t.:.\t0:1,0,0\n"
        "chr1\t13\tref_only\tC\t.\t.\t.\t.\tGT\t0/0\t./.\t0\n"
        "chr1\t14\thds\tC\tA\t.\t.\t.\tGT:HDS:PS\t1|0:0.75,0.25:100\t0/0:.:.\t./.:.:.\n",
    )
    return path


@pytest.mark.extra("pysam")
def test_read_vcf_bcf_sample_calls(calls_vcf):
    import pysam
    import pysam.bcftools

    bcf = calls_vcf.with_suffix(".bcf")
    with (
        pysam.VariantFile(str(calls_vcf)) as source,
        pysam.VariantFile(str(bcf), "wb", header=source.header) as output,
    ):
        for record in source:
            output.write(record)
    pysam.bcftools.index(str(bcf), catch_stdout=False)
    indexed = pysam.tabix_index(str(calls_vcf), preset="vcf", keep_original=True)

    for path in (calls_vcf, indexed, bcf):
        dataset = io.open_genotypes(path)
        block = dataset.read_calls(region="1:10-12", sample_ids=["s3", "s2", "s1"])
        assert block.samples["IID"].tolist() == ["s2", "s1", "s3"]
        assert block.variants.data["ID"].tolist() == ["multi", "haploid", "no_gt"]
        assert block.variants.data["ALTS"].tolist()[0] == ("A", "G")
        assert block.variants.metadata.build.code == "38"
        multi, haploid, no_gt = block.calls
        assert [call.gt for call in multi] == ["1|2", "0|1/2", "0/."]
        assert [call.ploidy for call in multi] == [2, 3, 2]
        assert multi[0].ds == (1.0, 1.0)
        assert multi[0].gp == (0, 0, 0, 0, 1, 0)
        assert multi[1].ds == (0.5, None)
        assert multi[1].gp is None
        assert multi[2].ds == (None, 0)
        assert multi[2].gp == (0.25, None, 0.75)
        assert [call.gt for call in haploid] == ["1", ".", "0"]
        assert no_gt[0].gt is None and no_gt[0].ds == (0.25,)
        assert no_gt[0].gp == (0.75, 0.25, 0)
        assert no_gt[1] == io.VariantCall()

        chunks = list(dataset.iter_blocks(region="1:10-12", mode="calls", block_size=1))
        assert tuple(row for chunk in chunks for row in chunk.calls) == block.calls
        assert dataset.metadata.build == dataset.variant_table.metadata.build
        dosages = dataset.read(region="1:10-12", dosage=True)
        np.testing.assert_allclose(dosages.values, [[1, 0.5, np.nan], [1, np.nan, 0], [0.25, np.nan, 0]],
                                   equal_nan=True)

        subset = dataset.read_calls(region="1:10-10", sample_indices=[1])
        assert subset.calls == ((multi[1],),)
        assert dataset.read_calls(region="1:11-11", sample_ids=[]).calls == ((),)
        assert dataset.read_calls(region="1:13-13").calls[0][0].gt == "0/0"
        assert dataset.read_calls(region="1:15-15").calls == ()
        hds = dataset.read_calls(region="1:14-14").calls[0][0]
        assert (hds.gt, hds.haplotype_dosages, hds.phase_set) == ("1|0", (0.75, 0.25), 100)
        with pytest.raises(UsageError, match="by ID or by index"):
            dataset.read_calls(sample_ids=["s2"], sample_indices=[0])
        with pytest.raises(InputError, match="Unknown VCF samples"):
            dataset.read_calls(sample_ids=["absent"])
        with pytest.raises(InputError, match="Conflicting build"):
            io.open_genotypes(path, build="37").read_calls()


@pytest.mark.extra("pysam")
def test_read_vcf_scalar_dosage_without_gt(calls_vcf):
    lines = calls_vcf.read_text().replace("ID=DS,Number=A,", "ID=DS,Number=1,").splitlines()
    calls_vcf.write_text("\n".join(line for line in lines if line.startswith("#") or "\tno_gt\t" in line) + "\n")
    calls = io.open_genotypes(calls_vcf).read_calls().calls
    assert calls[0][0] == io.VariantCall(ds=0.25, gp=(0.75, 0.25, 0))


@pytest.mark.extra("pgenlib")
def test_read_pgen_sample_calls(tmp_path):
    import pgenlib

    path = tmp_path / "calls.pgen"
    with pgenlib.PgenWriter(bytes(path), 3, variant_ct=3, allele_ct_limit=3,
                            hardcall_phase_present=True, dosage_present=True) as writer:
        writer.append_partially_phased(
            np.array([2, 0, 1, 2, -9, -9], dtype=np.int32),
            np.array([1, 0, 0], dtype=np.uint8),
            allele_ct=3,
        )
        writer.append_dosages(np.array([0.25, 1.25, -9], dtype=np.float32))
        writer.append_biallelic(np.array([0, 1, 2], dtype=np.int8))
    path.with_suffix(".pvar").write_text(
        "##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\n"
        "chr1\t10\tmulti\tC\tA,G\nchr1\t11\tdosage\tC\tA\nchr1\t12\thardcall\tC\tA\n",
    )
    path.with_suffix(".psam").write_text("#IID\ns2\ns1\ns3\n")

    dataset = io.open_genotypes(path)
    block = dataset.read_calls(region="1:10-12", sample_ids=["s3", "s1", "s2"])
    assert block.samples["IID"].tolist() == ["s2", "s1", "s3"]
    assert block.variants.metadata.build.code == "38"
    assert block.variants.data["ALTS"].tolist()[0] == ("A", "G")
    multi, dosage, hardcall = block.calls
    assert [call.gt for call in multi] == ["2|0", "1/2", None]
    assert all(call.gp is None and call.alt1_dosage is None for call in multi)
    assert [call.alt1_dosage for call in dosage] == [0.25, 1.25, None]
    assert [call.gt for call in dosage] == [None, None, None]
    assert [call.alt1_dosage for call in hardcall] == [0, 1, 2]
    assert [call.haplotype_dosages for call in dosage] == [(0.125, 0.125), (0.625, 0.625), None]
    batches = dataset.iter_blocks(region="1:10-12", mode="calls", block_size=2)
    assert tuple(row for batch in batches for row in batch.calls) == block.calls
    assert dataset.read_calls(region="1:10-10", sample_indices=[0, 2]).calls == ((multi[0], multi[2]),)
    assert dataset.read_calls(region="1:10-10", sample_ids=[]).calls == ((),)
    assert dataset.read_calls(region="2:10-10").calls == ()
    with pytest.raises(InputError, match="Conflicting build"):
        io.open_genotypes(path, build="37").read_calls()


def _bgen_string(value, size_format="H"):
    payload = value.encode("ascii")
    return pack("<" + size_format, len(payload)) + payload


def _write_bgen(path, *, embedded_ids=True, compression=1):
    # Layout 2 with three alleles. Use 4-bit probabilities to exercise packed values.
    ploidies = (2, 1, 2)
    missing = (False, False, True)
    ids = b"".join(map(_bgen_string, ("embedded2", "embedded1", "embedded3")))
    sample_block = pack("<II", 8 + len(ids), len(ploidies)) + ids if embedded_ids else b""
    header = pack("<IIII4sI", 20 + len(sample_block), 20, 2, len(ploidies),
                  b"bgen", (8 | compression | (int(embedded_ids) << 31)))
    alleles = ("G", "C", "A")
    records = []
    for pos, phased, probabilities in (
        (10, False, ([3, 0, 0, 6, 0], [15, 0])),
        (11, True, ([0, 15, 0, 0], [15, 0])),
    ):
        variant = (
            _bgen_string(f"v{pos}") + _bgen_string(f"rs{pos}") + _bgen_string("NC_000001.11")
            + pack("<IH", pos, len(alleles)) + b"".join(_bgen_string(a, "I") for a in alleles)
        )
        ploidy_bytes = bytes(p | (int(m) << 7) for p, m in zip(ploidies, missing))
        missing_length = 2 * (len(alleles) - 1) if phased else comb(4, 2) - 1
        values = probabilities[0] + probabilities[1] + [0] * missing_length
        packed = bytes(lo | (hi << 4) for lo, hi in zip(values[::2], (values + [0])[1::2]))
        block = (
            pack("<IHBB", len(ploidies), len(alleles), min(ploidies), max(ploidies))
            + ploidy_bytes + bytes([phased, 4]) + packed
        )
        if compression == 0:
            records.append(variant + pack("<I", len(block)) + block)
        else:
            if compression == 1:
                compressed = compress(block)
            else:
                import zstandard

                compressed = zstandard.ZstdCompressor().compress(block)
            records.append(variant + pack("<II", len(compressed) + 4, len(block)) + compressed)
    path.write_bytes(header + sample_block + b"".join(records))


@pytest.mark.extra("bgen_reader")
@pytest.mark.parametrize("compression", [0, 1, pytest.param(2, marks=pytest.mark.extra("zstandard"))])
def test_read_bgen_probabilities_and_sample_ids(tmp_path, compression):
    path = tmp_path / "panel.bgen"
    _write_bgen(path, compression=compression)
    dataset = io.open_genotypes(path)
    assert dataset.format == "bgen"
    block = dataset.read_calls(region="chr1:10-11", sample_ids=["embedded3", "embedded2", "embedded1"])
    assert block.samples["IID"].tolist() == ["embedded2", "embedded1", "embedded3"]
    assert block.variants.metadata.build.code == "38"
    assert block.variants.data["POS"].tolist() == [10, 11]
    assert block.variants.data["ALLELES"].tolist() == [("G", "C", "A")] * 2
    gp, haplotypes = block.calls
    assert [call.ploidy for call in gp] == [2, 1, 2]
    assert gp[0].gp == pytest.approx((0.2, 0, 0, 0.4, 0, 0.4))
    assert gp[1].gp == (1, 0, 0)
    assert gp[2] == io.VariantCall(ploidy=2)
    assert haplotypes[0].haplotype_probs == ((0, 1, 0), (0, 0, 1))
    assert haplotypes[1].haplotype_probs == ((1, 0, 0),)
    assert haplotypes[1].gp is None and haplotypes[1].gt is None
    assert haplotypes[2] == io.VariantCall(ploidy=2)

    assert dataset.read_calls(region="1:11-11", sample_indices=[1]).calls == ((haplotypes[1],),)
    assert dataset.read_calls(region="1:12-12").calls == ()
    assert dataset.read_calls(region="1:11-11", sample_ids=[]).calls == ((),)
    with pytest.raises(InputError, match="Conflicting build"):
        io.open_genotypes(path, build="37").read_calls()

    sidecar = path.with_suffix(".sample")
    sidecar.write_text("ID_1 ID_2 missing trait\n0 0 0 P\nF  002 0 2\nF 001 0 NA\nF NA 0 1\n")
    block = io.open_genotypes(path).read_calls(region="1:10-10", sample_ids=["NA", "001"])
    assert block.samples["IID"].tolist() == ["001", "NA"]
    assert block.samples["trait"].isna().tolist() == [True, False]
    assert block.calls == ((gp[1], gp[2]),)
    sidecar.write_text("ID_1 ID_2 missing\n0 0 0\nF 002 0\n")
    with pytest.raises(InputError, match="Sample count"):
        io.open_genotypes(path).read_calls()


@pytest.mark.extra("bgen_reader")
def test_read_bgen_without_sample_ids_and_suffix(tmp_path):
    path = tmp_path / "binary"
    _write_bgen(path, embedded_ids=False)
    block = io.open_genotypes(path).read_calls(region="1:10-10", sample_indices=[1])
    assert block.samples["IID"].tolist() == ["sample_1"]
    assert block.calls[0][0].gp == (1, 0, 0)
