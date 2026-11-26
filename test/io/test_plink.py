from pathlib import Path

import numpy as np
import pytest

from gwaslab_agent import io
from gwaslab_agent.common.errors import InputError, OpError, UsageError


@pytest.fixture
def bed(tmp_path):
    prefix = tmp_path / "reference.v1 with spaces"
    Path(f"{prefix}.bim").write_text("1 001 0 10 A G\n1 NA 0 20 C T\n1 rs3 0 30 A G\n2 rs4 0 10 C T\n")
    Path(f"{prefix}.fam").write_text("".join(f"00 {i:03} 0 0 1 -9\n" for i in range(1, 5)))
    # PLINK 1 variant-major codes for A1 counts 0, 1, 2 and missing are 11, 10, 00 and 01.
    Path(f"{prefix}.bed").write_bytes(bytes.fromhex("6c 1b 01 4b ff 35 2b"))
    return prefix


def test_read_plink_metadata_and_validate_paths(bed):
    panel = io.open_genotypes(bed)
    assert panel.fmt == "bfile"
    assert panel.prefix == bed
    assert panel.variants["SNPID"].tolist() == ["001", "NA", "rs3", "rs4"]
    assert panel.samples["IID"].tolist() == ["001", "002", "003", "004"]

    Path(f"{bed}.pgen").touch()
    with pytest.raises(InputError, match="bed, pgen"):
        io.open_genotypes(bed)
    with pytest.raises(InputError, match=r"Missing PLINK files:.*\.pvar.*\.psam"):
        io.open_genotypes(bed, format="pgen")
    assert io.open_genotypes(f"{bed}.bed") == panel


@pytest.mark.parametrize("sample_indices", [None, [0, 1, 3, 31, 32, 63, 64, 127, 128], []])
def test_read_packed_bed_from_disk(tmp_path, sample_indices):
    prefix = tmp_path / "packed"
    stride = 33  # 129 samples, spanning three 64-sample words.
    rng = np.random.default_rng(42)
    counts = rng.integers(0, 4, size=(3, stride * 4), dtype=np.uint8)
    codes = np.array([3, 2, 0, 1], dtype=np.uint8)[counts].reshape(3, stride, 4)
    data = np.sum(codes << np.arange(0, 8, 2), axis=2).astype(np.uint8)
    prefix.with_suffix(".bed").write_bytes(b"\x6c\x1b\x01" + data.tobytes())
    prefix.with_suffix(".fam").write_text("".join(f"0 s{i} 0 0 0 -9\n" for i in range(129)))
    prefix.with_suffix(".bim").write_text("".join(f"1 v{i} 0 {i + 1} A G\n" for i in range(3)))

    dataset = io.open_genotypes(prefix)
    with dataset.open_packed_hardcalls(sample_indices=sample_indices) as reader:
        out = np.empty((2, reader.stride), dtype=np.uint64)
        assert reader.read([0, 2], out=out) is out
        packed = out.reshape(2, -1, 3)
        bit = np.arange(64, dtype=np.uint64)
        unpacked = ((packed[..., None] >> bit) & 1).transpose(0, 2, 1, 3).reshape(2, 3, -1).astype(bool)
        n = 129 if sample_indices is None else len(sample_indices)
        expected = counts[[0, 2]][:, :129 if sample_indices is None else stride * 4]
        if sample_indices is not None:
            expected = expected[:, sample_indices]
        np.testing.assert_array_equal(unpacked[:, :, :n],
                                      np.stack((expected != 3, expected == 1, expected == 2), axis=1))
        assert not unpacked[:, :, n:].any()

    prefix.with_suffix(".bed").write_bytes(b"\x6c\x1b\x01")
    with pytest.raises(InputError, match="size disagrees"), dataset.open_packed_hardcalls():
        pass


@pytest.mark.extra("pgenlib")
def test_read_bed_counts_and_subset(bed):
    panel = io.open_genotypes(bed)
    np.testing.assert_array_equal(panel.read_genotypes(),
                                  [[0, 1, 2, -9], [0, 0, 0, 0], [-9, -9, 0, 2], [0, 1, 1, 2]])
    subset = panel.read_genotypes(variant_indices=[0, 2], sample_indices=[1, 3])
    assert subset.dtype == np.int8
    np.testing.assert_array_equal(subset, [[1, -9], [-9, 2]])
    with pytest.raises(UsageError, match="Sample indices"):
        panel.read_genotypes(sample_indices=[1, 0])
    with pytest.raises(UsageError, match="Variant indices"):
        panel.read_genotypes(variant_indices=[4])

    calls = panel.read_calls(region="1:10-10")
    assert [call.gt for call in calls.calls[0]] == ["0/0", "0/1", "1/1", None]
    batches = list(panel.iter_blocks(sample_ids=["004", "001"], block_size=1))
    assert all(batch.samples.IID.tolist() == ["001", "004"] for batch in batches)
    np.testing.assert_equal(np.concatenate([batch.values for batch in batches]),
                            panel.read(sample_indices=[0, 3]).values)
    assert panel.read(sample_indices=[]).values.shape == (4, 0)
    assert panel.read_calls(region="3:1-30").calls == ()


@pytest.mark.extra("pgenlib", "zstandard")
def test_read_pgen_multiallelic_and_compressed_pvar(tmp_path):
    import pgenlib
    import zstandard

    pgen = tmp_path / "multi.pgen"
    with pgenlib.PgenWriter(bytes(pgen), 3, variant_ct=1, allele_ct_limit=3) as writer:
        writer.append_alleles(np.array([0, 2, 1, 2, -9, -9], dtype=np.int32))
    (tmp_path / "multi.psam").write_text("#IID SEX\n001 1\nNA 2\n003 1\n")
    text = b"##source=test\n#CHROM\tPOS\tID\tREF\tALT\n1\t10\t001\tC\tA,G\n"
    (tmp_path / "multi.pvar.zst").write_bytes(zstandard.ZstdCompressor().compress(text))

    panel = io.open_genotypes(pgen)
    assert panel.samples["IID"].tolist() == ["001", "NA", "003"]
    assert panel.variants["ALT"].tolist() == ["A,G"]
    np.testing.assert_array_equal(panel.read_genotypes(), [[0, 1, -9]])


@pytest.mark.extra("pgenlib")
def test_read_dosages_with_headerless_sidecars(tmp_path):
    import pgenlib

    pgen = tmp_path / "dosage.pgen"
    with pgenlib.PgenWriter(bytes(pgen), 3, variant_ct=1, dosage_present=True) as writer:
        writer.append_dosages(np.array([0.25, 1.25, -9], dtype=np.float32))
    (tmp_path / "dosage.pvar").write_text("1 002 10 A C\n")
    (tmp_path / "dosage.psam").write_text("00 001 0 0 1 -9\n00 002 0 0 2 -9\n00 003 0 0 1 -9\n")

    panel = io.open_genotypes(pgen)
    assert panel.variants[["SNPID", "REF", "ALT"]].values.tolist() == [["002", "C", "A"]]
    assert panel.samples["IID"].tolist() == ["001", "002", "003"]
    dosage = panel.read_genotypes(dosage=True, variant_indices=[0])
    assert dosage.dtype == np.float32
    np.testing.assert_array_equal(dosage, [[0.25, 1.25, -9]])


@pytest.mark.tool("plink2")
@pytest.mark.extra("pgenlib", "zstandard")
def test_filter_and_convert_bed_pgen_roundtrip(bed, tmp_path):
    import zstandard

    source = io.open_genotypes(bed)
    keep = tmp_path / "keep samples.txt"
    remove = tmp_path / "remove samples.txt"
    extract = tmp_path / "variants.txt"
    exclude = tmp_path / "exclude.txt"
    keep.write_text("00 001\n00 002\n00 003\n")
    remove.write_text("00 002\n")
    extract.write_text("001\nNA\nrs3\nrs4\n")
    exclude.write_text("NA\n")

    filtered = source.write(tmp_path / "out dir" / "filtered.v1", format="pgen", keep=keep, remove=remove,
                            extract=extract, exclude=exclude, chrom=1, start=10, end=30,
                            geno=0.49, mind=0.5, verbose=False)
    assert filtered.fmt == "pfile"
    assert filtered.samples["IID"].tolist() == ["001", "003"]
    assert filtered.variants["SNPID"].tolist() == ["001"]
    np.testing.assert_array_equal(filtered.read_genotypes(), [[0, 2]])

    pvar = Path(f"{filtered.prefix}.pvar")
    Path(f"{pvar}.zst").write_bytes(zstandard.ZstdCompressor().compress(pvar.read_bytes()))
    pvar.unlink()
    compressed = io.open_genotypes(filtered.prefix)
    back = compressed.write(tmp_path / "roundtrip", format="bed", snps_only=True,
                            biallelic=True, verbose=False)
    np.testing.assert_array_equal(back.read_genotypes(), [[0, 2]])
    assert source.samples["IID"].tolist() == ["001", "002", "003", "004"]


@pytest.mark.tool("plink2")
def test_maf_and_missing_sample_filters(tmp_path):
    (tmp_path / "panel.bim").write_text("1 common 0 10 A G\n1 fixed 0 20 C T\n")
    (tmp_path / "panel.fam").write_text("".join(f"0 S{i} 0 0 1 -9\n" for i in range(64)))
    (tmp_path / "panel.bed").write_bytes(bytes.fromhex("6c 1b 01") + b"\x4b" * 16 + b"\xff" * 16)

    result = io.open_genotypes(tmp_path / "panel").write(tmp_path / "filtered", maf=0.1, mind=0.2, verbose=False)
    assert result.variants["SNPID"].tolist() == ["common"]
    assert len(result.samples) == 48


@pytest.mark.tool("plink2")
def test_failed_plink_write_leaves_no_output(bed, tmp_path):
    panel = io.open_genotypes(bed)
    out = tmp_path / "failed"
    with pytest.raises(OpError, match="excluded by --chr|No variants remaining"):
        panel.write(out, chrom=22, verbose=False)
    assert list(tmp_path.glob("failed.*")) == []
    assert list(tmp_path.glob(".gwaslab-plink-*")) == []

    existing = out.with_suffix(".fam")
    existing.write_text("sentinel")
    with pytest.raises(FileExistsError):
        panel.write(out, verbose=False)
    assert existing.read_text() == "sentinel"
    assert not out.with_suffix(".bed").exists()


def test_plink_human_codes_25_xy_and_26_mt(tmp_path):
    # PLINK numbers human contigs 23=X, 24=Y, 25=XY (pseudoautosomal) and 26=MT, whereas
    # GWASLab numbers MT as 25 and has no number for XY.
    prefix = tmp_path / "codes"
    Path(f"{prefix}.bim").write_text("24 y 0 10 A G\n25 par 0 20 C T\n26 mt 0 30 A G\n23 x 0 10 C T\n")
    Path(f"{prefix}.fam").write_text("".join(f"00 {i:03} 0 0 1 -9\n" for i in range(1, 5)))
    Path(f"{prefix}.bed").write_bytes(bytes.fromhex("6c 1b 01 4b ff 35 2b"))

    panel = io.open_genotypes(prefix)
    table = panel.variant_table.data
    assert table["CONTIG"].tolist() == ["24", "XY", "MT", "23"]
    assert table["CHR"].tolist()[0] == 24 and table["CHR"].tolist()[2:] == [25, 23]
    assert table["CHR"].isna().tolist() == [False, True, False, False]
    assert panel.read(region="MT:1-100").variants.data["SNPID"].tolist() == ["mt"]
    assert panel.read(region="XY:1-100").variants.data["SNPID"].tolist() == ["par"]
