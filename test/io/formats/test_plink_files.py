"""L1 tests for gwaslab.io.formats.plink that need neither plink/plink2 nor pgenlib.

Covers file-set discovery (resolve_plink_files, _companion), index checks, BIM/PVAR loaders
(plain and .zst), input-type dispatch, the VCF/BGEN conversion decision and the command lines
built for plink2 (run_process is replaced by a recorder), and sumstats-to-BIM matching.
"""
from __future__ import annotations

import os
import sys
import types
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from gwaslab.common.errors import DependencyError, InputError, OpError, UsageError
from gwaslab.common.log import Log
from gwaslab.io.formats import plink as P
from gwaslab.io.formats.chromosome_mapper import ChromosomeMapper

FIXTURES = Path(__file__).resolve().parents[2] / "fixtures" / "plink"
FIX_PREFIX = str(FIXTURES / "1kg_eas_hg19.chr7_head2000")

BIM_TEXT = (
    "1\trs1\t0\t100\tA\tG\n"
    "1\trs2\t0\t200\tC\tT\n"
    "2\trs3\t0\t300\tG\tA\n"
)
PVAR_TEXT = (
    "##fileformat=PVARv1.0\n"
    "#CHROM\tPOS\tID\tREF\tALT\n"
    "1\t100\trs1\tG\tA\n"
    "2\t300\trs3\tA\tG\n"
)


def touch(*paths) -> None:
    for path in paths:
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        Path(path).write_text("")


def make_fileset(prefix, fmt="bfile", zst=False) -> None:
    prefix = str(prefix)
    if fmt == "bfile":
        Path(prefix + ".bed").write_bytes(b"")
        Path(prefix + ".bim").write_text(BIM_TEXT)
        Path(prefix + ".fam").write_text("f1 i1 0 0 0 -9\n")
    else:
        Path(prefix + ".pgen").write_bytes(b"")
        Path(prefix + ".psam").write_text("#IID\ni1\n")
        if zst:
            write_zst(prefix + ".pvar.zst", PVAR_TEXT)
        else:
            Path(prefix + ".pvar").write_text(PVAR_TEXT)


def write_zst(path, text) -> None:
    zstandard = pytest.importorskip("zstandard")
    Path(path).write_bytes(zstandard.ZstdCompressor().compress(text.encode()))


class Recorder:
    """Stands in for run_process: records each command and runs an optional side effect."""

    def __init__(self, effect=None, output="plink says hi"):
        self.calls = []
        self.effect = effect
        self.output = output

    def __call__(self, args, **kwargs):
        self.calls.append((args, kwargs))
        if self.effect is not None:
            self.effect(args)
        return types.SimpleNamespace(output=self.output)


def tokens(cmd: str) -> list[str]:
    return cmd.split()


@pytest.fixture
def log():
    return Log(verbose=False)


@pytest.fixture
def no_tool_check(monkeypatch):
    calls = []
    monkeypatch.setattr(P, "require_tool", lambda program, label, log: calls.append(program) or "v2")
    return calls


# ---------------------------------------------------------------------------
# _companion / resolve_plink_files
# ---------------------------------------------------------------------------
def test_companion_appends_suffix_to_dotted_name():
    assert P._companion(Path("/d/panel.chr7"), ".bim") == Path("/d/panel.chr7.bim")
    assert P._companion(Path("/d/x"), ".pvar.zst") == Path("/d/x.pvar.zst")


def test_resolve_bfile_from_prefix(tmp_path):
    make_fileset(tmp_path / "ref", "bfile")
    files = P.resolve_plink_files(tmp_path / "ref")
    assert files == P.PlinkFiles(tmp_path / "ref", "bfile", tmp_path / "ref.bed",
                                 tmp_path / "ref.bim", tmp_path / "ref.fam")


def test_resolve_from_binary_name_strips_suffix(tmp_path):
    make_fileset(tmp_path / "ref.v2", "pfile")
    files = P.resolve_plink_files(str(tmp_path / "ref.v2.pgen"))
    assert files.fmt == "pfile"
    assert files.prefix == tmp_path / "ref.v2"
    assert files.variants == tmp_path / "ref.v2.pvar"
    assert files.samples == tmp_path / "ref.v2.psam"


def test_resolve_bed_name_with_matching_fmt(tmp_path):
    make_fileset(tmp_path / "ref", "bfile")
    assert P.resolve_plink_files(tmp_path / "ref.bed", fmt="bfile").fmt == "bfile"


def test_resolve_pfile_falls_back_to_pvar_zst(tmp_path):
    touch(tmp_path / "ref.pgen", tmp_path / "ref.psam", tmp_path / "ref.pvar.zst")
    files = P.resolve_plink_files(tmp_path / "ref")
    assert files.variants == tmp_path / "ref.pvar.zst"


def test_resolve_pfile_prefers_plain_pvar_over_zst(tmp_path):
    touch(tmp_path / "ref.pgen", tmp_path / "ref.psam", tmp_path / "ref.pvar", tmp_path / "ref.pvar.zst")
    assert P.resolve_plink_files(tmp_path / "ref").variants == tmp_path / "ref.pvar"


def test_resolve_both_formats_needs_fmt(tmp_path):
    make_fileset(tmp_path / "ref", "bfile")
    make_fileset(tmp_path / "ref", "pfile")
    with pytest.raises(UsageError, match="Both PLINK formats"):
        P.resolve_plink_files(tmp_path / "ref")
    assert P.resolve_plink_files(tmp_path / "ref", fmt="pfile").genotypes == tmp_path / "ref.pgen"
    assert P.resolve_plink_files(tmp_path / "ref", fmt="bfile").genotypes == tmp_path / "ref.bed"


def test_resolve_nothing_found(tmp_path):
    with pytest.raises(InputError, match="No .bed or .pgen"):
        P.resolve_plink_files(tmp_path / "absent")


def test_resolve_bad_fmt(tmp_path):
    with pytest.raises(UsageError, match="'bfile' or 'pfile'"):
        P.resolve_plink_files(tmp_path / "ref", fmt="vcf")


def test_resolve_suffix_conflicts_with_fmt(tmp_path):
    make_fileset(tmp_path / "ref", "bfile")
    with pytest.raises(UsageError, match="conflicts"):
        P.resolve_plink_files(tmp_path / "ref.bed", fmt="pfile")


def test_resolve_missing_sidecars_listed(tmp_path):
    touch(tmp_path / "ref.bed", tmp_path / "ref.bim")
    with pytest.raises(InputError) as info:
        P.resolve_plink_files(tmp_path / "ref")
    assert "ref.fam" in str(info.value)
    assert "ref.bim" not in str(info.value)


def test_resolve_explicit_fmt_missing_binary(tmp_path):
    touch(tmp_path / "ref.pvar", tmp_path / "ref.psam")
    with pytest.raises(InputError, match=r"ref\.pgen"):
        P.resolve_plink_files(tmp_path / "ref", fmt="pfile")


# ---------------------------------------------------------------------------
# _plink_indices
# ---------------------------------------------------------------------------
def test_plink_indices_none_and_valid():
    assert P._plink_indices(None, 5, "Sample") is None
    out = P._plink_indices([0, 2, 4], 5, "Sample")
    assert out.dtype == np.uint32
    assert out.tolist() == [0, 2, 4]


@pytest.mark.parametrize("bad", [[], [[0, 1]], [0.0, 1.0], [-1, 2], [0, 5], [2, 1], [1, 1]])
def test_plink_indices_rejects(bad):
    with pytest.raises(UsageError, match=r"Variant indices .* \[0, 5\)"):
        P._plink_indices(bad, 5, "Variant")


# ---------------------------------------------------------------------------
# read_plink_genotypes (pgenlib replaced by a fake module)
# ---------------------------------------------------------------------------
def test_read_genotypes_without_pgenlib(monkeypatch, tmp_path):
    monkeypatch.setitem(sys.modules, "pgenlib", None)
    files = P.PlinkFiles(tmp_path, "pfile", tmp_path / "a.pgen", tmp_path / "a.pvar", tmp_path / "a.psam")
    with pytest.raises(DependencyError, match="pgenlib"):
        P.read_plink_genotypes(files, sample_count=2, variant_indices=None, sample_indices=None, dosage=False)


def _fake_pgenlib(record, variant_ct=3, max_allele=2):
    class PvarReader:
        def __init__(self, path, **kw):
            record["pvar"] = (path, kw)

        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

        def get_variant_ct(self):
            return variant_ct

        def get_max_allele_ct(self):
            return max_allele

        def get_allele_idx_offsets(self):
            return "offsets"

    class PgenReader:
        def __init__(self, path, **kw):
            record["pgen"] = (path, kw)

        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

        def read_range(self, start, stop, out):
            record["call"] = ("read_range", start, stop, out.dtype)
            out[:] = 1

        def read_dosages_range(self, start, stop, out):
            record["call"] = ("read_dosages_range", start, stop, out.dtype)
            out[:] = 0.5

        def read_list(self, idx, out):
            record["call"] = ("read_list", idx.tolist(), out.dtype)
            out[:] = 2

        def read_dosages_list(self, idx, out):
            record["call"] = ("read_dosages_list", idx.tolist(), out.dtype)
            out[:] = 1.5

    return types.SimpleNamespace(PvarReader=PvarReader, PgenReader=PgenReader)


def test_read_genotypes_full_range_counts(monkeypatch, tmp_path):
    record = {}
    monkeypatch.setitem(sys.modules, "pgenlib", _fake_pgenlib(record))
    files = P.PlinkFiles(tmp_path / "a", "pfile", tmp_path / "a.pgen", tmp_path / "a.pvar", tmp_path / "a.psam")
    out = P.read_plink_genotypes(files, sample_count=4, variant_indices=None, sample_indices=None, dosage=False)
    assert out.shape == (3, 4) and out.dtype == np.int8 and (out == 1).all()
    assert record["call"] == ("read_range", 0, 3, np.int8)
    assert record["pvar"][0] == os.fsencode(tmp_path / "a.pvar")
    kw = record["pgen"][1]
    assert kw["raw_sample_ct"] == 4 and kw["variant_ct"] == 3
    assert kw["allele_idx_offsets"] is None and kw["sample_subset"] is None


def test_read_genotypes_subset_dosage_multiallelic(monkeypatch, tmp_path):
    record = {}
    monkeypatch.setitem(sys.modules, "pgenlib", _fake_pgenlib(record, variant_ct=5, max_allele=3))
    files = P.PlinkFiles(tmp_path / "a", "pfile", tmp_path / "a.pgen", tmp_path / "a.pvar", tmp_path / "a.psam")
    out = P.read_plink_genotypes(files, sample_count=4, variant_indices=[1, 4], sample_indices=[0, 3], dosage=True)
    assert out.shape == (2, 2) and out.dtype == np.float32 and (out == 1.5).all()
    assert record["call"] == ("read_dosages_list", [1, 4], np.float32)
    kw = record["pgen"][1]
    assert kw["allele_idx_offsets"] == "offsets"
    assert kw["sample_subset"].tolist() == [0, 3]


def test_read_genotypes_variant_index_out_of_range(monkeypatch, tmp_path):
    monkeypatch.setitem(sys.modules, "pgenlib", _fake_pgenlib({}, variant_ct=3))
    files = P.PlinkFiles(tmp_path / "a", "pfile", tmp_path / "a.pgen", tmp_path / "a.pvar", tmp_path / "a.psam")
    with pytest.raises(UsageError, match="Variant"):
        P.read_plink_genotypes(files, sample_count=2, variant_indices=[3], sample_indices=None, dosage=False)


# ---------------------------------------------------------------------------
# write_plink_files (run_process replaced)
# ---------------------------------------------------------------------------
def _staging_effect(fmt):
    def effect(args):
        out = args[args.index("--out") + 1]
        make_fileset(out, fmt)
    return effect


def test_write_plink_files_builds_command_and_publishes(monkeypatch, tmp_path, log):
    make_fileset(tmp_path / "src", "bfile")
    source = P.resolve_plink_files(tmp_path / "src")
    rec = Recorder(_staging_effect("pfile"))
    monkeypatch.setattr(P, "run_process", rec)
    out = tmp_path / "sub" / "dst"
    result = P.write_plink_files(source, out=out, fmt="pfile", filters=["--maf", "0.01"],
                                 threads=3, plink2="plink2", log=log)
    args, kw = rec.calls[0]
    assert kw == {"check": True}
    assert args[:3] == ["plink2", "--bfile", str(tmp_path / "src")]
    assert args[3:8] == ["--maf", "0.01", "--threads", "3", "--make-pgen"]
    assert args[8] == "--out" and Path(args[9]).name == "result"
    assert Path(args[9]).parent.parent == out.parent  # staged next to the destination
    assert result == P.PlinkFiles(out, "pfile", Path(str(out) + ".pgen"),
                                  Path(str(out) + ".pvar"), Path(str(out) + ".psam"))
    assert all(p.is_file() for p in (result.genotypes, result.variants, result.samples))
    assert Path(str(out) + ".pvar").read_text() == PVAR_TEXT
    assert sorted(p.name for p in out.parent.iterdir()) == ["dst.pgen", "dst.psam", "dst.pvar"]
    assert "plink says hi" in log.log_text


def test_write_plink_files_adds_vzs_for_compressed_pvar(monkeypatch, tmp_path, log):
    touch(tmp_path / "src.pgen", tmp_path / "src.psam", tmp_path / "src.pvar.zst")
    source = P.resolve_plink_files(tmp_path / "src")
    rec = Recorder(_staging_effect("bfile"))
    monkeypatch.setattr(P, "run_process", rec)
    P.write_plink_files(source, out=tmp_path / "dst", fmt="bfile", filters=[], threads=1,
                        plink2="/opt/plink2", log=log)
    args = rec.calls[0][0]
    assert args[:4] == ["/opt/plink2", "--pfile", str(tmp_path / "src"), "vzs"]
    assert "--make-bed" in args


@pytest.mark.parametrize("existing", [".pvar.zst", ".pgen.pgi", ".psam"])
def test_write_plink_files_refuses_existing_outputs(monkeypatch, tmp_path, log, existing):
    make_fileset(tmp_path / "src", "bfile")
    source = P.resolve_plink_files(tmp_path / "src")
    touch(str(tmp_path / "dst") + existing)
    rec = Recorder()
    monkeypatch.setattr(P, "run_process", rec)
    with pytest.raises(FileExistsError, match="already exists"):
        P.write_plink_files(source, out=tmp_path / "dst", fmt="pfile", filters=[], threads=1,
                            plink2="plink2", log=log)
    assert rec.calls == []


def test_write_plink_files_bad_fmt(tmp_path, log):
    files = P.PlinkFiles(tmp_path, "bfile", tmp_path / "a.bed", tmp_path / "a.bim", tmp_path / "a.fam")
    with pytest.raises(UsageError):
        P.write_plink_files(files, out=tmp_path / "o", fmt="vcf", filters=[], threads=1, plink2="p", log=log)


def test_write_plink_files_unlinks_partial_publish(monkeypatch, tmp_path, log):
    make_fileset(tmp_path / "src", "bfile")
    source = P.resolve_plink_files(tmp_path / "src")
    monkeypatch.setattr(P, "run_process", Recorder(_staging_effect("bfile")))
    real_link = os.link
    calls = []

    def flaky_link(src, dst):
        calls.append(dst)
        if len(calls) == 2:
            raise OSError("disk full")
        real_link(src, dst)

    monkeypatch.setattr(P.os, "link", flaky_link)
    with pytest.raises(OSError, match="disk full"):
        P.write_plink_files(source, out=tmp_path / "out" / "dst", fmt="bfile", filters=[], threads=1,
                            plink2="plink2", log=log)
    assert list((tmp_path / "out").iterdir()) == []  # first link removed, staging dir cleaned


# ---------------------------------------------------------------------------
# _check_file_type
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("kwargs, expected", [
    (dict(bfile="a"), ("bfile", "a", False)),
    (dict(bfile="a.chr@", pfile="b"), ("bfile", "a.chr@", True)),
    (dict(pfile="b"), ("pfile", "b", False)),
    (dict(pfile="b@", vcf="c.vcf.gz"), ("pfile", "b@", True)),
    (dict(vcf="c.vcf.gz", bgen="d.bgen", sample="s"), ("vcf", "c.vcf.gz", False)),
    (dict(vcf="chr@.vcf.gz"), ("vcf", "chr@.vcf.gz", True)),
    (dict(bgen="d.bgen", sample="s"), ("bgen", "d.bgen", False)),
    (dict(bgen="d@.bgen", sample="auto"), ("bgen", "d@.bgen", True)),
])
def test_check_file_type(kwargs, expected):
    assert P._check_file_type(**kwargs) == expected


@pytest.mark.parametrize("kwargs", [dict(), dict(bgen="d.bgen"), dict(sample="s")])
def test_check_file_type_requires_input(kwargs):
    with pytest.raises(ValueError, match="sample file is required"):
        P._check_file_type(**kwargs)


# ---------------------------------------------------------------------------
# BIM/PVAR loaders
# ---------------------------------------------------------------------------
def test_load_single_bim_fixture(log):
    bims = P._load_single_bim_to_ref_bims(FIX_PREFIX, [], log)
    assert len(bims) == 1
    bim = bims[0]
    assert list(bim.columns) == ["CHR_bim", "SNPID", "POS_bim", "EA_bim", "NEA_bim"]
    assert len(bim) == 2000
    assert bim.iloc[0].tolist() == ["7", "7:126253551:G:T", 126253551, "T", "G"]
    assert "Variants in ref file: 2000" in log.log_text


def test_load_single_pvar_fixture_skips_header(log):
    bim = P._load_single_pvar_to_ref_bims(FIX_PREFIX, [], log)[0]
    assert len(bim) == 2000
    row = bim.iloc[0]
    assert (row["CHR_bim"], row["POS_bim"], row["SNPID"], row["EA_bim"], row["NEA_bim"]) == \
        ("7", 126253551, "7:126253551:G:T", "G", "T")


def test_load_single_pvar_zst(tmp_path, log):
    write_zst(tmp_path / "p.pvar.zst", PVAR_TEXT)
    bim = P._load_single_pvar_to_ref_bims(str(tmp_path / "p"), [pd.DataFrame()], log)[1]
    assert bim["SNPID"].tolist() == ["rs1", "rs3"]
    assert bim["POS_bim"].tolist() == [100, 300]


def test_load_bim_single_filters_chrom_and_placeholder(tmp_path, log):
    Path(tmp_path / "ref.chr1.bim").write_text(BIM_TEXT)
    bim = P._load_bim_single(1, str(tmp_path / "ref.chr@"), log)
    assert bim["SNPID_bim"].tolist() == ["rs1", "rs2"]
    assert bim["NEA_bim"].tolist() == ["A", "C"] and bim["EA_bim"].tolist() == ["G", "T"]
    Path(tmp_path / "all.bim").write_text(BIM_TEXT)
    assert P._load_bim_single(2, str(tmp_path / "all"), log)["SNPID_bim"].tolist() == ["rs3"]


def test_load_pvar_single_plain_and_placeholder(tmp_path, log):
    Path(tmp_path / "all.pvar").write_text(PVAR_TEXT)
    pvar = P._load_pvar_single(2, str(tmp_path / "all"), log)
    assert pvar["SNPID_bim"].tolist() == ["rs3"]
    assert (pvar.iloc[0]["NEA_bim"], pvar.iloc[0]["EA_bim"]) == ("A", "G")
    Path(tmp_path / "ref.1.pvar").write_text(PVAR_TEXT)
    assert P._load_pvar_single(1, str(tmp_path / "ref.@"), log)["SNPID_bim"].tolist() == ["rs1"]


@pytest.mark.xfail(strict=True, reason="_load_pvar_single looks for <prefix>.zst instead of "
                   "<prefix>.pvar.zst, so a vzs-compressed PVAR (what _process_vcf/_process_bgen "
                   "write with --make-pgen vzs) is never found")
def test_load_pvar_single_finds_pvar_zst(tmp_path, log):
    write_zst(tmp_path / "ref.pvar.zst", PVAR_TEXT)
    assert P._load_pvar_single(1, str(tmp_path / "ref"), log)["SNPID_bim"].tolist() == ["rs1"]


# ---------------------------------------------------------------------------
# _process_bfile / _process_pfile
# ---------------------------------------------------------------------------
def test_process_bfile_single(tmp_path, log):
    make_fileset(tmp_path / "ref", "bfile")
    prefix, bims = P._process_bfile([1], str(tmp_path / "ref"), [], False, log)
    assert prefix == str(tmp_path / "ref") and bims == []
    prefix, bims = P._process_bfile([1], str(tmp_path / "ref"), [], False, log, load_bim=True)
    assert len(bims) == 1 and bims[0]["SNPID"].tolist() == ["rs1", "rs2", "rs3"]


def test_process_bfile_missing_file(tmp_path, log):
    make_fileset(tmp_path / "ref", "bfile")
    os.remove(tmp_path / "ref.fam")
    with pytest.raises(ValueError, match="bfiles are missing"):
        P._process_bfile([1], str(tmp_path / "ref"), [], False, log)


def test_process_bfile_per_chromosome(tmp_path, log):
    make_fileset(tmp_path / "ref.chr1", "bfile")
    make_fileset(tmp_path / "ref.chr2", "bfile")
    prefix, bims = P._process_bfile([1, 2], str(tmp_path / "ref.chr@"), [], True, log, load_bim=True)
    assert prefix == str(tmp_path / "ref.chr@") and len(bims) == 2
    with pytest.raises(ValueError, match="CHR 3 are missing"):
        P._process_bfile([1, 3], str(tmp_path / "ref.chr@"), [], True, log)


def test_process_pfile_single_plain_and_zst(tmp_path, log):
    make_fileset(tmp_path / "a", "pfile")
    make_fileset(tmp_path / "b", "pfile", zst=True)
    _, bims = P._process_pfile([1], str(tmp_path / "a"), [], False, log, load_bim=True)
    _, bims = P._process_pfile([1], str(tmp_path / "b"), bims, False, log, load_bim=True)
    assert [b["SNPID"].tolist() for b in bims] == [["rs1", "rs3"], ["rs1", "rs3"]]


def test_process_pfile_missing(tmp_path, log):
    touch(tmp_path / "a.pgen", tmp_path / "a.psam")
    with pytest.raises(ValueError, match="pfiles are missing"):
        P._process_pfile([1], str(tmp_path / "a"), [], False, log)
    with pytest.raises(ValueError, match="CHR 5 are missing"):
        P._process_pfile([5], str(tmp_path / "a@"), [], True, log)


def test_process_pfile_per_chromosome_without_load(tmp_path, log):
    make_fileset(tmp_path / "c1", "pfile")
    make_fileset(tmp_path / "c2", "pfile", zst=True)
    prefix, bims = P._process_pfile([1, 2], str(tmp_path / "c@"), [], True, log)
    assert prefix == str(tmp_path / "c@") and bims == []


@pytest.mark.xfail(strict=True, reason="_process_pfile with an @ prefix and load_bim=True loads "
                   "ref_file_prefix (still containing @) instead of the per-chromosome prefix")
def test_process_pfile_per_chromosome_load_bim(tmp_path, log):
    make_fileset(tmp_path / "c1", "pfile")
    make_fileset(tmp_path / "c2", "pfile")
    _, bims = P._process_pfile([1, 2], str(tmp_path / "c@"), [], True, log, load_bim=True)
    assert len(bims) == 2


# ---------------------------------------------------------------------------
# _process_vcf: conversion decision and command line
# ---------------------------------------------------------------------------
def test_vcf_existing_bed_is_not_converted(monkeypatch, tmp_path, log, no_tool_check):
    vcf = str(tmp_path / "panel.vcf.gz")
    make_fileset(tmp_path / "panel.7", "bfile")
    rec = Recorder()
    monkeypatch.setattr(P, "run_process", rec)
    prefix, plink_log, bims = P._process_vcf(vcf, [7], [], False, log, "", load_bim=True)
    assert rec.calls == []
    assert no_tool_check == ["plink2"]
    assert prefix == str(tmp_path / "panel.@")
    assert plink_log == ""
    assert len(bims) == 1
    assert "exists" in log.log_text and "Skipping" in log.log_text


def test_vcf_existing_bed_does_not_count_for_pfile(monkeypatch, tmp_path, log, no_tool_check):
    make_fileset(tmp_path / "panel.7", "bfile")
    rec = Recorder()
    monkeypatch.setattr(P, "run_process", rec)
    P._process_vcf(str(tmp_path / "panel.vcf.gz"), [7], [], False, log, "", convert="pfile")
    assert len(rec.calls) == 1


def test_vcf_conversion_command_bfile(monkeypatch, tmp_path, log, no_tool_check):
    vcf = str(tmp_path / "panel.vcf.gz")

    def effect(cmd):
        out = tokens(cmd)[tokens(cmd).index("--out") + 1]
        make_fileset(out, "bfile")
        Path(out + ".log").write_text("PLINK LOGFILE")

    rec = Recorder(effect)
    monkeypatch.setattr(P, "run_process", rec)
    prefix, plink_log, bims = P._process_vcf(vcf, [1, 2], [], False, log, "prev\n", threads=4,
                                             load_bim=True, plink2="/x/plink2")
    assert prefix == str(tmp_path / "panel.@")
    assert [tokens(c[0]) for c in rec.calls] == [
        ["/x/plink2", "--vcf", vcf, "--chr", str(i), "--make-bed", "--rm-dup", "force-first",
         "--threads", "4", "--out", str(tmp_path / f"panel.{i}")] for i in (1, 2)]
    assert all(c[1] == {"check": True} for c in rec.calls)
    assert plink_log == "prev\n" + "plink says hi\nPLINK LOGFILE\n" * 2
    assert len(bims) == 2


def test_vcf_overwrite_and_pfile_vzs_per_chromosome(monkeypatch, tmp_path, log, no_tool_check):
    vcf = str(tmp_path / "chr@.vcf.gz")
    make_fileset(tmp_path / "chr3", "pfile")  # exists, but overwrite forces conversion
    rec = Recorder()
    monkeypatch.setattr(P, "run_process", rec)
    prefix, _, bims = P._process_vcf(vcf, [3], [], True, log, "", convert="pfile", overwrite=True,
                                     load_bim=True)
    assert prefix == str(tmp_path / "chr@")
    t = tokens(rec.calls[0][0])
    assert t[t.index("--vcf") + 1] == str(tmp_path / "chr3.vcf.gz")
    assert t[t.index("--out") + 1] == str(tmp_path / "chr3")
    assert "--make-pgen vzs" in " ".join(t)
    assert len(bims) == 1


def test_vcf_conversion_failure_is_logged(monkeypatch, tmp_path, log, no_tool_check):
    vcf = str(tmp_path / "panel.vcf.gz")
    Path(tmp_path / "panel.1.log").write_text("Error: bad VCF")

    def fail(cmd, **kw):
        raise OpError("plink2 failed (exit code 2)")

    monkeypatch.setattr(P, "run_process", fail)
    prefix, plink_log, bims = P._process_vcf(vcf, [1], [], False, log, "", load_bim=True)
    assert plink_log == "Error: bad VCF\n"
    assert bims == []
    assert "plink2 failed" in log.log_text
    assert "BIM file not found for CHR 1" in log.log_text


def test_vcf_pfile_missing_pvar_warns(monkeypatch, tmp_path, log, no_tool_check):
    monkeypatch.setattr(P, "run_process", Recorder())
    _, _, bims = P._process_vcf(str(tmp_path / "v.vcf.gz"), [1], [], False, log, "",
                                convert="pfile", load_bim=True)
    assert bims == [] and "PVAR file not found for CHR 1" in log.log_text


def test_vcf_memory_flag_present(monkeypatch, tmp_path, log, no_tool_check):
    rec = Recorder()
    monkeypatch.setattr(P, "run_process", rec)
    P._process_vcf(str(tmp_path / "v.vcf.gz"), [1], [], False, log, "", memory=8000)
    assert "--memory 8000" in rec.calls[0][0]


@pytest.mark.xfail(strict=True, reason="_process_vcf/_process_bgen join the thread count and "
                   "memory flag without a space ('--threads 1--memory 8000')")
@pytest.mark.parametrize("kind", ["vcf", "bgen"])
def test_memory_flag_is_separate_token(monkeypatch, tmp_path, log, no_tool_check, kind):
    rec = Recorder()
    monkeypatch.setattr(P, "run_process", rec)
    if kind == "vcf":
        P._process_vcf(str(tmp_path / "v.vcf.gz"), [1], [], False, log, "", threads=1, memory=8000)
    else:
        P._process_bgen(str(tmp_path / "v.bgen"), [1], [], False, log, "", threads=1, memory=8000)
    t = tokens(rec.calls[0][0])
    assert t[t.index("--threads") + 1] == "1"
    assert t[t.index("--memory") + 1] == "8000"


# ---------------------------------------------------------------------------
# _process_bgen
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("sample, expected", [
    ("auto", ["--sample", "{prefix}.sample"]),
    ("/s/x.sample", ["--sample", "/s/x.sample"]),
    (None, []),
])
def test_bgen_command_sample_flag(monkeypatch, tmp_path, log, no_tool_check, sample, expected):
    bgen = str(tmp_path / "imp.bgen")
    rec = Recorder()
    monkeypatch.setattr(P, "run_process", rec)
    prefix, plink_log, _ = P._process_bgen(bgen, [22], [], False, log, sample=sample,
                                           bgen_mode="ref-last", threads=2)
    out = str(tmp_path / "imp.22")
    assert prefix == str(tmp_path / "imp.@")
    assert tokens(rec.calls[0][0]) == (
        ["plink2", "--bgen", bgen, "ref-last"] + [e.format(prefix=out) for e in expected]
        + ["--chr", "22", "--make-bed", "--rm-dup", "force-first", "--threads", "2", "--out", out])
    assert plink_log == "plink says hi\n"


def test_bgen_existing_pgen_skips_and_loads_pvar(monkeypatch, tmp_path, no_tool_check):
    make_fileset(tmp_path / "imp1", "pfile")
    rec = Recorder()
    monkeypatch.setattr(P, "run_process", rec)
    prefix, _, bims = P._process_bgen(str(tmp_path / "imp@.bgen"), [1], [], True, convert="pfile",
                                      load_bim=True)
    assert rec.calls == [] and prefix == str(tmp_path / "imp@")
    assert bims[0]["SNPID"].tolist() == ["rs1", "rs3"]


def test_bgen_failure_and_missing_bim(monkeypatch, tmp_path, log, no_tool_check):
    def fail(cmd, **kw):
        raise OpError("boom")

    Path(tmp_path / "imp.1.log").write_text("plink log")
    monkeypatch.setattr(P, "run_process", fail)
    _, plink_log, bims = P._process_bgen(str(tmp_path / "imp.bgen"), [1], [], False, log,
                                         sample="s", load_bim=True, memory=10)
    assert plink_log == "plink log\n" and bims == []
    assert "boom" in log.log_text and "BIM file not found" in log.log_text
    monkeypatch.setattr(P, "run_process", Recorder())
    _, _, bims = P._process_bgen(str(tmp_path / "imp.bgen"), [1], [], False, log, sample="s",
                                 convert="pfile", load_bim=True)
    assert bims == [] and "PVAR file not found" in log.log_text


def test_bgen_conversion_reads_outputs(monkeypatch, tmp_path, log, no_tool_check):
    def effect(cmd):
        out = tokens(cmd)[tokens(cmd).index("--out") + 1]
        make_fileset(out, "pfile", zst=True)
        Path(out + ".log").write_text("LOG")

    monkeypatch.setattr(P, "run_process", Recorder(effect))
    _, plink_log, bims = P._process_bgen(str(tmp_path / "imp.bgen"), [1], [], False, log, sample="s",
                                         convert="pfile", load_bim=True)
    assert plink_log == "plink says hi\nLOG\n"
    assert bims[0]["SNPID"].tolist() == ["rs1", "rs3"]


# ---------------------------------------------------------------------------
# _process_plink_input_files dispatch
# ---------------------------------------------------------------------------
def test_dispatch_bfile_and_pfile(tmp_path):
    make_fileset(tmp_path / "ref", "bfile")
    make_fileset(tmp_path / "ref", "pfile")
    out = P._process_plink_input_files([1], bfile=str(tmp_path / "ref"), plink_log="x", load_bim=True)
    assert out[0] == str(tmp_path / "ref") and out[1] == "x" and out[3] == "bfile"
    assert len(out[2]) == 1
    out = P._process_plink_input_files([1], pfile=str(tmp_path / "ref"), log=Log(verbose=False))
    assert out == (str(tmp_path / "ref"), "", [], "pfile")


def test_dispatch_vcf_and_bgen_report_converted_type(monkeypatch, tmp_path, no_tool_check):
    rec = Recorder()
    monkeypatch.setattr(P, "run_process", rec)
    out = P._process_plink_input_files([1], vcf=str(tmp_path / "v.vcf.gz"), convert="pfile",
                                       threads=2, memory=100, plink2="p2", log=Log(verbose=False))
    assert out[0] == str(tmp_path / "v.@") and out[3] == "pfile"
    assert no_tool_check == ["p2"]
    out = P._process_plink_input_files([1], bgen=str(tmp_path / "b.bgen"), sample="auto",
                                       bgen_mode="ref-unknown", log=Log(verbose=False))
    assert out[0] == str(tmp_path / "b.@") and out[3] == "bfile"
    assert "ref-unknown" in tokens(rec.calls[-1][0])


def test_dispatch_requires_input():
    with pytest.raises(ValueError):
        P._process_plink_input_files([1], log=Log(verbose=False))


# ---------------------------------------------------------------------------
# _plink_chr_to_sumstats_chr / _match_sumstats_with_ref_bim
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("plink_chr, expected", [
    ("1", 1), (" 22 ", 22), (23, 23), ("24", 24), ("25", 23), ("26", 25),
    ("0", None), ("27", None), ("X", None), ("", None), (None, None), (float("nan"), None),
])
def test_plink_chr_to_sumstats_chr(plink_chr, expected):
    mapper = ChromosomeMapper(species="homo sapiens", log=Log(verbose=False))
    assert P._plink_chr_to_sumstats_chr(plink_chr, mapper) == expected


@pytest.mark.xfail(strict=True, reason="_plink_chr_to_sumstats_chr is typed to take a float but "
                   "int('7.0') fails, so a float chromosome code (e.g. a CHR column read as float) maps to None")
def test_plink_chr_to_sumstats_chr_float():
    mapper = ChromosomeMapper(species="homo sapiens", log=Log(verbose=False))
    assert P._plink_chr_to_sumstats_chr(7.0, mapper) == 7


def _ref(rows):
    return pd.DataFrame(rows, columns=["CHR_bim", "SNPID", "POS_bim", "EA_bim", "NEA_bim"])


def test_match_empty_reference(log):
    ss = pd.DataFrame({"SNPID": ["a"], "CHR": [1], "POS": [10]})
    assert P._match_sumstats_with_ref_bim(ss, _ref([]), False, log) == 0
    assert ss["SNPID_bim"].tolist() == ["a"]


def test_match_with_alleles_same_swapped_and_mismatch(log):
    ss = pd.DataFrame({"SNPID": ["s1", "s2", "s3", "s4", "s5"],
                       "CHR": [1, 1, 1, 23, 2],
                       "POS": [100, 200, 300, 400, 500],
                       "EA": ["a", "C", "G", "A", None],
                       "NEA": ["G", "t", "T", "G", "C"]})
    ref = _ref([["1", "rs1", 100, "A", "G"],
                ["1", "rs2", 200, "T", "C"],
                ["1", "rs3", 300, "A", "C"],
                ["25", "rsX", 400, "G", "A"],
                ["2", "rs5", 500, "A", "C"],
                ["MT", "bad", 1, "A", "C"]])
    n = P._match_sumstats_with_ref_bim(ss, ref, True, log)
    assert n == 3
    assert ss["SNPID_bim"].tolist() == ["rs1", "rs2", "s3", "rsX", "s5"]
    assert "1 BIM variants have unconvertible" in log.log_text


def test_match_with_allele_needs_both_ref_alleles(log):
    ss = pd.DataFrame({"SNPID": ["s1"], "CHR": [1], "POS": [100], "EA": ["A"], "NEA": ["G"]})
    ref = _ref([["1", "dup0", 100, None, "G"], ["1", "dup1", 100, "G", "A"]])
    assert P._match_sumstats_with_ref_bim(ss, ref, True, log) == 1
    assert ss["SNPID_bim"].tolist() == ["dup1"]


def test_match_position_only_uses_first_variant(log):
    ss = pd.DataFrame({"SNPID": ["s1", "s2"], "CHR": [1, 2], "POS": [100.0, 5.0]})
    ref = _ref([["1", "first", "100", "A", "G"], ["1", "second", "100", "C", "T"]])
    assert P._match_sumstats_with_ref_bim(ss, ref, False, log) == 1
    assert ss["SNPID_bim"].tolist() == ["first", "s2"]


def test_match_no_valid_or_no_overlap(log):
    ss = pd.DataFrame({"SNPID": ["s1"], "CHR": [1], "POS": [100]})
    assert P._match_sumstats_with_ref_bim(ss, _ref([["chrZ", "z", 100, "A", "G"]]), False, log) == 0
    assert P._match_sumstats_with_ref_bim(ss, _ref([["1", "r", 999, "A", "G"]]), False, log) == 0
    assert "No valid chromosomes" in log.log_text
    assert "No matching CHR/POS" in log.log_text
