"""L1 tests for gwaslab.io.formats.fasta: readers, writer, record lookup and
numpy record building, on both the pysam path and the pure-Python fallback.

Every expected value is written out by hand. Integer codes used by the numpy
records: A=2, T=3, C=4, G=5, N=6 (lowercase maps to the same code); any other
byte keeps its ASCII value.
"""

import gzip
import io
import types
import warnings

import numpy as np
import pytest

import gwaslab.io.formats.fasta as F
from gwaslab.common.log import Log
from gwaslab.io.formats.fasta import (
    FastaRecord,
    _open_fasta_handle,
    build_fasta_records,
    get_fasta_record,
    load_and_build_fasta_records,
    load_fasta_auto,
    load_fasta_filtered,
    parse_fasta,
    parse_fasta_simple,
    write_fasta,
)

A, T, C, G, N = 2, 3, 4, 5, 6
ALL_CHR = set(range(1, 26))


@pytest.fixture
def log():
    return Log(verbose=False)


@pytest.fixture(params=["pysam", "python"])
def backend(request, monkeypatch):
    """Run the test once through pysam and once through the pure-Python fallback."""
    if request.param == "python":
        monkeypatch.setattr(F, "PYSAM_AVAILABLE", False)
    elif not F.PYSAM_AVAILABLE:
        pytest.skip("pysam not installed")
    return request.param


@pytest.fixture
def pysam_broken(monkeypatch):
    """pysam is 'available' but FastxFile raises, forcing the warn-and-fallback branch."""
    def _raise(*args, **kwargs):
        raise OSError("simulated pysam failure")

    monkeypatch.setattr(F, "PYSAM_AVAILABLE", True)
    monkeypatch.setattr(F, "pysam", types.SimpleNamespace(FastxFile=_raise), raising=False)


def _write(path, text, compress=None):
    if compress == "gzip":
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    elif compress == "bgzip":
        pysam = pytest.importorskip("pysam")
        plain = str(path) + ".plain.fa"
        with open(plain, "w") as fh:
            fh.write(text)
        pysam.tabix_compress(plain, str(path), force=True)
    else:
        with open(path, "w") as fh:
            fh.write(text)
    return str(path)


MULTI = ">chr1\nACGT\nNNac\n>chr2\nGG\n>chrX\ntttt\n"


# ---------------------------------------------------------------------------
# FastaRecord / _Sequence
# ---------------------------------------------------------------------------

def test_fasta_record_stores_bytes_and_repr():
    rec = FastaRecord("chr1", "ACGTN")
    assert rec.id == "chr1"
    assert rec.seq._data == b"ACGTN"
    assert len(rec.seq) == 5
    assert repr(rec) == "FastaRecord(id='chr1', length=5)"


def test_fasta_record_accepts_bytes_unchanged():
    rec = FastaRecord("2", b"acg")
    assert rec.seq._data == b"acg"
    assert len(rec.seq) == 3


# ---------------------------------------------------------------------------
# _open_fasta_handle
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("name", ["a.fa", "a.fasta", "A.FA", "a.FASTA"])
def test_fasta_open_handle_plain_extensions(tmp_path, name):
    path = _write(tmp_path / name, ">1\nAC\n")
    with _open_fasta_handle(path) as fh:
        assert fh.read() == ">1\nAC\n"


@pytest.mark.parametrize("name", ["a.fa.gz", "a.fasta.gz", "A.FA.GZ"])
def test_fasta_open_handle_gzip(tmp_path, name):
    path = _write(tmp_path / name, ">1\nAC\n", compress="gzip")
    with _open_fasta_handle(path) as fh:
        assert fh.read() == ">1\nAC\n"


def test_fasta_open_handle_bgzip_warns_and_reads(tmp_path):
    path = _write(tmp_path / "a.fa.bgz", ">1\nAC\n", compress="bgzip")
    with pytest.warns(UserWarning, match="BGZF file detected"):
        fh = _open_fasta_handle(path)
    with fh:
        assert fh.read() == ">1\nAC\n"


@pytest.mark.parametrize("name", ["a.txt", "a.fa.zip", "a"])
def test_fasta_open_handle_rejects_unknown_extension(tmp_path, name):
    path = _write(tmp_path / name, ">1\nAC\n")
    with pytest.raises(ValueError, match="Unrecognized FASTA file extension"):
        _open_fasta_handle(path)


# ---------------------------------------------------------------------------
# parse_fasta_simple
# ---------------------------------------------------------------------------

def test_fasta_simple_parser_multi_record_and_wrapping():
    text = ">chr1 some description\nACG\nTAC\nG\n>chr2\nNNNN\n"
    assert list(parse_fasta_simple(io.StringIO(text))) == [
        ("chr1 some description", "ACGTACG"),
        ("chr2", "NNNN"),
    ]


def test_fasta_simple_parser_skips_leading_text_and_cleans_whitespace():
    text = "; comment\n\n>1\r\nAC GT\r\n  TT\n>2\n"
    # leading junk ignored, internal spaces and \r removed, empty last record kept
    assert list(parse_fasta_simple(io.StringIO(text))) == [("1", "ACGTTT"), ("2", "")]


def test_fasta_simple_parser_keeps_case():
    assert list(parse_fasta_simple(io.StringIO(">1\nacgtNNnn\n"))) == [("1", "acgtNNnn")]


@pytest.mark.parametrize("text", ["", "\n\n", "no header here\nACGT\n"])
def test_fasta_simple_parser_no_records(text):
    assert list(parse_fasta_simple(io.StringIO(text))) == []


def test_fasta_simple_parser_empty_middle_record():
    text = ">a\n>b\nAC\n"
    assert list(parse_fasta_simple(io.StringIO(text))) == [("a", ""), ("b", "AC")]


# ---------------------------------------------------------------------------
# parse_fasta / load_fasta_auto
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("compress", [None, "gzip"])
def test_fasta_parse_dict_both_backends(tmp_path, backend, compress):
    name = "r.fa.gz" if compress else "r.fa"
    path = _write(tmp_path / name, MULTI, compress=compress)
    assert parse_fasta(path) == {"chr1": "ACGTNNac", "chr2": "GG", "chrX": "tttt"}


def test_fasta_parse_bgzip_both_backends(tmp_path, backend):
    path = _write(tmp_path / "r.fa.bgz", MULTI, compress="bgzip")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        assert parse_fasta(path) == {"chr1": "ACGTNNac", "chr2": "GG", "chrX": "tttt"}


def test_fasta_parse_iterator_both_backends(tmp_path, backend):
    path = _write(tmp_path / "r.fa", MULTI)
    it = parse_fasta(path, as_dict=False)
    assert not isinstance(it, dict)
    assert list(it) == [("chr1", "ACGTNNac"), ("chr2", "GG"), ("chrX", "tttt")]


def test_fasta_parse_empty_file_both_backends(tmp_path, backend):
    path = _write(tmp_path / "e.fa", "")
    assert parse_fasta(path) == {}
    assert list(parse_fasta(path, as_dict=False)) == []


def test_fasta_parse_header_description(tmp_path, backend):
    path = _write(tmp_path / "d.fa", ">chr1 AC:CM000663.2 len=4\nACGT\n")
    key = "chr1" if backend == "pysam" else "chr1 AC:CM000663.2 len=4"
    assert parse_fasta(path) == {key: "ACGT"}


def test_fasta_parse_pysam_failure_falls_back_dict(tmp_path, pysam_broken):
    path = _write(tmp_path / "r.fa", MULTI)
    with pytest.warns(UserWarning, match="falling back"):
        out = parse_fasta(path)
    assert out == {"chr1": "ACGTNNac", "chr2": "GG", "chrX": "tttt"}


def test_fasta_parse_pysam_failure_falls_back_iterator(tmp_path, pysam_broken):
    path = _write(tmp_path / "r.fa", MULTI)
    with pytest.warns(UserWarning, match="falling back"):
        out = list(parse_fasta(path, as_dict=False))
    assert out == [("chr1", "ACGTNNac"), ("chr2", "GG"), ("chrX", "tttt")]


def test_fasta_parse_missing_file_raises(tmp_path, backend):
    missing = str(tmp_path / "missing.fa")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        with pytest.raises(FileNotFoundError):
            parse_fasta(missing)


def test_fasta_load_auto_seqrecord_both_backends(tmp_path, backend):
    path = _write(tmp_path / "r.fa.gz", MULTI, compress="gzip")
    recs = list(load_fasta_auto(path))
    assert [r.id for r in recs] == ["chr1", "chr2", "chrX"]
    assert [r.seq._data for r in recs] == [b"ACGTNNac", b"GG", b"tttt"]


def test_fasta_load_auto_tuples_both_backends(tmp_path, backend):
    path = _write(tmp_path / "r.fa", MULTI)
    assert list(load_fasta_auto(path, as_seqrecord=False)) == [
        ("chr1", "ACGTNNac"), ("chr2", "GG"), ("chrX", "tttt"),
    ]


@pytest.mark.parametrize("as_seqrecord", [True, False])
def test_fasta_load_auto_pysam_failure_falls_back(tmp_path, pysam_broken, as_seqrecord):
    path = _write(tmp_path / "r.fa", ">1\nAC\n>2\nG\n")
    with pytest.warns(UserWarning, match="falling back"):
        out = list(load_fasta_auto(path, as_seqrecord=as_seqrecord))
    if as_seqrecord:
        assert [(r.id, r.seq._data) for r in out] == [("1", b"AC"), ("2", b"G")]
    else:
        assert out == [("1", "AC"), ("2", "G")]


# ---------------------------------------------------------------------------
# write_fasta
# ---------------------------------------------------------------------------

@pytest.mark.parametrize(
    "wrap, expected",
    [
        (4, ">s\nACGT\nACGT\nAC\n"),
        (5, ">s\nACGTA\nCGTAC\n"),
        (10, ">s\nACGTACGTAC\n"),
        (60, ">s\nACGTACGTAC\n"),
        (0, ">s\nACGTACGTAC\n"),
        (None, ">s\nACGTACGTAC\n"),
        (-1, ">s\nACGTACGTAC\n"),
    ],
)
def test_fasta_write_wrapping(tmp_path, wrap, expected):
    path = str(tmp_path / "o.fa")
    write_fasta({"s": "ACGTACGTAC"}, path, wrap=wrap)
    with open(path) as fh:
        assert fh.read() == expected


def test_fasta_write_iterator_cleans_title_and_appends(tmp_path):
    path = str(tmp_path / "o.fa")
    write_fasta([("chr1\r\n", "AC")], path)
    write_fasta(iter([("chr2", "")]), path, mode="a")
    with open(path) as fh:
        # empty sequence writes no sequence line at all
        assert fh.read() == ">chr1\nAC\n>chr2\n"


def test_fasta_write_gzip_roundtrip(tmp_path, backend):
    path = str(tmp_path / "o.fa.gz")
    write_fasta({"1": "ACGTN", "X": "nnacgt"}, path, wrap=3)
    with gzip.open(path, "rt") as fh:
        assert fh.read() == ">1\nACG\nTN\n>X\nnna\ncgt\n"
    assert parse_fasta(path) == {"1": "ACGTN", "X": "nnacgt"}


def test_fasta_write_bgz_extension_warns_and_writes_gzip(tmp_path):
    path = str(tmp_path / "o.fa.bgz")
    with pytest.warns(UserWarning, match="not BGZF"):
        write_fasta({"1": "AC"}, path)
    with gzip.open(path, "rt") as fh:
        assert fh.read() == ">1\nAC\n"


# ---------------------------------------------------------------------------
# get_fasta_record
# ---------------------------------------------------------------------------

def test_fasta_get_record_found_and_missing(tmp_path, backend):
    path = _write(tmp_path / "r.fa", ">chr1 desc\nAC\nGT\n>chr2\nNN\n")
    assert get_fasta_record(path, "chr1") == "ACGT"
    assert get_fasta_record(path, "chr2") == "NN"
    assert get_fasta_record(path, "chr3") is None
    # name match is exact: "1" must not match "chr1"
    assert get_fasta_record(path, "1") is None


def test_fasta_get_record_last_and_empty(tmp_path, backend):
    path = _write(tmp_path / "r.fa.gz", ">a\n>b\nTTT\n", compress="gzip")
    assert get_fasta_record(path, "a") == ""
    assert get_fasta_record(path, "b") == "TTT"


def test_fasta_get_record_pysam_failure_falls_back(tmp_path, pysam_broken):
    path = _write(tmp_path / "r.fa", ">chr1 desc\nAC\n")
    with pytest.warns(UserWarning, match="falling back"):
        assert get_fasta_record(path, "chr1") == "AC"
    with pytest.warns(UserWarning, match="falling back"):
        assert get_fasta_record(path, "chrZ") is None


# ---------------------------------------------------------------------------
# load_fasta_filtered
# ---------------------------------------------------------------------------

@pytest.mark.parametrize(
    "header, key",
    [
        ("1", 1), ("chr1", 1), ("Chr1", 1), ("22", 22),
        ("X", 23), ("chrX", 23), ("x", 23), ("chrx", 23), ("23", 23),
        ("Y", 24), ("24", 24),
        ("MT", 25), ("M", 25), ("chrM", 25), ("chrMT", 25), ("mt", 25), ("25", 25),
    ],
)
def test_fasta_filtered_chromosome_names(tmp_path, backend, log, header, key):
    path = _write(tmp_path / "r.fa", f">{header}\nacGT\n")
    out = load_fasta_filtered(path, ALL_CHR, ALL_CHR, log=log)
    assert list(out) == [key]
    assert out[key].id == header
    assert out[key].seq._data == b"acGT"


@pytest.mark.parametrize("header", ["26", "0", "scaffold_1", "chrUn_KI270302v1"])
def test_fasta_filtered_drops_unknown_contigs(tmp_path, backend, log, header):
    path = _write(tmp_path / "r.fa", f">{header}\nAC\n>2\nGG\n")
    out = load_fasta_filtered(path, ALL_CHR, ALL_CHR, log=log)
    assert list(out) == [2]


def test_fasta_filtered_requires_both_sets(tmp_path, backend, log):
    text = ">1\nA\n>2\nC\n>3\nG\n>X\nT\n"
    path = _write(tmp_path / "r.fa.gz", text, compress="gzip")
    out = load_fasta_filtered(path, {1, 2, 23}, {2, 3, 23}, log=log)
    assert sorted(out) == [2, 23]
    assert out[2].seq._data == b"C"
    assert out[23].seq._data == b"T"


def test_fasta_filtered_default_log_and_mapper(tmp_path, backend):
    path = _write(tmp_path / "r.fa", ">chr2\nNNN\n")
    out = load_fasta_filtered(path, {2}, {2})
    assert out[2].seq._data == b"NNN"


def test_fasta_filtered_empty_file(tmp_path, backend, log):
    path = _write(tmp_path / "e.fa", "")
    assert load_fasta_filtered(path, ALL_CHR, ALL_CHR, log=log) == {}


def test_fasta_filtered_pysam_failure_falls_back(tmp_path, pysam_broken, log):
    path = _write(tmp_path / "r.fa", ">chr1\nAC\nGT\n>chr9\nT\n>chrY\nNN\n")
    with pytest.warns(UserWarning, match="falling back"):
        out = load_fasta_filtered(path, {1, 24}, {1, 24}, log=log)
    assert sorted(out) == [1, 24]
    assert out[1].seq._data == b"ACGT"
    assert out[24].seq._data == b"NN"


@pytest.mark.xfail(
    strict=True,
    reason="pure-Python fallback of load_fasta_filtered uses the full header line "
    "('chr1 desc') as the name, so records with a description are dropped; "
    "the pysam path uses the first word and keeps them",
)
def test_fasta_filtered_fallback_header_with_description(tmp_path, monkeypatch, log):
    monkeypatch.setattr(F, "PYSAM_AVAILABLE", False)
    path = _write(tmp_path / "r.fa", ">chr1 AC:CM000663.2\nAC\n>chr2 desc\nGG\n")
    out = load_fasta_filtered(path, {1, 2}, {1, 2}, log=log)
    assert sorted(out) == [1, 2]


class _StubMapper:
    """Mapper whose to_numeric returns digit strings as str and raises on anything else."""
    _sumstats_format = "numeric"

    def to_numeric(self, name):
        if name.isdigit():
            return name
        raise ValueError(name)


def test_fasta_filtered_custom_mapper_str_and_error_paths(tmp_path, backend, log):
    # "7" -> mapper returns "7" -> int 7; "x" -> mapper raises -> upper "X";
    # "9" in chr-prefixed form -> "9" -> 9; "Un" -> "UN"
    text = ">7\nAC\n>x\nGG\n>chr9\nT\n>Un\nN\n"
    path = _write(tmp_path / "r.fa", text)
    out = load_fasta_filtered(path, {7, 9, "X"}, {7, 9, "X"}, mapper=_StubMapper(), log=log)
    assert sorted(out, key=str) == [7, 9, "X"]
    assert out["X"].seq._data == b"GG"
    assert out[9].seq._data == b"T"


def test_fasta_load_build_custom_mapper_str_and_error_paths(tmp_path, backend, log):
    # "7" -> "7" -> 7; "x" -> mapper raises -> kept as the stripped name "x"
    text = ">7\nAC\n>x\nGG\n>chr9\nT\n"
    path = _write(tmp_path / "r.fa", text)
    record, start, length = load_and_build_fasta_records(
        path, {7, "x"}, {7, "x"}, mapper=_StubMapper(), log=log
    )
    assert record.tolist() == [A, C, G, G]
    assert start == {7: 0, "x": 2}
    assert length == {7: 2, "x": 2}


# ---------------------------------------------------------------------------
# load_and_build_fasta_records
# ---------------------------------------------------------------------------

def test_fasta_load_build_codes_and_offsets(tmp_path, backend, log):
    text = ">chr1\nACGT\nNa\n>chr5\nTTT\n>chr2\nRY-\ng\n"
    path = _write(tmp_path / "r.fa", text)
    record, start, length = load_and_build_fasta_records(path, {1, 2}, {1, 2}, log=log)
    # chr1: A C G T N a  | chr2: R Y - g (IUPAC/gap keep ASCII codes)
    assert record.dtype == np.uint8
    assert record.tolist() == [A, C, G, T, N, A, 82, 89, 45, G]
    assert start == {1: 0, 2: 6}
    assert length == {1: 6, 2: 4}


def test_fasta_load_build_arrays_mode(tmp_path, backend, log):
    path = _write(tmp_path / "r.fa.gz", ">X\nNNNN\n>Y\ncg\n", compress="gzip")
    record, start, length = load_and_build_fasta_records(
        path, ALL_CHR, ALL_CHR, pos_as_dict=False, log=log
    )
    assert record.tolist() == [N, N, N, N, C, G]
    assert start.tolist() == [0, 4]
    assert length.tolist() == [4, 2]


def test_fasta_load_build_position_lookup_at_ends(tmp_path, backend, log):
    # 1-based POS p on chromosome c lives at record[start[c] + p - 1]
    path = _write(tmp_path / "r.fa", ">1\nACG\nT\n>2\nGCAT\n")
    record, start, length = load_and_build_fasta_records(path, {1, 2}, {1, 2}, log=log)
    assert record[start[1] + 1 - 1] == A          # first base of chr1
    assert record[start[1] + length[1] - 1] == T  # last base of chr1
    assert record[start[2] + 1 - 1] == G          # first base of chr2
    assert record[start[2] + length[2] - 1] == T  # last base of chr2
    assert start[2] + length[2] == len(record)    # one past the end is out of range


@pytest.mark.parametrize("pos_as_dict", [True, False])
def test_fasta_load_build_nothing_selected(tmp_path, backend, log, pos_as_dict):
    path = _write(tmp_path / "r.fa", ">scaffold\nAC\n>3\nGG\n")
    record, start, length = load_and_build_fasta_records(
        path, {1}, {1}, pos_as_dict=pos_as_dict, log=log
    )
    assert record.tolist() == []
    assert record.dtype == np.uint8
    if pos_as_dict:
        assert start == {} and length == {}
    else:
        assert start.tolist() == [] and length.tolist() == []


@pytest.mark.parametrize("pos_as_dict", [True, False])
def test_fasta_load_build_empty_file(tmp_path, backend, log, pos_as_dict):
    path = _write(tmp_path / "e.fa", "")
    record, start, length = load_and_build_fasta_records(
        path, {1}, {1}, pos_as_dict=pos_as_dict, log=log
    )
    assert record.tolist() == []
    if pos_as_dict:
        assert start == {} and length == {}
    else:
        assert start.dtype == np.int64 and len(start) == 0
        assert length.dtype == np.int64 and len(length) == 0


def test_fasta_load_build_default_log_and_mapper(tmp_path, backend):
    path = _write(tmp_path / "r.fa", ">MT\nAG\n")
    record, start, length = load_and_build_fasta_records(path, {25}, {25})
    assert record.tolist() == [A, G]
    assert start == {25: 0} and length == {25: 2}


def test_fasta_load_build_pysam_failure_falls_back(tmp_path, pysam_broken, log):
    path = _write(tmp_path / "r.fa", ">1\nAC\n>2\nGT\n")
    with pytest.warns(UserWarning, match="falling back"):
        record, start, length = load_and_build_fasta_records(path, {2}, {2}, log=log)
    assert record.tolist() == [G, T]
    assert start == {2: 0} and length == {2: 2}


@pytest.mark.xfail(
    strict=True,
    reason="load_and_build_fasta_records does not retry the upper-cased name, so "
    "lowercase 'chrx'/'x' headers are dropped, while load_fasta_filtered maps them to 23",
)
def test_fasta_load_build_lowercase_x_header(tmp_path, log):
    path = _write(tmp_path / "r.fa", ">chrx\nAC\n")
    _, start, length = load_and_build_fasta_records(path, {23}, {23}, log=log)
    assert start == {23: 0} and length == {23: 2}


@pytest.mark.xfail(
    strict=True,
    reason="pure-Python fallback of load_and_build_fasta_records uses the full header "
    "line ('chr1 desc') as the name, so records with a description are dropped",
)
def test_fasta_load_build_fallback_header_with_description(tmp_path, monkeypatch, log):
    monkeypatch.setattr(F, "PYSAM_AVAILABLE", False)
    path = _write(tmp_path / "r.fa", ">chr1 desc\nAC\n")
    record, start, length = load_and_build_fasta_records(path, {1}, {1}, log=log)
    assert record.tolist() == [A, C]


@pytest.mark.xfail(
    strict=True,
    reason="an empty sequence becomes np.array([''], dtype='<U0') -> one spurious 0 "
    "element, so the record array is longer than sum(lengths) and later "
    "chromosomes' starting positions point at the wrong bases",
)
def test_fasta_load_build_empty_record_keeps_offsets(tmp_path, log):
    path = _write(tmp_path / "r.fa", ">1\n>2\nAC\n")
    record, start, length = load_and_build_fasta_records(path, {1, 2}, {1, 2}, log=log)
    assert length == {1: 0, 2: 2}
    assert record.tolist() == [A, C]
    assert record[start[2]] == A


# ---------------------------------------------------------------------------
# build_fasta_records
# ---------------------------------------------------------------------------

def test_fasta_build_records_dict(log):
    recs = {1: FastaRecord("chr1", "ACGTN"), 23: FastaRecord("chrX", "nngt")}
    record, start, length = build_fasta_records(recs, log=log)
    assert record.dtype == np.uint8
    assert record.tolist() == [A, C, G, T, N, N, N, G, T]
    assert start == {1: 0, 23: 5}
    assert length == {1: 5, 23: 4}


def test_fasta_build_records_arrays_default_log():
    recs = {"a": FastaRecord("a", "G"), "b": FastaRecord("b", "TTA")}
    record, start, length = build_fasta_records(recs, pos_as_dict=False)
    assert record.tolist() == [G, T, T, A]
    assert start.tolist() == [0, 1]
    assert length.tolist() == [1, 3]


def test_fasta_build_matches_load_and_build(tmp_path, log):
    path = _write(tmp_path / "r.fa", ">chr3\nACGTNacgtn\n>chr4\nTG\n")
    filtered = load_fasta_filtered(path, {3, 4}, {3, 4}, log=log)
    r1, s1, l1 = build_fasta_records(filtered, log=log)
    r2, s2, l2 = load_and_build_fasta_records(path, {3, 4}, {3, 4}, log=log)
    assert r1.tolist() == r2.tolist() == [A, C, G, T, N, A, C, G, T, N, T, G]
    assert s1 == s2 == {3: 0, 4: 10}
    assert l1 == l2 == {3: 10, 4: 2}
