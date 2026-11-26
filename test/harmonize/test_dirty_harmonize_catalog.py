"""Row-by-row checks of ``Sumstats.harmonize()`` on the catalog in ``dirty_harmonize_cases.py``.

A synthetic FASTA and a bgzipped, tabix-indexed VCF (AF and rsID) are built from the cases, all
rows are written to one TSV and the public entry point runs once with every reference stage:
``harmonize(basic_check=True, ref_seq=..., ref_infer=..., ref_rsid_vcf=...)``.
"""
from __future__ import annotations

import csv
import subprocess

import pandas as pd
import pytest
from dirty_harmonize_cases import (
    CASES,
    COLUMNS,
    Case,
    close,
    fasta_text,
    flipped_stats,
    sumstats_rows,
    vcf_text,
)

from gwaslab_agent.schema import status
from gwaslab_agent.sumstats.sumstats import Sumstats

pytestmark = pytest.mark.tool("bcftools", "bgzip", "tabix")


def _write_tsv(path, rows):
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(COLUMNS), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return path


@pytest.fixture(scope="module")
def refs(tmp_path_factory):
    d = tmp_path_factory.mktemp("harm_refs")
    fasta = d / "ref.fa"
    fasta.write_text(fasta_text(CASES))
    vcf = d / "panel.vcf"
    vcf.write_text(vcf_text(CASES))
    subprocess.run(["bgzip", "-f", str(vcf)], check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", f"{vcf}.gz"], check=True)
    return {"fasta": fasta, "vcf": d / "panel.vcf.gz", "dir": d}


def _harmonize(refs, path, **kwargs) -> Sumstats:
    s = Sumstats(sumstats=str(path), fmt="gwaslab", other=["CASE"], verbose=False)
    s.harmonize(basic_check=True, ref_seq=str(refs["fasta"]), ref_infer=str(refs["vcf"]),
                ref_rsid_vcf=str(refs["vcf"]), verbose=False, **kwargs)
    return s


@pytest.fixture(scope="module")
def outputs(refs):
    path = _write_tsv(refs["dir"] / "sumstats.tsv", sumstats_rows(CASES))
    return {remove: _harmonize(refs, path, remove=remove).data for remove in (False, True)}


def _observed(row: pd.DataFrame, key: str):
    if key.startswith("status."):
        values = status.get(row["STATUS"], key.split(".", 1)[1]).astype(object)
        return values.iloc[0]
    if key not in row.columns:
        return f"<column {key} absent>"
    return row[key].iloc[0]


def _same(observed, expected) -> bool:
    if expected is None:
        return observed is None or pd.isna(observed)
    if observed is None or (not isinstance(observed, str) and pd.isna(observed)):
        return False
    if isinstance(expected, float):
        return close(observed, expected)
    if isinstance(expected, int):
        return float(observed) == expected
    return str(observed) == str(expected)


def _problems(data: pd.DataFrame, case: Case) -> list[str]:
    row = data[data["CASE"].astype(str) == case.id]
    if len(row) != 1:
        return [f"expected one output row, got {len(row)}"]
    expected = {**flipped_stats(case), **case.expect}
    return [f"{key}: expected {value!r}, got {_observed(row, key)!r}"
            for key, value in expected.items() if not _same(_observed(row, key), value)]


def _params():
    for remove, mode in ((False, "keep"), (True, "remove")):
        for case in CASES:
            marks = [pytest.mark.xfail(reason=case.issue, strict=True)] if case.issue else []
            yield pytest.param(case, remove, id=f"{mode}-{case.id}", marks=marks)


@pytest.mark.parametrize("case,remove", list(_params()))
def test_harmonize_row(outputs, case: Case, remove: bool):
    problems = _problems(outputs[remove], case)
    assert not problems, f"[{case.basis}] {case.note} (remove={remove}): " + "; ".join(problems)


def _rerun(refs, name):
    path = _write_tsv(refs["dir"] / name, sumstats_rows(CASES))
    s = _harmonize(refs, path, remove=False)
    first = s.data.copy()
    s.harmonize(basic_check=True, ref_seq=str(refs["fasta"]), ref_infer=str(refs["vcf"]),
                ref_rsid_vcf=str(refs["vcf"]), verbose=False)
    key = lambda d: d.sort_values("CASE").set_index("CASE")
    return key(first), key(s.data)


def test_harmonize_twice_changes_nothing(refs):
    """A second harmonize() on the harmonized table flips nothing and keeps the reference decisions."""
    first, second = _rerun(refs, "again.tsv")
    cols = ["EA", "NEA", "EAF", "BETA", "Z", "OR", "OR_95L", "OR_95U", "DIRECTION", "rsID", "SNPID"]
    pd.testing.assert_frame_equal(first[cols], second[cols], check_dtype=False, check_categorical=False)
    for name in ("chr", "pos", "allele", "align", "source", "strand", "panel", "fixed", "snpid"):
        a, b = (status.get(t["STATUS"], name).astype(str) for t in (first, second))
        assert a.equals(b), f"STATUS {name} changed on rerun: {a[a != b].to_dict()} -> {b[a != b].to_dict()}"


def test_harmonize_twice_keeps_rsid_provenance(refs):
    first, second = _rerun(refs, "again_rsid.tsv")
    a, b = (status.get(t["STATUS"], "rsid").astype(str) for t in (first, second))
    assert a.equals(b), f"rsid changed on rerun: {a[a != b].to_dict()} -> {b[a != b].to_dict()}"


def test_basic_check_after_harmonize_keeps_id_provenance(refs, outputs):
    """basic_check() on a harmonized table keeps assigned rsIDs and built SNPIDs; edited IDs are reclassified."""
    path = _write_tsv(refs["dir"] / "provenance.tsv", sumstats_rows(CASES))
    s = _harmonize(refs, path, remove=False)
    before = s.data.set_index("CASE").sort_index()
    edited = before.index[status.get(before["STATUS"], "rsid") == "assigned"][:2]
    built = before.index[status.get(before["STATUS"], "snpid") == "built_full"][:1]
    data = s.data.copy()
    data["rsID"] = data["rsID"].astype(object)
    data["SNPID"] = data["SNPID"].astype(object)
    data.loc[data["CASE"] == edited[0], "rsID"] = "."
    data.loc[data["CASE"] == edited[1], "rsID"] = "abc"
    data.loc[data["CASE"] == built[0], "SNPID"] = "my_variant"
    s.data = data
    s.basic_check(verbose=False)
    after = s.data.set_index("CASE").sort_index()
    expect_rsid = status.get(before["STATUS"], "rsid").astype(str)
    expect_rsid[edited[0]], expect_rsid[edited[1]] = "missing", "invalid"
    expect_snpid = status.get(before["STATUS"], "snpid").astype(str)
    expect_snpid[built[0]] = "other"
    pd.testing.assert_series_equal(status.get(after["STATUS"], "rsid").astype(str), expect_rsid, check_names=False)
    pd.testing.assert_series_equal(status.get(after["STATUS"], "snpid").astype(str), expect_snpid, check_names=False)


# ---------------------------------------------------------------- cases that need their own references

def _single(tmp_path, *, fasta, vcf, rows, **kwargs):
    (tmp_path / "ref.fa").write_text(fasta)
    (tmp_path / "panel.vcf").write_text(vcf)
    subprocess.run(["bgzip", "-f", str(tmp_path / "panel.vcf")], check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", str(tmp_path / "panel.vcf.gz")], check=True)
    path = _write_tsv(tmp_path / "s.tsv", rows)
    refs = {"fasta": tmp_path / "ref.fa", "vcf": tmp_path / "panel.vcf.gz", "dir": tmp_path}
    return _harmonize(refs, path, **kwargs).data


def _vcf(contig, records):
    head = ["##fileformat=VCFv4.2", f"##contig=<ID={contig},length=20000>",
            '##INFO=<ID=AF,Number=A,Type=Float,Description="ALT allele frequency">',
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
    return "\n".join(head + [f"{contig}\t{pos}\t{rid}\t{ref}\t{alt}\t.\tPASS\tAF={af}"
                             for pos, rid, ref, alt, af in records]) + "\n"


def _fasta(contig, bases):
    seq = bytearray(b"C" * 20000)
    for pos, base in bases.items():
        seq[pos - 1:pos - 1 + len(base)] = base.encode()
    return f">{contig}\n" + "\n".join(seq[i:i + 60].decode() for i in range(0, len(seq), 60)) + "\n"


def _row(case, pos, ea, nea, eaf, chrom="1"):
    from dirty_harmonize_cases import STATS
    return {"CASE": case, "rsID": "", "CHR": chrom, "POS": str(pos), "EA": ea, "NEA": nea, "EAF": str(eaf),
            **{k: str(v) for k, v in STATS.items()}}


def test_multiallelic_panel_record(tmp_path):
    """[proposed] A multi-ALT record (AF Number=A) gives the palindrome the AF of its own ALT."""
    data = _single(tmp_path, fasta=_fasta("1", {1000: "A"}), vcf=_vcf("1", [(1000, "rs1", "A", "G,T", "0.1,0.2")]),
                   rows=[_row("pal", 1000, "T", "A", 0.8)])
    assert status.get(data["STATUS"], "strand").iloc[0] == "reverse"
    assert close(data["EAF"].iloc[0], 0.2) and close(data["BETA"].iloc[0], -0.1)
    assert data["rsID"].iloc[0] == "rs1"


def test_chr_prefixed_references(tmp_path):
    """[proposed] FASTA and VCF contigs named chr1 match sumstats CHR 1 (#208)."""
    data = _single(tmp_path, fasta=_fasta("chr1", {1000: "A"}), vcf=_vcf("chr1", [(1000, "rs1", "A", "G", 0.3)]),
                   rows=[_row("swap", 1000, "A", "G", 0.7)])
    assert status.get(data["STATUS"], "align").iloc[0] == "match"
    assert (data["EA"].iloc[0], data["NEA"].iloc[0]) == ("G", "A")
    assert data["rsID"].iloc[0] == "rs1"


def test_same_variant_in_both_orders_is_deduplicated(tmp_path):
    """[doc] remove=True deduplicates after alignment: A/G and G/A at one site become one variant."""
    rows = [_row("ga", 1000, "G", "A", 0.3), _row("ag", 1000, "A", "G", 0.7)]
    rows[1]["P"] = "0.5"
    data = _single(tmp_path, fasta=_fasta("1", {1000: "A"}), vcf=_vcf("1", [(1000, "rs1", "A", "G", 0.3)]),
                   rows=rows, remove=True)
    assert data["CASE"].astype(str).tolist() == ["ga"]
