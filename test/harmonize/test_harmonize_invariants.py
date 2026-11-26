"""Invariants of ``harmonize()`` on the catalog in ``dirty_harmonize_cases.py``.

Properties that must hold for any input: row order and splitting the table do not change the
result; aligned alleles agree with the FASTA or the panel; a row's statistics are flipped exactly
when STATUS records a swap or a strand flip, and the flip is the documented one; harmonised rows
get a full SNPID; removed rows are accounted for in the step record.
"""
from __future__ import annotations

import csv
import math
import subprocess

import numpy as np
import pandas as pd
import pytest
from dirty_harmonize_cases import (
    CASES,
    COLUMNS,
    CONTIGS,
    fasta_text,
    position,
    sumstats_rows,
    vcf_text,
)

from gwaslab_agent.schema import status
from gwaslab_agent.sumstats.sumstats import Sumstats

pytestmark = pytest.mark.tool("bcftools", "bgzip", "tabix")

ROWS = sumstats_rows(CASES)
INPUT = {r["CASE"]: r for r in ROWS}
FIELDS = ("chr", "pos", "allele", "align", "source", "strand", "panel", "fixed", "snpid", "rsid", "dup")
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _rc(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def _write(path, rows):
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(COLUMNS), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return path


@pytest.fixture(scope="module")
def refs(tmp_path_factory):
    d = tmp_path_factory.mktemp("harm_inv")
    (d / "ref.fa").write_text(fasta_text(CASES))
    (d / "panel.vcf").write_text(vcf_text(CASES))
    subprocess.run(["bgzip", "-f", str(d / "panel.vcf")], check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", str(d / "panel.vcf.gz")], check=True)
    sequence = {}
    name = None
    for line in (d / "ref.fa").read_text().splitlines():
        if line.startswith(">"):
            name = line[1:]
            sequence[name] = []
        else:
            sequence[name].append(line)
    return {"dir": d, "fasta": d / "ref.fa", "vcf": d / "panel.vcf.gz",
            "seq": {k: "".join(v) for k, v in sequence.items()}}


def _harmonize(refs, rows, name, **kwargs) -> Sumstats:
    s = Sumstats(sumstats=str(_write(refs["dir"] / name, rows)), fmt="gwaslab", other=["CASE"], verbose=False)
    s.harmonize(basic_check=True, ref_seq=str(refs["fasta"]), ref_infer=str(refs["vcf"]),
                ref_rsid_vcf=str(refs["vcf"]), verbose=False, **kwargs)
    return s


@pytest.fixture(scope="module", params=[False, True], ids=["keep", "remove"])
def base(request, refs):
    return request.param, _harmonize(refs, ROWS, f"base_{request.param}.tsv", remove=request.param)


def _canonical(data: pd.DataFrame) -> pd.DataFrame:
    out = data.assign(CASE=data["CASE"].astype(str)).set_index("CASE").sort_index()
    for name in FIELDS:
        out[f"STATUS.{name}"] = status.get(out["STATUS"], name).astype(str)
    out = out.drop(columns="STATUS")
    return out.astype({c: object for c in out.columns if isinstance(out[c].dtype, pd.CategoricalDtype)})


def _assert_same(a, b, what):
    a, b = _canonical(a), _canonical(b)
    assert list(a.index) == list(b.index), f"{what}: kept rows differ"
    for col in a.columns:
        x, y = a[col], b[col]
        same = (x.isna() & y.isna()) | (x == y).fillna(False)
        assert same.all(), f"{what}: {col} differs for {list(x.index[~same])[:5]}"


@pytest.mark.parametrize("seed", [3, 4])
def test_row_order_does_not_matter(refs, base, seed):
    remove, ref = base
    shuffled = [ROWS[i] for i in np.random.default_rng(seed).permutation(len(ROWS))]
    _assert_same(ref.data, _harmonize(refs, shuffled, f"shuffled_{seed}_{remove}.tsv", remove=remove).data,
                 f"shuffled (seed {seed})")


def test_halves_give_the_same_rows(refs, base):
    remove, ref = base
    half = len(ROWS) // 2
    parts = [_harmonize(refs, rows, f"half{i}_{remove}.tsv", remove=remove).data
             for i, rows in enumerate((ROWS[:half], ROWS[half:]))]
    _assert_same(ref.data, pd.concat(parts, ignore_index=True), "two halves")


def _field(data, name):
    return status.get(data["STATUS"], name).astype(str)


def test_aligned_alleles_agree_with_the_fasta(refs, base):
    _, ref = base
    d = ref.data
    problems = []
    for i, row in d[(_field(d, "align") == "match") & (_field(d, "source") == "fasta")].iterrows():
        contig = "X" if int(row["CHR"]) == 23 else str(int(row["CHR"]))
        nea, start = str(row["NEA"]), int(row["POS"]) - 1
        if refs["seq"][contig][start:start + len(nea)] != nea:
            problems.append(f"{row['CASE']}: NEA {nea} is not the FASTA sequence at {contig}:{row['POS']}")
    assert not problems, "; ".join(problems)


def test_panel_aligned_alleles_follow_the_panel_record(base):
    _, ref = base
    d = ref.data
    by_case = {c.id: c for c in CASES}
    problems = []
    for _, row in d[(_field(d, "align") == "match") & (_field(d, "source") == "panel_af")].iterrows():
        records = {(r, a) for r, a, *_ in by_case[str(row["CASE"])].panel}
        if (str(row["NEA"]), str(row["EA"])) not in records:
            problems.append(f"{row['CASE']}: NEA/EA {row['NEA']}/{row['EA']} not a panel REF/ALT")
    assert not problems, "; ".join(problems)


def test_inference_columns_have_typed_dtypes(base):
    """RAF is float64, STRAND a string column; lookup temporaries are not left behind."""
    _, ref = base
    d = ref.data
    assert d["RAF"].dtype == np.float64
    assert d["STRAND"].dtype == pd.StringDtype()
    assert set(d["STRAND"].dropna()) <= {"+", "-", "?"}
    assert not {"ALLELE_FLIPPED", "_INDEL_SWAPPED_AF"} & set(d.columns)
    # A swapped-order record (REF=EA, ALT=NEA, AF 0.2) gives RAF = 1 - 0.2 for EA.
    raf = d.set_index(d["CASE"].astype(str))["RAF"]
    assert raf["pal-swapped-only-forward"] == pytest.approx(0.8)
    assert raf["pal-forward"] == pytest.approx(0.2)


def _close(a, b):
    return math.isclose(float(a), float(b), rel_tol=1e-6)


def test_statistics_flip_exactly_when_status_records_it(base):
    """Flipped iff ``fixed`` has swapped XOR strand_flipped; a flip is the documented transformation."""
    _, ref = base
    d = ref.data
    fixed = _field(d, "fixed")
    problems = []
    for i, row in d.iterrows():
        src = INPUT[str(row["CASE"])]
        flags = set(fixed[i].split("|"))
        expect_flip = ("swapped" in flags) != ("strand_flipped" in flags)
        flipped = float(row["BETA"]) * float(src["BETA"]) < 0
        if flipped != expect_flip:
            problems.append(f"{row['CASE']}: BETA flipped={flipped}, fixed={fixed[i]}")
            continue
        if flipped:
            checks = {"Z": -float(src["Z"]), "OR": 1 / float(src["OR"]), "OR_95L": 1 / float(src["OR_95U"]),
                      "OR_95U": 1 / float(src["OR_95L"])}
            if src["EAF"]:
                checks["EAF"] = 1 - float(src["EAF"])
            direction = src["DIRECTION"].translate(str.maketrans("+-", "-+"))
        else:
            checks = {k: float(src[k]) for k in ("Z", "OR", "OR_95L", "OR_95U")}
            if src["EAF"]:
                checks["EAF"] = float(src["EAF"])
            direction = src["DIRECTION"]
        bad = [k for k, v in checks.items() if not _close(row[k], v)]
        if str(row["DIRECTION"]) != direction:
            bad.append("DIRECTION")
        if bad:
            problems.append(f"{row['CASE']}: {bad} inconsistent with flipped={flipped}")
        alleles_in = {src["EA"], src["NEA"]}
        alleles_out = {str(row["EA"]), str(row["NEA"])}
        if "rc" in flags:
            alleles_in = {_rc(a) for a in alleles_in}
        if alleles_out != alleles_in:
            problems.append(f"{row['CASE']}: alleles {alleles_out} not the input pair {alleles_in}")
    assert not problems, "; ".join(problems)


def test_harmonised_rows_have_a_full_snpid(base):
    _, ref = base
    d = ref.data
    harmonised = status.is_status(d["STATUS"], preset="harmonised")
    snpid = _field(d, "snpid")
    built = d["CHR"].astype(str) + ":" + d["POS"].astype(str) + ":" + d["NEA"].astype(str) + ":" + d["EA"].astype(str)
    bad = d.loc[harmonised & ((snpid != "built_full") | (d["SNPID"].astype(str) != built)), "CASE"].tolist()
    assert not bad, f"harmonised rows without CHR:POS:NEA:EA SNPID: {bad}"
    not_harmonised = d.loc[~harmonised & (snpid == "built_full"), "CASE"].tolist()
    assert not not_harmonised, f"built_full SNPID on rows that are not harmonised: {not_harmonised}"


def test_removed_rows_are_logged(base):
    _, ref = base
    step = next(st for st in ref.meta["gwaslab"]["steps"] if st["op"].endswith("harmonize"))
    removed = step["rows_in"] - step["rows_out"]
    logged = sum(e["n"] for e in step["events"] if e["kind"] == "rows_removed")
    assert step["rows_in"] == len(ROWS)
    assert logged == removed, f"log reports {logged} removed rows, the table lost {removed}"


def test_every_case_position_is_on_its_contig():
    """Guard for the fixture itself: each case fits its contig."""
    for i, case in enumerate(CASES):
        assert position(i) + len(case.ref) < CONTIGS[case.chrom]
