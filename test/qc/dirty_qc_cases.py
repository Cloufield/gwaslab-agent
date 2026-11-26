"""Dirty-row catalog for Basic QC: one input row per case, with its expected outcome.

Each case changes a few fields of a clean base row, written as text the way a summary-statistics
file holds them. The expected outcome is written from the rules in docs/QCDecisionTree.md and
the sanity ranges in docs/reference/columns.md, not copied from gwaslab_agent output. ``basis`` says
where the expectation comes from:

``doc``       the documented rule states the outcome.
``proposed``  no documented rule covers the input; the outcome is the one a careful analyst
              would expect. A failure here is a question for the maintainer, not a proven bug.

``removed`` says when the row disappears from ``basic_check``:

``never``     kept with ``remove=False`` and ``remove=True``.
``always``    removed with either setting (hard bounds, statistic ranges).
``remove``    kept with ``remove=False`` and removed with ``remove=True``.

``expect`` lists output values of a kept row: column names compare with the output value
(``None`` means missing), ``status.<field>`` compares with the value name of that STATUS field.
The same values are checked in the ``remove=True`` run when the row survives it.

Deduplication cases (``DEDUP_GROUPS``) run separately with ``remove_dup=True``.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

#: A clean row whose statistics agree with each other (BETA 0.1, SE 0.02 -> Z 5).
BASE: dict[str, str] = {
    "CHR": "1", "EA": "A", "NEA": "G", "EAF": "0.3",
    "BETA": "0.1", "SE": "0.02", "Z": "5", "CHISQ": "25",
    "P": "5.733031e-07", "MLOG10P": "6.241638",
    "OR": "1.105171", "OR_95L": "1.062580", "OR_95U": "1.149470",
    "N": "1000", "N_CASE": "400", "N_CONTROL": "600", "INFO": "0.95",
    # less common statistics: MAF from EAF, T and HR from the same effect, F = Z^2
    "MAF": "0.3", "T": "5", "F": "25", "HR": "1.105171", "DOF": "1",
}
COLUMNS: tuple[str, ...] = ("CASE", "SNPID", "rsID", "CHR", "POS") + tuple(k for k in BASE if k != "CHR")


@dataclass(frozen=True)
class Case:
    id: str
    note: str
    row: dict[str, str]
    removed: str = "never"
    expect: dict[str, Any] = field(default_factory=dict)
    basis: str = "doc"
    issue: str = ""                      # known discrepancy: the case runs as a strict xfail
    issue_modes: tuple[str, ...] = ("keep", "remove")


def _c(id, note, row, removed="never", basis="doc", issue="", issue_modes=("keep", "remove"), **expect):
    expect = {k.replace("status_", "status."): v for k, v in expect.items()}
    return Case(id, note, row, removed, expect, basis, issue, tuple(issue_modes))




CASES: list[Case] = [
    # ---------------------------------------------------------------- clean reference
    _c("clean", "Clean base row", {}, CHR=1, EA="A", NEA="G", status_chr="valid", status_pos="valid",
       status_allele="snp"),

    # ---------------------------------------------------------------- variant IDs
    _c("id-chrpos", "SNPID in CHR:POS:NEA:EA form", {"SNPID": "1:12345:G:A"}, status_snpid="chrpos"),
    _c("id-chrpos-prefix", "SNPID with chr prefix", {"SNPID": "chr1:12345:G:A"}, basis="proposed",
       status_snpid="chrpos"),
    _c("id-other", "SNPID that is an rsID", {"SNPID": "rs12345"}, status_snpid="other"),
    _c("id-missing-na", "SNPID 'NA'", {"SNPID": "NA"}, status_snpid="missing"),
    _c("id-missing-dot", "SNPID '.'", {"SNPID": "."}, status_snpid="missing"),
    _c("rsid-ok", "rsID rs-number", {"rsID": "rs4242"}, status_rsid="original"),
    _c("rsid-missing-dot", "rsID '.'", {"rsID": "."}, status_rsid="missing"),
    _c("rsid-missing-dash", "rsID '-'", {"rsID": "-"}, status_rsid="missing"),
    _c("rsid-missing-empty", "rsID empty", {"rsID": ""}, status_rsid="missing"),
    _c("rsid-number", "rsID without the rs prefix", {"rsID": "4242"}, status_rsid="invalid"),
    _c("rsid-merged", "Two rsIDs in one cell", {"rsID": "rs1;rs2"}, status_rsid="invalid"),
    _c("rsid-suffix", "rsID with an allele suffix", {"rsID": "rs4242:A:G"}, status_rsid="invalid"),

    # ---------------------------------------------------------------- CHR
    _c("chr-prefix-lower", "chr1", {"CHR": "chr1"}, CHR=1, status_chr="valid"),
    _c("chr-prefix-title", "Chr1", {"CHR": "Chr1"}, CHR=1, status_chr="valid"),
    _c("chr-prefix-upper", "CHR1", {"CHR": "CHR1"}, CHR=1, status_chr="valid"),
    _c("chr-leading-zero", "01", {"CHR": "01"}, CHR=1, status_chr="valid"),
    _c("chr-float-text", "1.0 (CHR written as a float)", {"CHR": "1.0"}, CHR=1,
       status_chr="valid"),
    _c("chr-prefix-zero", "chr01", {"CHR": "chr01"}, CHR=1, status_chr="valid"),
    _c("chr-mt-lower", "mt", {"CHR": "mt"}, CHR=25, status_chr="valid"),
    _c("chr-x", "X", {"CHR": "X"}, CHR=23, status_chr="valid"),
    _c("chr-x-lower", "x", {"CHR": "x"}, basis="proposed", CHR=23, status_chr="valid"),
    _c("chr-x-prefix", "chrX", {"CHR": "chrX"}, CHR=23, status_chr="valid"),
    _c("chr-23", "23", {"CHR": "23"}, CHR=23, status_chr="valid"),
    _c("chr-y", "Y", {"CHR": "Y"}, CHR=24, status_chr="valid"),
    _c("chr-mt", "MT", {"CHR": "MT"}, CHR=25, status_chr="valid"),
    _c("chr-m", "M", {"CHR": "M"}, CHR=25, status_chr="valid"),
    _c("chr-chrm", "chrM", {"CHR": "chrM"}, CHR=25, status_chr="valid"),
    _c("chr-26", "26 (no such human chromosome)", {"CHR": "26"}, "remove", status_chr="invalid"),
    _c("chr-300", "300", {"CHR": "300"}, "remove", status_chr="invalid"),
    _c("chr-xy", "XY (PLINK pseudo-autosomal code)", {"CHR": "XY"}, "remove", basis="proposed", CHR=None,
       status_chr="invalid"),
    _c("chr-alt-contig", "chr6_apd_hap1", {"CHR": "chr6_apd_hap1"}, "remove", CHR=None, status_chr="invalid"),
    _c("chr-zero", "0", {"CHR": "0"}, "always"),
    _c("chr-negative", "-1 (a negative label is unrecognized)", {"CHR": "-1"}, "remove", CHR=None, status_chr="invalid"),
    _c("chr-na", "NA", {"CHR": "NA"}, "remove", CHR=None, status_chr="invalid"),
    _c("chr-empty", "empty", {"CHR": ""}, "remove", CHR=None, status_chr="invalid"),

    # ---------------------------------------------------------------- POS
    _c("pos-thousands", "1,234,567", {"POS": "1,234,567"}, POS=1234567, status_pos="valid"),
    _c("pos-float-integral", "13.0", {"POS": "13.0"}, basis="proposed", POS=13, status_pos="valid"),
    _c("pos-sci", "1.5e+06 (R scientific notation)", {"POS": "1.5e+06"}, basis="proposed", POS=1500000,
       status_pos="valid"),
    _c("pos-float-fraction", "13.5", {"POS": "13.5"}, "remove", POS=None,
       status_pos="invalid"),
    _c("pos-max-ok", "249,999,999", {"POS": "249999999"}, POS=249999999, status_pos="valid"),
    _c("pos-upper", "250,000,000", {"POS": "250000000"}, "always"),
    _c("pos-huge", "1.23214E+13", {"POS": "1.23214E+13"}, "always"),
    _c("pos-zero", "0", {"POS": "0"}, "always"),
    _c("pos-negative", "-1", {"POS": "-1"}, "always"),
    _c("pos-text", "abc", {"POS": "abc"}, "remove", POS=None, status_pos="invalid"),
    _c("pos-na", "NA", {"POS": "NA"}, "remove", POS=None, status_pos="unchecked"),
    _c("pos-empty", "empty", {"POS": ""}, "remove", POS=None, status_pos="unchecked"),

    # ---------------------------------------------------------------- alleles
    _c("allele-lower", "a/g", {"EA": "a", "NEA": "g"}, EA="A", NEA="G", status_allele="snp"),
    _c("allele-insertion", "AG/A", {"EA": "AG", "NEA": "A"}, EA="AG", NEA="A", status_allele="insertion"),
    _c("allele-deletion", "A/AG", {"EA": "A", "NEA": "AG"}, EA="A", NEA="AG", status_allele="deletion"),
    _c("allele-mixed-case", "At/A", {"EA": "At", "NEA": "A"}, EA="AT", NEA="A", status_allele="insertion"),
    _c("allele-same", "A/A", {"EA": "A", "NEA": "A"}, "remove", status_allele="same"),
    _c("allele-same-long", "ACGT/ACGT", {"EA": "ACGT", "NEA": "ACGT"}, "remove", status_allele="same"),
    _c("allele-cnv", "A/<CN1>", {"EA": "A", "NEA": "<CN1>"}, "remove", status_allele="non_acgt"),
    _c("allele-star", "A/*", {"EA": "A", "NEA": "*"}, "remove", status_allele="non_acgt"),
    _c("allele-n", "A/N", {"EA": "A", "NEA": "N"}, "remove", status_allele="non_acgt"),
    _c("allele-iupac", "R/A", {"EA": "R", "NEA": "A"}, "remove", status_allele="non_acgt"),
    _c("allele-dash", "-/A", {"EA": "-", "NEA": "A"}, "remove", status_allele="non_acgt"),
    _c("allele-id", "I/D", {"EA": "I", "NEA": "D"}, "remove", status_allele="non_acgt"),
    _c("allele-missing", "A/(empty)", {"EA": "A", "NEA": ""}, "remove", NEA="N", status_allele="missing"),
    _c("allele-missing-na", "NA/G", {"EA": "NA", "NEA": "G"}, "remove", EA="N", status_allele="missing"),
    # normalization (normalize=True by default)
    _c("norm-suffix", "AT/GT trims the shared suffix", {"EA": "AT", "NEA": "GT", "POS": "5000000"},
       EA="A", NEA="G", POS=5000000, status_allele="snp", status_fixed="normalized"),
    _c("norm-prefix", "AC/AG trims the shared prefix, POS+1", {"EA": "AC", "NEA": "AG", "POS": "5000100"},
       EA="C", NEA="G", POS=5000101, status_allele="snp", status_fixed="normalized"),
    _c("norm-long-indel", "TAA/TA becomes TA/T", {"EA": "TAA", "NEA": "TA", "POS": "5000200"},
       EA="TA", NEA="T", POS=5000200, status_allele="insertion", status_fixed="normalized"),
    _c("norm-mnp-kept", "AC/GT has nothing to trim", {"EA": "AC", "NEA": "GT", "POS": "5000300"},
       EA="AC", NEA="GT", POS=5000300, status_allele="mnp"),

    # ---------------------------------------------------------------- statistics (row removed by default)
    _c("p-above-1", "P 1.1", {"P": "1.1"}, "always"),
    _c("p-negative", "P -0.01", {"P": "-0.01"}, "always"),
    _c("p-missing", "P empty", {"P": ""}, "always"),
    _c("p-nan", "P NaN", {"P": "NaN"}, "always"),
    _c("p-inf", "P inf", {"P": "inf"}, "always"),
    _c("p-comma-decimal", "P 5,7e-7 (decimal comma)", {"P": "5,7e-7"}, "always"),
    _c("p-zero", "P 0", {"P": "0"}, P=0.0),
    _c("p-one", "P 1", {"P": "1"}, P=1.0),
    _c("p-underflow", "P 1e-400 (underflows to 0 as float64)", {"P": "1e-400"}, basis="proposed"),
    _c("p-tiny", "P 1e-300", {"P": "1e-300"}, P=1e-300),
    _c("mlog10p-negative", "MLOG10P -1", {"MLOG10P": "-1"}, "always"),
    _c("mlog10p-huge", "MLOG10P 100000", {"MLOG10P": "100000"}, "always"),
    _c("mlog10p-large-ok", "MLOG10P 500 (P below float64 range)", {"MLOG10P": "500"}, MLOG10P=500.0),
    _c("eaf-above-1", "EAF 1.02", {"EAF": "1.02"}, "always"),
    _c("eaf-negative", "EAF -0.1", {"EAF": "-0.1"}, "always"),
    _c("eaf-zero", "EAF 0", {"EAF": "0"}, EAF=0.0),
    _c("eaf-one", "EAF 1", {"EAF": "1"}, EAF=1.0),
    _c("eaf-missing", "EAF empty", {"EAF": ""}, "always"),
    _c("beta-huge", "BETA 99999", {"BETA": "99999"}, "always"),
    _c("beta-neg-huge", "BETA -100.5", {"BETA": "-100.5"}, "always"),
    _c("beta-inf", "BETA inf", {"BETA": "inf"}, "always"),
    _c("beta-missing", "BETA empty", {"BETA": ""}, "always"),
    _c("beta-text", "BETA 'abc'", {"BETA": "abc"}, "always"),
    _c("se-negative", "SE -0.1", {"SE": "-0.1"}, "always"),
    _c("se-missing", "SE NA", {"SE": "NA"}, "always"),
    _c("se-zero", "SE 0 (inside the documented range)", {"SE": "0"}, SE=0.0),
    _c("z-huge", "Z 10000", {"Z": "10000"}, "always"),
    _c("chisq-negative", "CHISQ -1", {"CHISQ": "-1"}, "always"),
    _c("or-negative", "OR -1", {"OR": "-1"}, "always"),
    _c("or-huge", "OR 101", {"OR": "101"}, "always"),
    _c("or-95l-negative", "OR_95L -1", {"OR_95L": "-1"}, "always"),
    _c("or-95u-missing", "OR_95U empty", {"OR_95U": ""}, "always"),
    _c("n-negative", "N -1", {"N": "-1"}, "always"),
    _c("n-missing", "N empty", {"N": ""}, "always"),
    _c("n-huge", "N 1.23457E+16", {"N": "1.23457E+16"}, "always"),
    _c("n-integral-float", "N 1000.0", {"N": "1000.0"}, basis="proposed", N=1000),
    _c("n-case-negative", "N_CASE -1", {"N_CASE": "-1"}, "always"),
    _c("n-control-negative", "N_CONTROL -1", {"N_CONTROL": "-1"}, "always"),
    _c("info-above-2", "INFO 2.5", {"INFO": "2.5"}, "always"),
    _c("info-above-1", "INFO 1.01 (inside [0, 2])", {"INFO": "1.01"}, INFO=1.01),
    _c("f-negative", "F -1", {"F": "-1"}, "always"),
    _c("hr-huge", "HR 101", {"HR": "101"}, "always"),
    _c("hr-negative", "HR -0.5", {"HR": "-0.5"}, "always"),
    # columns check_sanity does not check by default (cols= lists them). HWE_P is not loaded by
    # fmt='gwaslab' without other=[...]; its check_sanity behaviour is in test_sanity_hwe_p.
    _c("t-huge", "T 1e6 (T is not checked by default)", {"T": "1000000"}, T=1e6),
    _c("maf-above-half", "MAF 0.7 (MAF is not checked by default)", {"MAF": "0.7"}, MAF=0.7),
    _c("dof-two", "DOF 2", {"DOF": "2"}, DOF=2),
]


@dataclass(frozen=True)
class DedupGroup:
    """Rows that run together through ``basic_check(remove_dup=True)``."""

    id: str
    note: str
    rows: list[dict[str, str]]  # each row names its CASE label
    survivors: dict[str, str]   # CASE label -> expected status.dup value
    basis: str = "doc"


DEDUP_GROUPS: list[DedupGroup] = [
    DedupGroup("dup-snpid", "Same SNPID twice, the smaller P is kept",
               [{"CASE": "a", "SNPID": "v1", "P": "0.01"}, {"CASE": "b", "SNPID": "v1", "P": "0.001"}],
               {"b": "duplicate_kept"}),
    DedupGroup("dup-chr-label", "Same variant with CHR '1' and 'chr1' and different SNPIDs",
               [{"CASE": "a", "SNPID": "1:100:G:A", "CHR": "1", "P": "0.01"},
                {"CASE": "b", "SNPID": "chr1:100:G:A", "CHR": "chr1", "P": "0.001"}],
               {"b": "duplicate_kept"}),
    DedupGroup("dup-after-norm", "AT/GT normalizes onto an existing A/G row",
               [{"CASE": "a", "SNPID": "x", "EA": "A", "NEA": "G", "P": "0.001"},
                {"CASE": "b", "SNPID": "y", "EA": "AT", "NEA": "GT", "P": "0.01"}],
               {"a": "duplicate_kept"}),
    DedupGroup("dup-multiallelic", "Two different ALT alleles at one site",
               [{"CASE": "a", "SNPID": "x", "EA": "A", "NEA": "G", "P": "0.01"},
                {"CASE": "b", "SNPID": "y", "EA": "C", "NEA": "G", "P": "0.001"}],
               {"b": "multiallelic"}),
    DedupGroup("dup-p-zero", "Same SNPID twice with P 0: the larger MLOG10P is kept, MLOG10P unchanged",
               [{"CASE": "a", "SNPID": "v1", "P": "0", "MLOG10P": "400"},
                {"CASE": "b", "SNPID": "v1", "P": "0", "MLOG10P": "900"}],
               {"b": "duplicate_kept"}),
    DedupGroup("dup-unique", "Two sites, nothing shared",
               [{"CASE": "a", "SNPID": "x", "P": "0.01"}, {"CASE": "b", "SNPID": "y", "POS": "200", "P": "0.01"}],
               {"a": "unique", "b": "unique"}),
]


def table_rows(cases: list[Case]) -> list[dict[str, str]]:
    """The file rows of ``cases``: each case on its own position unless it sets POS."""
    rows = []
    for i, case in enumerate(cases):
        row = dict(BASE)
        row.update({"CASE": case.id, "SNPID": f"case_{case.id}", "rsID": f"rs{9_000_000 + i}",
                    "POS": str(1_000_000 + 1_000 * i)})
        row.update(case.row)
        rows.append({c: row.get(c, "") for c in COLUMNS})
    return rows


def dedup_rows(group: DedupGroup) -> list[dict[str, str]]:
    rows = []
    for override in group.rows:
        row = dict(BASE)
        row.update({"rsID": "", "POS": "100"})
        row.update(override)
        rows.append({c: row.get(c, "") for c in COLUMNS})
    return rows


def case_by_id(case_id: str) -> Case | None:
    return next((c for c in CASES if c.id == case_id), None)
