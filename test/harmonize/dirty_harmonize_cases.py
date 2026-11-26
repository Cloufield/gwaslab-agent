"""Harmonization catalog: one sumstats row per case, its reference context, and the expected outcome.

Each case places its own bases in a synthetic FASTA (``ref`` at ``POS``) and its own records in a
synthetic VCF (``panel``: REF, ALT, AF, ID). The sumstats row is the clean base row of the QC
catalog with the case's alleles and EAF. Expected outcomes follow docs/HarmonizationDecisionTree.md
(``basis="doc"``) or, where no rule covers the input, what a careful analyst would expect
(``basis="proposed"``). They are written by hand, not copied from gwaslab_agent output.

``flipped=True`` means the effect statistics are expected in the other allele orientation:
BETA and Z negated, OR inverted, the OR confidence interval inverted and its bounds exchanged,
DIRECTION signs exchanged. EAF is listed explicitly in ``expect``.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any

BETA, SE, Z, P = 0.1, 0.02, 5.0, 5.733031e-07
OR, OR_95L, OR_95U = 1.105171, 1.062580, 1.149470
DIRECTION = "+-?+"
STATS = {"BETA": BETA, "SE": SE, "Z": Z, "P": P, "OR": OR, "OR_95L": OR_95L, "OR_95U": OR_95U,
         "N": 1000, "DIRECTION": DIRECTION}
FLIPPED = {"BETA": -BETA, "Z": -Z, "OR": 1 / OR, "OR_95L": 1 / OR_95U, "OR_95U": 1 / OR_95L,
           "DIRECTION": "-+?-", "SE": SE, "P": P}
UNFLIPPED = {k: STATS[k] for k in FLIPPED}
COLUMNS = ("CASE", "rsID", "CHR", "POS", "EA", "NEA", "EAF", *STATS)

#: Contig lengths of the synthetic FASTA; the background base is C.
CONTIGS = {"1": 200_000, "X": 20_000}


@dataclass(frozen=True)
class Case:
    id: str
    note: str
    ea: str
    nea: str
    eaf: float | None
    ref: str = ""                              # FASTA bases starting at POS ("" leaves background C)
    panel: tuple = ()                          # (REF, ALT, AF, ID) VCF records at POS
    chrom: str = "1"
    rsid: str = ""
    flipped: bool = False
    expect: dict[str, Any] = field(default_factory=dict)
    basis: str = "doc"
    issue: str = ""                            # known discrepancy: strict xfail


def _c(id, note, ea, nea, eaf, *, ref="", panel=(), chrom="1", rsid="", flipped=False, basis="doc", issue="",
       **expect):
    expect = {k.replace("status_", "status."): v for k, v in expect.items()}
    return Case(id, note, ea, nea, eaf, ref, tuple(panel), chrom, rsid, flipped, expect, basis, issue)


CASES: list[Case] = [
    # ------------------------------------------------------------ FASTA alignment, non-palindromic SNPs
    _c("snp-match", "NEA is the reference base", "G", "A", 0.3, ref="A", panel=[("A", "G", 0.3, "rs101")],
       EA="G", NEA="A", EAF=0.3, rsID="rs101", status_align="match", status_source="fasta",
       status_strand="not_applicable", status_fixed="none", status_rsid="assigned", status_snpid="built_full"),
    _c("snp-swap", "EA is the reference base: swap and flip", "A", "G", 0.7, ref="A",
       panel=[("A", "G", 0.3, "rs102")], flipped=True,
       EA="G", NEA="A", EAF=0.3, rsID="rs102", status_align="match", status_fixed="swapped",
       status_strand="not_applicable", status_rsid="assigned"),
    _c("snp-rc", "Alleles on the reverse strand", "C", "T", 0.3, ref="A", panel=[("A", "G", 0.3, "rs103")],
       EA="G", NEA="A", EAF=0.3, rsID="rs103", status_align="match", status_fixed="rc"),
    _c("snp-rc-flip", "Reverse strand and swapped", "T", "C", 0.7, ref="A", panel=[("A", "G", 0.3, "rs104")],
       flipped=True, EA="G", NEA="A", EAF=0.3, rsID="rs104", status_align="match", status_fixed="swapped|rc"),
    _c("snp-not-on-ref", "Neither allele nor its complement is the reference (C/G at an A site)", "C", "G", 0.2,
       ref="A", EA="C", NEA="G", EAF=0.2, status_align="not_on_ref", status_strand="blocked",
       status_fixed="none", status_snpid="built_chrpos"),
    _c("snp-no-panel", "FASTA match, no panel record, no rsID", "G", "A", 0.3, ref="A",
       EA="G", NEA="A", EAF=0.3, rsID=None, status_align="match", status_strand="not_applicable",
       status_panel="unchecked", status_rsid="missing"),
    _c("snp-chrx", "chrX variant against contig X (#212)", "G", "A", 0.3, chrom="X", ref="A",
       panel=[("A", "G", 0.3, "rs105")], CHR=23, EA="G", NEA="A", rsID="rs105", status_align="match",
       status_rsid="assigned"),

    # ------------------------------------------------------------ palindromic SNPs (FASTA: NEA = A)
    _c("pal-forward", "A/T, EAF agrees with RAF", "T", "A", 0.2, ref="A", panel=[("A", "T", 0.2, "rs201")],
       EA="T", NEA="A", EAF=0.2, status_align="match", status_strand="forward", status_fixed="none"),
    _c("pal-reverse", "A/T, EAF agrees with 1-RAF: flip stats, keep labels", "T", "A", 0.8, ref="A",
       panel=[("A", "T", 0.2, "rs202")], flipped=True,
       EA="T", NEA="A", EAF=0.2, status_align="match", status_strand="reverse", status_fixed="strand_flipped"),
    _c("pal-cg-reverse", "C/G reverse", "G", "C", 0.85, ref="C", panel=[("C", "G", 0.15, "rs203")],
       flipped=True, EA="G", NEA="C", EAF=0.15, status_strand="reverse", status_fixed="strand_flipped"),
    _c("pal-study-maf", "Study MAF 0.45 > 0.40", "T", "A", 0.45, ref="A", panel=[("A", "T", 0.2, "rs204")],
       EA="T", NEA="A", EAF=0.45, status_strand="maf_too_high", status_fixed="none"),
    _c("pal-ref-maf", "Reference MAF 0.45 > 0.40", "T", "A", 0.2, ref="A", panel=[("A", "T", 0.45, "rs205")],
       EAF=0.2, status_strand="maf_too_high", status_fixed="none"),
    _c("pal-maf-boundary", "Study and panel MAF exactly 0.40 pass (cutoff + 1e-6)", "T", "A", 0.4, ref="A",
       panel=[("A", "T", 0.4, "rs206")], EAF=0.4, status_strand="forward"),
    _c("pal-not-in-panel", "No panel record", "T", "A", 0.2, ref="A",
       EAF=0.2, status_strand="not_in_panel", status_panel="not_found", status_fixed="none"),
    _c("pal-af-zero", "Panel AF 0 is a usable value", "T", "A", 0.01, ref="A", panel=[("A", "T", 0.0, "rs207")],
       EAF=0.01, status_strand="forward"),
    _c("pal-af-dot", "Panel AF '.' is a missing frequency", "T", "A", 0.2, ref="A", panel=[("A", "T", ".", "rs209")],
       EAF=0.2, status_strand="not_in_panel", status_panel="not_found", status_fixed="none"),
    _c("pal-fasta-swap-then-forward", "A/T with EA on the reference: FASTA swap, then panel agrees", "A", "T", 0.2,
       ref="A", panel=[("A", "T", 0.8, "rs208")], flipped=True,
       EA="T", NEA="A", EAF=0.8, status_align="match", status_fixed="swapped", status_strand="forward"),
    _c("pal-swapped-only-forward", "A/T, only a swapped-order record (REF=EA): its AF is the NEA frequency, "
       "1-AF agrees with EAF", "T", "A", 0.8, ref="A", panel=[("T", "A", 0.2, "rs210")],
       EA="T", NEA="A", EAF=0.8, status_align="match", status_strand="forward", status_fixed="none"),
    _c("pal-swapped-only-reverse", "A/T, only a swapped-order record: EAF agrees with the NEA frequency",
       "T", "A", 0.2, ref="A", panel=[("T", "A", 0.2, "rs211")], flipped=True,
       EA="T", NEA="A", EAF=0.8, status_align="match", status_strand="reverse", status_fixed="strand_flipped"),

    # ------------------------------------------------------------ indels
    _c("indel-fasta-match", "Insertion; only NEA matches the FASTA", "AT", "A", 0.3, ref="AG",
       panel=[("A", "AT", 0.3, "rs301")], EA="AT", NEA="A", rsID="rs301", status_align="match",
       status_source="fasta", status_fixed="none"),
    _c("indel-panel-keep", "Ambiguous in FASTA, direct panel record agrees", "AT", "A", 0.3, ref="AT",
       panel=[("A", "AT", 0.3, "rs302")], EA="AT", NEA="A", EAF=0.3, status_align="match",
       status_source="panel_af", status_panel="concordant", status_strand="not_applicable", status_fixed="none"),
    _c("indel-panel-swap", "Ambiguous in FASTA, swapped-only record agrees after a swap", "A", "AT", 0.7,
       ref="AT", panel=[("A", "AT", 0.3, "rs303")], flipped=True,
       EA="AT", NEA="A", EAF=0.3, status_align="match", status_source="panel_af", status_panel="concordant",
       status_fixed="swapped"),
    _c("indel-unresolved", "Ambiguous, both DAFs >= 0.2", "AT", "A", 0.3, ref="AT",
       panel=[("A", "AT", 0.05, "rs304")], EA="AT", NEA="A", EAF=0.3, status_align="ambiguous",
       status_panel="found", status_strand="not_applicable", status_fixed="none"),
    _c("indel-ref-maf", "Ambiguous, panel MAF 0.45 > 0.40", "AT", "A", 0.3, ref="AT",
       panel=[("A", "AT", 0.45, "rs305")], status_align="ambiguous", status_strand="maf_too_high"),
    _c("indel-not-in-panel", "Ambiguous, no panel record", "AT", "A", 0.3, ref="AT",
       status_align="ambiguous", status_strand="not_in_panel", status_panel="not_found"),

    # ------------------------------------------------------------ rsID handling (overwrite="empty")
    _c("rsid-kept", "Existing rsID is kept", "G", "A", 0.3, ref="A", rsid="rs999", panel=[("A", "G", 0.3, "rs106")],
       rsID="rs999", status_rsid="original"),
    _c("rsid-dot", "rsID '.' is missing and gets assigned", "G", "A", 0.3, ref="A", rsid=".",
       panel=[("A", "G", 0.3, "rs107")], rsID="rs107", status_rsid="assigned"),
    _c("rsid-invalid-kept", "Non-rs text is not overwritten by default", "G", "A", 0.3, ref="A", rsid="abc",
       panel=[("A", "G", 0.3, "rs108")], rsID="abc", status_rsid="invalid"),
    _c("rsid-other-alleles", "Panel record at the site has other alleles", "G", "A", 0.3, ref="A",
       panel=[("A", "C", 0.3, "rs109")], rsID=None, status_rsid="missing"),
]


def flipped_stats(case: Case) -> dict[str, Any]:
    return FLIPPED if case.flipped else UNFLIPPED


def position(i: int) -> int:
    return 1_000 * (i + 1)


def sumstats_rows(cases: list[Case]) -> list[dict[str, str]]:
    rows = []
    for i, case in enumerate(cases):
        row = {"CASE": case.id, "rsID": case.rsid, "CHR": case.chrom, "POS": str(position(i)),
               "EA": case.ea, "NEA": case.nea, "EAF": "" if case.eaf is None else repr(case.eaf)}
        row.update({k: str(v) for k, v in STATS.items()})
        rows.append(row)
    return rows


def fasta_text(cases: list[Case]) -> str:
    seqs = {name: bytearray(b"C" * length) for name, length in CONTIGS.items()}
    for i, case in enumerate(cases):
        if case.ref:
            start = position(i) - 1
            seqs[case.chrom][start:start + len(case.ref)] = case.ref.encode()
    out = []
    for name, seq in seqs.items():
        out.append(f">{name}")
        out.extend(seq[j:j + 60].decode() for j in range(0, len(seq), 60))
    return "\n".join(out) + "\n"


def vcf_text(cases: list[Case]) -> str:
    lines = ["##fileformat=VCFv4.2",
             *[f"##contig=<ID={name},length={length}>" for name, length in CONTIGS.items()],
             '##INFO=<ID=AF,Number=A,Type=Float,Description="ALT allele frequency">',
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
    records = []
    for i, case in enumerate(cases):
        for ref, alt, af, rsid in case.panel:
            records.append((list(CONTIGS).index(case.chrom), position(i), case.chrom, rsid, ref, alt, af))
    for _, pos, chrom, rsid, ref, alt, af in sorted(records):
        lines.append(f"{chrom}\t{pos}\t{rsid}\t{ref}\t{alt}\t.\tPASS\tAF={af}")
    return "\n".join(lines) + "\n"


def close(a, b) -> bool:
    return math.isclose(float(a), float(b), rel_tol=1e-6, abs_tol=1e-12)
