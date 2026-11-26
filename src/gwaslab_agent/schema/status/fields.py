"""L0 schema: the STATUS field registry, the only definition of the v5 STATUS layout.

STATUS is one ``Int64`` per variant, 16 hex digits, one field per digit (``fixed`` takes two).
State fields use ``0`` for unchecked; bit fields use ``0`` for nothing flagged. Positions,
value names, owners, the downstream resets and the presets are all defined here; the code,
legacy and hm_code modules read them, nothing else hard-codes a digit (ARCHITECTURE §3
``schema/status``).
"""
from __future__ import annotations

import numbers
from dataclasses import dataclass
from typing import Dict, Tuple

#: Layout version written into hex digit 15. Only 1-7, so codes stay positive in int64.
VERSION = 1
VERSIONS = range(1, 8)
LEGACY_MAX = 10 ** 7  # v4 7-digit codes are below this; a v5 code is at least 1 << 60


@dataclass(frozen=True)
class Field:
    """One STATUS field: hex digit ``digit`` (lowest digit for two-digit fields)."""

    name: str
    digit: int
    kind: str  # "state" (one value) or "bits" (a set of flags)
    values: Dict[str, int]
    owners: Tuple[str, ...]
    doc: str
    width: int = 1  # hex digits

    @property
    def shift(self) -> int:
        return 4 * self.digit

    @property
    def mask(self) -> int:
        return (1 << (4 * self.width)) - 1

    @property
    def names(self) -> Dict[int, str]:
        return {v: k for k, v in self.values.items()}


def _state(name, digit, values, owners, doc):
    return Field(name, digit, "state", {"unchecked": 0, **values}, tuple(owners), doc)


def _bits(name, digit, values, owners, doc, width=1):
    return Field(name, digit, "bits", dict(values), tuple(owners), doc, width)


FIELDS: Dict[str, Field] = {f.name: f for f in [
    _state("version", 15, {"v1": 1}, ["schema/status"], "Layout version."),
    _state("dup", 14, {"unique": 1, "duplicate_kept": 2, "duplicate_removed": 3, "multiallelic": 4},
           ["remove_dup"], "Duplicate and multiallelic check."),
    _bits("stats", 13, {"p_range": 0x1, "effect_range": 0x2, "eaf_range": 0x4, "n_range": 0x8},
          ["check_sanity"], "Statistics out of range (P/MLOG10P, BETA/SE/Z/OR/HR, EAF/MAF, N/INFO); "
          "set by check_sanity(remove=False), which keeps the rows."),
    _state("panel", 12, {"concordant": 1, "discordant": 2, "found": 3, "not_found": 4, "multiple": 5,
                         "af_missing": 6},
           ["check_af", "infer_strand"],
           "Match in the reference panel and its allele frequency "
           "(check_af: concordant when |DAF| <= daf_tolerance)."),
    _bits("filled", 11, {"eaf": 0x1, "beta_se": 0x2, "p": 0x4, "n": 0x8},
          ["fill_data"], "Values filled for some rows: eaf (EAF from a reference panel) and p "
                         "(fill_data(only_sig=True)); beta_se and n are reserved and not written yet. "
                         "Whole-column conversions are step records."),
    _state("build", 10, {"hg19": 1, "hg38": 2, "chm13": 3, "unknown": 4, "unmapped": 5},
           ["set_build", "infer_build", "liftover", "rsid_to_chrpos"],
           "Genome build of CHR:POS. Loading takes meta genome_build from the rows when they name one build."),
    _state("snpid", 9, {"chrpos": 1, "other": 2, "built_full": 3, "built_chrpos": 4, "missing": 5},
           ["fix_id"], "SNPID: original in CHR:POS[:NEA:EA] form, original in another form, "
                       "built CHR:POS:NEA:EA, built CHR:POS, missing."),
    _state("rsid", 8, {"original": 1, "assigned": 2, "missing": 3, "invalid": 4, "conflict": 5},
           ["fix_id", "assign_rsid"], "rsID: original rs form, assigned from a reference, missing, "
                                      "not rs form, conflicts with the reference."),
    _state("chr", 7, {"valid": 1, "invalid": 2, "missing": 3},
           ["fix_chr", "liftover", "rsid_to_chrpos"], "CHR."),
    _state("pos", 6, {"valid": 1, "invalid": 2, "missing": 3},
           ["fix_pos", "liftover", "rsid_to_chrpos"], "POS."),
    _state("allele", 5, {"snp": 1, "insertion": 2, "deletion": 3, "mnp": 4, "long_indel": 5, "same": 6,
                         "non_acgt": 7, "missing": 8, "indel": 9},
           ["fix_allele", "normalize_allele"], "Allele type; `indel` is an indel whose type was not "
                                               "recorded (converted v4 code)."),
    _state("align", 4, {"match": 1, "flip": 2, "rc": 3, "rc_flip": 4, "ambiguous": 5, "rc_ambiguous": 6,
                        "not_on_ref": 7, "no_ref": 8},
           ["check_ref", "infer_strand", "align_to_template", "merge_studies", "flip_allele_stats"],
           "NEA against REF now; `flip_allele_stats` sets it to match and records the change in `fixed`."),
    _state("source", 3, {"fasta": 1, "panel_af": 2, "ref_sumstats": 3, "panel_alleles": 4},
           ["check_ref", "infer_strand", "align_to_template", "merge_studies"], "What settled `align`."),
    _state("strand", 2, {"not_applicable": 1, "forward": 2, "reverse": 3, "maf_too_high": 4,
                         "not_in_panel": 5, "blocked": 6, "af_missing": 7, "assumed_forward": 8,
                         "assumed_reverse": 9, "skipped": 10},
           ["infer_strand", "flip_allele_stats"], "Strand of palindromic SNPs; `not_applicable` for "
                                                   "other variants once inferred."),
    _bits("fixed", 0, {"swapped": 0x01, "rc": 0x02, "strand_flipped": 0x04, "normalized": 0x08,
                       "lifted": 0x10, "from_rsid": 0x20},
          ["flip_allele_stats", "normalize_allele", "liftover", "rsid_to_chrpos"],
          "Changes gwaslab made to the variant (liftover through a reverse-strand chain block sets "
          "lifted and rc for SNPs; indels there are left unmapped).", width=2),
]}

#: Writing one of these fields resets the listed fields to 0 on the rows where its checked
#: value changes (not on a first check from unchecked), or on every written row with ``set_status(..., data_changed=True)`` (the op changed
#: the CHR, POS or alleles themselves: liftover, normalisation). ``snpid`` only loses the values
#: gwaslab built from the old coordinates or alleles. ``build`` resets nothing: naming the build
#: does not move a variant, and liftover writes ``pos`` with ``data_changed``.
RESETS: Dict[str, Tuple[str, ...]] = {
    "chr": ("align", "source", "strand", "panel", "dup", "snpid:built"),
    "pos": ("align", "source", "strand", "panel", "dup", "snpid:built"),
    "allele": ("align", "source", "strand", "panel", "dup", "snpid:built"),
    "align": ("strand",),
}
BUILT_SNPID = ("built_full", "built_chrpos")

#: Named conditions shared by several ops; each value is a list of alternatives (OR), each a
#: dict of field conditions (AND). ``preset`` entries refer to other presets.
PRESETS: Dict[str, list] = {
    "coords_ok": [{"chr": "valid", "pos": "valid"}],
    "alleles_ok": [{"allele": ["snp", "insertion", "deletion", "indel"]}],
    "harmonised": [
        {"preset": ["coords_ok", "alleles_ok"], "align": "match",
         "strand": ["not_applicable", "forward", "assumed_forward"]},
        {"preset": "coords_ok", "allele": "snp", "align": "match",
         "strand": ["reverse", "assumed_reverse"], "fixed": "strand_flipped"},
    ],
    "switched": [{"preset": "harmonised", "fixed": ["swapped", "rc", "strand_flipped"]}],
}

#: The build digits of the v4 code for each ``build`` value.
LEGACY_BUILD = {0: 99, 1: 19, 2: 38, 3: 13, 4: 98, 5: 97}


def field_of(name: str) -> Field:
    try:
        return FIELDS[name]
    except KeyError:
        raise ValueError(f"unknown STATUS field {name!r}; fields: {', '.join(FIELDS)}") from None


def value_of(f: Field, value) -> int:
    """The integer of one value name (or an int already).

    An int must be a defined state of a state field, or a combination of defined bits of a bit
    field (``0``: no bit); anything else (reserved bits, values that would spill into the next
    field) raises ``ValueError``.
    """
    if isinstance(value, numbers.Integral) and not isinstance(value, bool):
        value = int(value)
        if f.kind == "state":
            ok = value in f.names
        else:
            ok = value >= 0 and value & ~sum(f.values.values()) == 0
        if not ok:
            raise ValueError(f"STATUS field {f.name!r} has no value {value:#x}" if f.kind == "bits"
                             else f"STATUS field {f.name!r} has no value {value}")
        return value
    try:
        return f.values[value]
    except KeyError:
        raise ValueError(f"STATUS field {f.name!r} has no value {value!r}; values: "
                         f"{', '.join(f.values)}") from None
