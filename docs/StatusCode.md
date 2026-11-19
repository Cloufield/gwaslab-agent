# Status Code

Every variant carries a **STATUS** code: one integer that records what GWASLab has checked
about the variant and what it changed. It answers questions such as "is this variant's
NEA the reference allele?", "was this SNP's strand inferred or assumed?" and "did GWASLab
swap EA and NEA?" without rerunning anything.

!!! warning "Migration in progress"
    GWASLab v5 replaces the 7-digit code of v4 with the **field code** described on this page.

    | Part | State |
    |---|---|
    | Layout, named API, presets, v4 and GWAS Catalog conversion (`gwaslab.schema.status`) | done |
    | QC and harmonisation ops writing the field code | written next to the [7-digit code](#the-7-digit-code-v4) and checked against it in tests; `STATUS` still holds the 7-digit code |
    | `summary`, `lookup_status`, `filter_status` and other readers using the field code | done |
    | Loading, saving and exporting with conversion | done |

    Until the switch-over, the `STATUS` column of a `Sumstats` object holds 7-digit codes.
    Convert them with `status.from_legacy` (below) to use the field code. Files are written
    with field codes (`save`, `to_format`, GSF); `save(..., legacy_status=True)` (CLI
    `--legacy-status`) writes 7-digit codes. Files, GSF and pickles holding either form load,
    and the codes are converted to the in-memory form with a log line.

## The field code

STATUS is one 64-bit integer (`Int64`) written as **16 hexadecimal digits**. Each field
takes one hex digit (`fixed` takes two), so each fact sits in its own place:

<!-- status:layout -->
```
15       14   13     12     11      10     9      8     7    6    5       4      3       2       1–0
version  dup  stats  panel  filled  build  snpid  rsid  chr  pos  allele  align  source  strand  fixed
```
<!-- /status:layout -->

Two kinds of field:

- **state** fields hold one value; `0` means **unchecked** (the op that owns the field has
  not run on this variant).
- **bits** fields (`stats`, `filled`, `fixed`) hold a set of flags; `0` means **nothing
  flagged**.

A fresh code is `0x1000000000000000`: layout version 1, everything unchecked. A SNP with
valid coordinates whose NEA matched the reference FASTA reads like this, digit by digit:

```
hex digit   15  14 13 12 11 10  9  8   7  6  5  4  3  2  1–0
code     0x  1   0  0  0  0  0  0  0   1  1  1  1  1  1  00
```

version 1; `dup`, `stats`, `panel`, `filled`, `build`, `snpid`, `rsid` unchecked or
nothing flagged; `chr` valid, `pos` valid, `allele` snp, `align` match, `source` fasta,
`strand` not applicable; `fixed` nothing changed.

You never need to read digits yourself: the functions below take field and value names.

### Fields and values

The tables in this section are generated from the registry `gwaslab.schema.status.FIELDS`
and checked against it by the test suite.

<!-- status:fields -->
| Hex digit | Field | Kind | Values | Meaning | Written by |
|---|---|---|---|---|---|
| 15 | `version` | state | `1` `v1` | Layout version. | `schema/status` |
| 14 | `dup` | state | `1` `unique`<br>`2` `duplicate_kept`<br>`3` `duplicate_removed`<br>`4` `multiallelic` | Duplicate and multiallelic check. | `remove_dup` |
| 13 | `stats` | bits | `0x1` `p_range`<br>`0x2` `effect_range`<br>`0x4` `eaf_range`<br>`0x8` `n_range` | Statistics out of range (P/MLOG10P, BETA/SE/Z/OR/HR, EAF/MAF, N/INFO); set by check_sanity(remove=False), which keeps the rows. | `check_sanity` |
| 12 | `panel` | state | `1` `concordant`<br>`2` `discordant`<br>`3` `found`<br>`4` `not_found`<br>`5` `multiple`<br>`6` `af_missing` | Match in the reference panel and its allele frequency (check_af: concordant when |DAF| <= daf_tolerance). | `check_af`, `infer_strand` |
| 11 | `filled` | bits | `0x1` `eaf`<br>`0x2` `beta_se`<br>`0x4` `p`<br>`0x8` `n` | Values filled for some rows (whole-column conversions are step records). | `fill_data` |
| 10 | `build` | state | `1` `hg19`<br>`2` `hg38`<br>`3` `chm13`<br>`4` `unknown`<br>`5` `unmapped` | Genome build of CHR:POS. Loading takes meta genome_build from the rows when they name one build. | `set_build`, `infer_build`, `liftover`, `rsid_to_chrpos` |
| 9 | `snpid` | state | `1` `chrpos`<br>`2` `other`<br>`3` `built_full`<br>`4` `built_chrpos`<br>`5` `missing` | SNPID: original in CHR:POS[:NEA:EA] form, original in another form, built CHR:POS:NEA:EA, built CHR:POS, missing. | `fix_id` |
| 8 | `rsid` | state | `1` `original`<br>`2` `assigned`<br>`3` `missing`<br>`4` `invalid`<br>`5` `conflict` | rsID: original rs form, assigned from a reference, missing, not rs form, conflicts with the reference. | `fix_id`, `assign_rsid` |
| 7 | `chr` | state | `1` `valid`<br>`2` `invalid`<br>`3` `missing` | CHR. | `fix_chr`, `liftover`, `rsid_to_chrpos` |
| 6 | `pos` | state | `1` `valid`<br>`2` `invalid`<br>`3` `missing` | POS. | `fix_pos`, `liftover`, `rsid_to_chrpos` |
| 5 | `allele` | state | `1` `snp`<br>`2` `insertion`<br>`3` `deletion`<br>`4` `mnp`<br>`5` `long_indel`<br>`6` `same`<br>`7` `non_acgt`<br>`8` `missing`<br>`9` `indel` | Allele type; `indel` is an indel whose type was not recorded (converted v4 code). | `fix_allele`, `normalize_allele` |
| 4 | `align` | state | `1` `match`<br>`2` `flip`<br>`3` `rc`<br>`4` `rc_flip`<br>`5` `ambiguous`<br>`6` `rc_ambiguous`<br>`7` `not_on_ref`<br>`8` `no_ref` | NEA against REF now; `flip_allele_stats` sets it to match and records the change in `fixed`. | `check_ref`, `infer_strand`, `casting`, `flip_allele_stats` |
| 3 | `source` | state | `1` `fasta`<br>`2` `panel_af`<br>`3` `ref_sumstats`<br>`4` `panel_alleles` | What settled `align`. | `check_ref`, `infer_strand`, `casting` |
| 2 | `strand` | state | `1` `not_applicable`<br>`2` `forward`<br>`3` `reverse`<br>`4` `maf_too_high`<br>`5` `not_in_panel`<br>`6` `blocked`<br>`7` `af_missing`<br>`8` `assumed_forward`<br>`9` `assumed_reverse`<br>`A` `skipped` | Strand of palindromic SNPs; `not_applicable` for other variants once inferred. | `infer_strand`, `flip_allele_stats` |
| 1–0 | `fixed` | bits | `0x01` `swapped`<br>`0x02` `rc`<br>`0x04` `strand_flipped`<br>`0x08` `normalized`<br>`0x10` `lifted`<br>`0x20` `from_rsid` | Changes gwaslab made to the variant. | `flip_allele_stats`, `normalize_allele`, `liftover`, `rsid_to_chrpos` |
<!-- /status:fields -->

Values that need a word more:

| Field = value | Meaning |
|---|---|
| `align` = `ambiguous` | an indel whose two alleles both match the reference, so the FASTA cannot tell which is REF |
| `align` = `rc_ambiguous` | as `ambiguous`, after reverse-complementing |
| `align` = `no_ref` | CHR or POS is not in the reference FASTA, so nothing was compared |
| `source` | what settled `align`: the FASTA, panel allele frequencies (indels), reference sumstats, or panel REF/ALT |
| `strand` = `blocked` | a palindromic SNP whose `align` was not settled, so its strand could not be inferred |
| `strand` = `assumed_forward` / `assumed_reverse` | strand taken from a rule, not inferred from data (GWAS Catalog codes 5–8) |
| `strand` = `skipped` | dropped by the inference mode (GWAS Catalog code 9) |
| `panel` = `found` | found in the panel, allele frequency not compared |
| `allele` = `indel` | an indel whose type was not recorded (a converted v4 code without alleles) |
| `snpid` = `chrpos` / `other` | the input SNPID was in `CHR:POS[:NEA:EA]` form / in another form |
| `fixed` = `normalized` | `normalize_allele` trimmed or left-aligned the alleles |

### What resets what

Fields depend on each other: an alignment is only meaningful for the coordinates and
alleles it was checked with. Writing an upstream field therefore resets its downstream
fields to unchecked, on the rows where a checked value actually changes (a first check,
from `unchecked`, only records what is known and resets nothing). This is done by
`status.set`, never by the op itself. An op that changes the coordinates or alleles
themselves (liftover, normalisation) writes with `data_changed=True`, which resets on every
written row; an op that records a fix keeping the downstream fields valid
(`flip_allele_stats`: `align` `rc` becomes `match` with `fixed` `rc`) writes with
`resets=False`. Naming the build (`build`) resets nothing.

<!-- status:resets -->
| Writing | Resets to `0` (on the rows where a checked value changes; every written row with `data_changed=True`) |
|---|---|
| `chr` | `align`, `source`, `strand`, `panel`, `dup`, `snpid` (built values only) |
| `pos` | `align`, `source`, `strand`, `panel`, `dup`, `snpid` (built values only) |
| `allele` | `align`, `source`, `strand`, `panel`, `dup`, `snpid` (built values only) |
| `align` | `strand` |
<!-- /status:resets -->

### Presets

Conditions used by several ops are named once:

<!-- status:presets -->
| Preset | True when (alternatives are OR, conditions within one are AND) |
|---|---|
| `coords_ok` | `chr` = `valid` and `pos` = `valid` |
| `alleles_ok` | `allele` in `snp`, `insertion`, `deletion`, `indel` |
| `harmonised` | preset `coords_ok` and preset `alleles_ok` and `align` = `match` and `strand` in `not_applicable`, `forward`, `assumed_forward`<br>**or** preset `coords_ok` and `allele` = `snp` and `align` = `match` and `strand` in `reverse`, `assumed_reverse` and `fixed` = `strand_flipped` |
| `switched` | preset `harmonised` and `fixed` in `swapped`, `rc`, `strand_flipped` |
<!-- /status:presets -->

`harmonised` also counts indels oriented by panel allele frequencies (`source` =
`panel_af`), which the v4 export count left out.

## Using the field code

```python
import pandas as pd
from gwaslab.schema import status

s = status.new(3)                                        # three fresh codes
s = status.set(s, chr="valid", pos="valid", allele="snp")
s = status.set(s, [True, True, False], align="match", source="fasta", strand="not_applicable")
s = status.set(s, [False, True, False], fixed="swapped")  # bits are added to those already set

status.decode(s, ["align", "strand", "fixed"])
#        align          strand    fixed
# 0      match  not_applicable     none
# 1      match  not_applicable  swapped
# 2  unchecked       unchecked     none

status.is_(s, preset="harmonised").tolist()     # [True, True, False]
status.is_(s, preset="switched").tolist()       # [False, True, False]
status.is_(s, align=["match", "flip"]).tolist() # a list means any of these values
status.get(s, "fixed")                          # one field as a categorical

s2 = status.set(s, [True, False, False], pos="invalid")
status.get(s2, "align").tolist()                # ['unchecked', 'match', 'unchecked']
```

| Function | Alias | Does |
|---|---|---|
| `new_status(n)` | `status.new` | fresh codes, everything unchecked |
| `set_status(s, mask=None, **fields)` | `status.set` | write fields on the rows of `mask`; `replace_bits=True` replaces bit fields instead of adding |
| `is_status(s, preset=None, **fields)` | `status.is_` | boolean mask; for a bit field a name (or list) is true when any of those bits is set, `"none"` when none is |
| `get_field(s, name)` | `status.get` | one field as a categorical of value names (bits joined by `\|`) |
| `decode_status(s, fields=None)` | `status.decode` | one categorical column per field |

Rows with a missing code (`<NA>`, for example `STATUS_2` of a merged study that lacks the
variant) are never written and never match. `preset` may also be a list of presets that
must all hold (`preset=["coords_ok", "alleles_ok"]`).

### Reading the STATUS of a Sumstats

The `STATUS` column holds field codes: pass it to `status.is_`, `get` and `decode`.
`lookup_status`, `summary` and `filter_status` read it.

```python
mysumstats.lookup_status()   # one row per code: the fields set on any row, Count, Percentage(%)
#                    build      snpid    chr  ...    fixed  Count  Percentage(%)
# STATUS
# 0x1000010000000000  hg19  unchecked  unchecked  ...   none      1           25.0
# 0x1000011011111101  hg19     chrpos      valid  ...  swapped    2           50.0

mysumstats.filter_status(preset="harmonised")                     # keep harmonised variants
mysumstats.filter_status(fields={"align": "flip|rc_flip"}, keep=False)
status.is_(mysumstats.data["STATUS"], preset="coords_ok")         # a mask, no filtering
```

```bash
gwaslab ops filter-status --in s.gsf --preset coords_ok,alleles_ok --out s.gsf
```

`summary()` lists the same codes under `variant_status` with the fields that are set.

In `filter_value` SQL, each field is a text column named `status_<field>` that holds the
value name (bit fields join their names with `|`):

```python
mysumstats.filter_value(expr="status_dup = 'unique' AND status_align IN ('match', 'flip')")
mysumstats.filter_value(expr="status_stats = 'none'")  # no statistic flagged by check_sanity(remove=False)
```

Loading compares the `build` field with `meta["gwaslab"]["genome_build"]`. When the rows name
one build that differs from the meta, GWASLab warns and takes the rows' build. When rows name
more than one build, it warns and leaves the meta.

## GWAS Catalog harmonisation codes

`status.to_hm_code(s)` gives the GWAS Catalog
[harmonisation code](https://www.ebi.ac.uk/gwas/docs/methods/summary-statistics)
(`hm_code` 1–18) of each variant, `<NA>` where none applies yet;
`status.to_hm_coordinate_conversion(s)` gives `rs` / `lo`. `status.from_hm_code` converts
back.

| hm_code | STATUS |
|---|---|
| 1 / 2 | `strand` = `forward`; without / with `fixed` `swapped` |
| 3 / 4 | `strand` = `reverse`, `fixed` `strand_flipped`; without / with `swapped` |
| 5–8 | as 1–4 with `strand` = `assumed_forward` / `assumed_reverse` |
| 9 | `strand` = `skipped` |
| 10–13 | `strand` = `not_applicable`; `fixed` `swapped` and `rc` give the four combinations |
| 14 | `chr` or `pos` invalid or missing, or `allele` = `same`, `non_acgt` or `missing` |
| 15 / 16 | `panel` = `not_found` / `multiple` |
| 17 | `strand` = `af_missing` |
| 18 | `strand` = `maf_too_high` |
| `hm_coordinate_conversion` `rs` / `lo` | `fixed` `from_rsid` / `lifted` |

## Converting 7-digit codes

```python
old = pd.Series([1960010, 9960099], dtype="Int64")
new = status.from_legacy(old)          # field codes; field codes and <NA> pass through
status.to_legacy(new).tolist()         # [1960010, 9960099]
status.to_hm_code(new).tolist()        # [11, <NA>]
```

`from_legacy(s, ea=..., nea=...)` also reads the allele type (insertion, deletion, SNP)
from the alleles, which the 7-digit code does not record. `to_legacy(from_legacy(c)) == c`
for every code v4 writes. A few 7-digit values that v4 never writes, or combinations it
cannot produce, convert back to another value:

<!-- status:merges -->
| v4 digit | Value | Only when | Why |
|---|---|---|---|
| 1–2 | other |  | build digits other than 13, 19, 38, 97, 98, 99 become 99 |
| 3 | `4` |  | rsID and SNPID valid, same as 0 |
| 4 | `1` |  | never written |
| 5 | `1` |  | never written; insertion becomes 3 |
| 5 | `2` |  | never written; deletion becomes 3 |
| 5 | `4` |  | transient: fix_allele turns it into 3 |
| 5 | `7` |  | never written; becomes 6 |
| 5 | `8` |  | never written |
| 6 | `7` |  | never written; rc ambiguous becomes 8 |
| 7 | `3` | digit 6 ≠ 6 | indel orientation from AF needs digit 6 = 6 |
| 7 | `4` | digit 6 ≠ 6 | indel orientation from AF needs digit 6 = 6 |
| 7 | `6` | digit 6 ≠ 6 | indel orientation from AF needs digit 6 = 6 |
| 7 | `0` | digit 6 in 6 | SNP strand values need digit 6 != 6 |
| 7 | `1` | digit 6 in 6 | SNP strand values need digit 6 != 6 |
| 7 | `2` | digit 6 in 6 | SNP strand values need digit 6 != 6 |
| 7 | `5` | digit 6 in 6 | SNP strand values need digit 6 != 6 |
| 7 | `0` | digit 5 in 1, 2, 4, 5 | not palindromic needs single-character alleles |
<!-- /status:merges -->

## The 7-digit code (v4)

The code that gwaslab v4 wrote, and `legacy_status=True` writes. Each code is a 7-digit
integer:

| Digit | Meaning | Values |
|---|---|---|
| **1–2** | Genome build | 13, 19, 38, 97, 98, 99 |
| **3** | rsID and SNPID | 0–9 |
| **4** | CHR and POS | 0, 2–9 |
| **5** | EA and NEA standardisation | 0–9 |
| **6** | NEA against REF | 0–9 |
| **7** | Palindromic SNPs and indels | 0–9 |

??? note "Errors fixed in the 7-digit writers (2026-11-18)"
    - `set_build("19")` wrote build `97` (unmapped) and `set_build("38")` wrote `94`.
    - Digit 4 was `2` (CHR and POS invalid) where CHR was valid and only POS was invalid;
      it should be `4`.
    - With `fix_chr(remove=False)`, unrecognised chromosome labels were marked valid in
      digit 4.
    - With both SNPID and rsID, `fix_id` wrote wrong digit-3 values (for example `2`
      instead of `1` for a valid rsID and a non-`CHR:POS:NEA:EA` SNPID); a missing rsID was
      marked invalid instead of unknown; an rsID in `CHR:POS:NEA:EA` form replaced the whole
      SNPID column.

### Digits 1–2: genome build

| Code | Build |
|------|-------|
| `13` | CHM13/T2T |
| `19` | GRCh37/hg19 |
| `38` | GRCh38/hg38 |
| `97` | Unmapped by liftover |
| `98` | Unknown (checked) |
| `99` | Unchecked |

### Digit 3: rsID and SNPID

A SNPID is valid when it is in `CHR:POS:NEA:EA` form; an rsID when it is in `rs123` form.

| Code | rsID | SNPID |
|------|------|-------|
| `0` | valid | valid |
| `1` | valid | invalid |
| `2` | invalid | valid |
| `3` | invalid | invalid |
| `4` | valid | valid (same as `0`) |
| `5` | valid | unknown |
| `6` | unknown | valid |
| `7` | invalid | unknown |
| `8` | unknown | invalid |
| `9` | unchecked | unchecked |

### Digit 4: CHR and POS

| Code | CHR | POS |
|------|-----|-----|
| `0` | valid | valid |
| `2` | invalid | invalid |
| `3` | invalid | valid |
| `4` | valid | invalid |
| `5` | valid | unknown |
| `6` | unknown | valid |
| `7` | invalid | unknown |
| `8` | unknown | invalid |
| `9` | unchecked | unchecked |

Code `1` is not used.

### Digit 5: EA and NEA standardisation

| Code | Meaning |
|------|---------|
| `0` | standardised SNP |
| `3` | standardised and normalised indel, or a SNP trimmed by `normalize_allele` |
| `4` | standardised indel (before normalisation) |
| `5` | both alleles longer than one base, not normalised |
| `6` | invalid allele notation |
| `9` | unchecked |

The v4 docs also listed `1` (insertion), `2` (deletion) and `7` (unknown); no op writes them.

### Digit 6: NEA against REF

| Code | Meaning |
|------|---------|
| `0` | match: NEA = REF |
| `1` | flipped, then fixed |
| `2` | reverse complement, then fixed |
| `3` | flipped (EA = REF) |
| `4` | reverse complement |
| `5` | reverse complement and flipped |
| `6` | indel with both alleles on REF (ambiguous) |
| `8` | not on the reference genome |
| `9` | unchecked |

Code `7` is not used.

### Digit 7: palindromic SNPs and indels

| Code | Meaning |
|------|---------|
| `0` | not a palindromic SNP |
| `1` | palindromic, forward strand |
| `2` | palindromic, reverse strand, fixed |
| `3` | indel, orientation matched by allele frequency |
| `4` | indel, flipped by allele frequency, fixed |
| `5` | palindromic, reverse strand |
| `6` | indel, flipped by allele frequency |
| `7` | cannot tell: MAF too high, or indel allele frequencies ambiguous |
| `8` | not in the panel, or no information |
| `9` | unchecked |

### Reading the 7-digit code

`lookup_status()` and `summary()` show field codes. To see the 7-digit code of each
variant, convert: `status.to_legacy(mysumstats.data["STATUS"])`.
