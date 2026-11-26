# Status Code

`STATUS` records the QC checks, reference alignment and corrections for each variant.

<nav class="status-links" aria-label="Status code shortcuts" markdown="1">

- [Read STATUS](#reading-the-status-of-a-sumstats)
- [Field reference](#fields-and-values)
- [v4 reference](#the-7-digit-code-v4)

</nav>

<div class="status-migration" markdown="1">

**v5 migration.** `STATUS` holds v5 field codes in memory and in exports. 7-digit codes load and convert.

<details markdown="1">
<summary>Format compatibility</summary>

QC and harmonisation ops write field codes to `STATUS`. Use `status.from_legacy` to
convert a series of 7-digit codes and `status.to_legacy` for the 7-digit code of a field
code.

`save` exports field codes, including in GSF. Use
`save(..., legacy_status=True)` or `--legacy-status` to write 7-digit codes. Files,
including GSF and pickles, load with either format and log conversions to the in-memory format.

</details>
</div>

## The field code

The v5 field code is an `Int64` displayed as **16 hex digits**. Each field uses one
digit, with two for `fixed`.

This example shows a SNP with valid coordinates whose NEA matches the FASTA reference.
Select a field to see its values.

<!-- status:layout -->
<div class="status-layout">
<div class="status-layout__heading"><strong>Example field code</strong><code>0x1000000011111100</code></div>
<ol class="status-layout__digits" role="list">
<li><a href="#status-field-version"><span>Digit 15</span><code class="status-layout__set">1</code><code>version</code></a></li>
<li><a href="#status-field-dup"><span>Digit 14</span><code>0</code><code>dup</code></a></li>
<li><a href="#status-field-stats"><span>Digit 13</span><code>0</code><code>stats</code></a></li>
<li><a href="#status-field-panel"><span>Digit 12</span><code>0</code><code>panel</code></a></li>
<li><a href="#status-field-filled"><span>Digit 11</span><code>0</code><code>filled</code></a></li>
<li><a href="#status-field-build"><span>Digit 10</span><code>0</code><code>build</code></a></li>
<li><a href="#status-field-snpid"><span>Digit 9</span><code>0</code><code>snpid</code></a></li>
<li><a href="#status-field-rsid"><span>Digit 8</span><code>0</code><code>rsid</code></a></li>
<li><a href="#status-field-chr"><span>Digit 7</span><code class="status-layout__set">1</code><code>chr</code></a></li>
<li><a href="#status-field-pos"><span>Digit 6</span><code class="status-layout__set">1</code><code>pos</code></a></li>
<li><a href="#status-field-allele"><span>Digit 5</span><code class="status-layout__set">1</code><code>allele</code></a></li>
<li><a href="#status-field-align"><span>Digit 4</span><code class="status-layout__set">1</code><code>align</code></a></li>
<li><a href="#status-field-source"><span>Digit 3</span><code class="status-layout__set">1</code><code>source</code></a></li>
<li><a href="#status-field-strand"><span>Digit 2</span><code class="status-layout__set">1</code><code>strand</code></a></li>
<li><a href="#status-field-fixed"><span>Digit 1–0</span><code>00</code><code>fixed</code></a></li>
</ol>
</div>
<!-- /status:layout -->

A fresh code is `0x1000000000000000` (layout version 1). A `0` means **unchecked** for a
state field and **no flags set** for a bit field (`stats`, `filled`, `fixed`). The
[Python API](#using-the-field-code) reads and writes fields by name.

### Fields and values

<div class="status-fields" markdown="1">

<!-- status:fields -->
<details class="status-field" markdown="1">
<summary><code>version</code><span>State · 15</span></summary>
<div id="status-field-version" class="status-field__body" markdown="1">

Layout version.

<ul class="status-field__values">
<li><code>0</code> <code>unchecked</code></li>
<li><code>1</code> <code>v1</code></li>
</ul>

**Written by** `schema/status`

</div>
</details>

<details class="status-field" markdown="1">
<summary><code>dup</code><span>State · 14</span></summary>
<div id="status-field-dup" class="status-field__body" markdown="1">

Duplicate and multiallelic check.

<ul class="status-field__values">
<li><code>0</code> <code>unchecked</code></li>
<li><code>1</code> <code>unique</code></li>
<li><code>2</code> <code>duplicate_kept</code></li>
<li><code>3</code> <code>duplicate_removed</code></li>
<li><code>4</code> <code>multiallelic</code></li>
</ul>

**Written by** `remove_dup`

</div>
</details>

<details class="status-field" markdown="1">
<summary><code>stats</code><span>Flags · 13</span></summary>
<div id="status-field-stats" class="status-field__body" markdown="1">

Statistics out of range (P/MLOG10P, BETA/SE/Z/OR/HR, EAF/MAF, N/INFO); set by check_sanity(remove=False), which keeps the rows.

<ul class="status-field__values">
<li><code>0x0</code> <code>none</code></li>
<li><code>0x1</code> <code>p_range</code></li>
<li><code>0x2</code> <code>effect_range</code></li>
<li><code>0x4</code> <code>eaf_range</code></li>
<li><code>0x8</code> <code>n_range</code></li>
</ul>

**Written by** `check_sanity`

</div>
</details>

<details class="status-field" markdown="1">
<summary><code>panel</code><span>State · 12</span></summary>
<div id="status-field-panel" class="status-field__body" markdown="1">

Match in the reference panel and its allele frequency (check_af: concordant when |DAF| <= daf_tolerance).

<ul class="status-field__values">
<li><code>0</code> <code>unchecked</code></li>
<li><code>1</code> <code>concordant</code></li>
<li><code>2</code> <code>discordant</code></li>
<li><code>3</code> <code>found</code></li>
<li><code>4</code> <code>not_found</code></li>
<li><code>5</code> <code>multiple</code></li>
<li><code>6</code> <code>af_missing</code></li>
</ul>

**Written by** `check_af`, `infer_strand`

</div>
</details>

<details class="status-field" markdown="1">
<summary><code>filled</code><span>Flags · 11</span></summary>
<div id="status-field-filled" class="status-field__body" markdown="1">

Values filled for some rows: eaf (EAF from a reference panel) and p (fill_data(only_sig=True)); beta_se and n are reserved and not written yet. Whole-column conversions are step records.

<ul class="status-field__values">
<li><code>0x0</code> <code>none</code></li>
<li><code>0x1</code> <code>eaf</code></li>
<li><code>0x2</code> <code>beta_se</code></li>
<li><code>0x4</code> <code>p</code></li>
<li><code>0x8</code> <code>n</code></li>
</ul>

**Written by** `fill_data`

</div>
</details>

<details class="status-field" markdown="1">
<summary><code>build</code><span>State · 10</span></summary>
<div id="status-field-build" class="status-field__body" markdown="1">

Genome build of CHR:POS. Loading takes meta genome_build from the rows when they name one build.

<ul class="status-field__values">
<li><code>0</code> <code>unchecked</code></li>
<li><code>1</code> <code>hg19</code></li>
<li><code>2</code> <code>hg38</code></li>
<li><code>3</code> <code>chm13</code></li>
<li><code>4</code> <code>unknown</code></li>
<li><code>5</code> <code>unmapped</code></li>
</ul>

**Written by** `set_build`, `infer_build`, `liftover`, `rsid_to_chrpos`

</div>
</details>

<details class="status-field" markdown="1">
<summary><code>snpid</code><span>State · 9</span></summary>
<div id="status-field-snpid" class="status-field__body" markdown="1">

SNPID: original in CHR:POS[:NEA:EA] form, original in another form, built CHR:POS:NEA:EA, built CHR:POS, missing.

<ul class="status-field__values">
<li><code>0</code> <code>unchecked</code></li>
<li><code>1</code> <code>chrpos</code></li>
<li><code>2</code> <code>other</code></li>
<li><code>3</code> <code>built_full</code></li>
<li><code>4</code> <code>built_chrpos</code></li>
<li><code>5</code> <code>missing</code></li>
</ul>

**Written by** `fix_id`

</div>
</details>

<details class="status-field" markdown="1">
<summary><code>rsid</code><span>State · 8</span></summary>
<div id="status-field-rsid" class="status-field__body" markdown="1">

rsID: original rs form, assigned from a reference, missing, not rs form, conflicts with the reference.

<ul class="status-field__values">
<li><code>0</code> <code>unchecked</code></li>
<li><code>1</code> <code>original</code></li>
<li><code>2</code> <code>assigned</code></li>
<li><code>3</code> <code>missing</code></li>
<li><code>4</code> <code>invalid</code></li>
<li><code>5</code> <code>conflict</code></li>
</ul>

**Written by** `fix_id`, `assign_rsid`

</div>
</details>

<details class="status-field" markdown="1">
<summary><code>chr</code><span>State · 7</span></summary>
<div id="status-field-chr" class="status-field__body" markdown="1">

CHR.

<ul class="status-field__values">
<li><code>0</code> <code>unchecked</code></li>
<li><code>1</code> <code>valid</code></li>
<li><code>2</code> <code>invalid</code></li>
<li><code>3</code> <code>missing</code></li>
</ul>

**Written by** `fix_chr`, `liftover`, `rsid_to_chrpos`

</div>
</details>

<details class="status-field" markdown="1">
<summary><code>pos</code><span>State · 6</span></summary>
<div id="status-field-pos" class="status-field__body" markdown="1">

POS.

<ul class="status-field__values">
<li><code>0</code> <code>unchecked</code></li>
<li><code>1</code> <code>valid</code></li>
<li><code>2</code> <code>invalid</code></li>
<li><code>3</code> <code>missing</code></li>
</ul>

**Written by** `fix_pos`, `liftover`, `rsid_to_chrpos`

</div>
</details>

<details class="status-field" markdown="1">
<summary><code>allele</code><span>State · 5</span></summary>
<div id="status-field-allele" class="status-field__body" markdown="1">

Allele type; `indel` is an indel whose type was not recorded (converted v4 code).

<ul class="status-field__values">
<li><code>0</code> <code>unchecked</code></li>
<li><code>1</code> <code>snp</code></li>
<li><code>2</code> <code>insertion</code></li>
<li><code>3</code> <code>deletion</code></li>
<li><code>4</code> <code>mnp</code></li>
<li><code>5</code> <code>long_indel</code></li>
<li><code>6</code> <code>same</code></li>
<li><code>7</code> <code>non_acgt</code></li>
<li><code>8</code> <code>missing</code></li>
<li><code>9</code> <code>indel</code></li>
</ul>

**Written by** `fix_allele`, `normalize_allele`

</div>
</details>

<details class="status-field" markdown="1">
<summary><code>align</code><span>State · 4</span></summary>
<div id="status-field-align" class="status-field__body" markdown="1">

NEA against REF now; `flip_allele_stats` sets it to match and records the change in `fixed`.

<ul class="status-field__values">
<li><code>0</code> <code>unchecked</code></li>
<li><code>1</code> <code>match</code></li>
<li><code>2</code> <code>flip</code></li>
<li><code>3</code> <code>rc</code></li>
<li><code>4</code> <code>rc_flip</code></li>
<li><code>5</code> <code>ambiguous</code></li>
<li><code>6</code> <code>rc_ambiguous</code></li>
<li><code>7</code> <code>not_on_ref</code></li>
<li><code>8</code> <code>no_ref</code></li>
</ul>

**Written by** `check_ref`, `infer_strand`, `align_to_template`, `merge_studies`, `flip_allele_stats`

</div>
</details>

<details class="status-field" markdown="1">
<summary><code>source</code><span>State · 3</span></summary>
<div id="status-field-source" class="status-field__body" markdown="1">

What settled `align`.

<ul class="status-field__values">
<li><code>0</code> <code>unchecked</code></li>
<li><code>1</code> <code>fasta</code></li>
<li><code>2</code> <code>panel_af</code></li>
<li><code>3</code> <code>ref_sumstats</code></li>
<li><code>4</code> <code>panel_alleles</code></li>
</ul>

**Written by** `check_ref`, `infer_strand`, `align_to_template`, `merge_studies`

</div>
</details>

<details class="status-field" markdown="1">
<summary><code>strand</code><span>State · 2</span></summary>
<div id="status-field-strand" class="status-field__body" markdown="1">

Strand of palindromic SNPs; `not_applicable` for other variants once inferred.

<ul class="status-field__values">
<li><code>0</code> <code>unchecked</code></li>
<li><code>1</code> <code>not_applicable</code></li>
<li><code>2</code> <code>forward</code></li>
<li><code>3</code> <code>reverse</code></li>
<li><code>4</code> <code>maf_too_high</code></li>
<li><code>5</code> <code>not_in_panel</code></li>
<li><code>6</code> <code>blocked</code></li>
<li><code>7</code> <code>af_missing</code></li>
<li><code>8</code> <code>assumed_forward</code></li>
<li><code>9</code> <code>assumed_reverse</code></li>
<li><code>A</code> <code>skipped</code></li>
</ul>

**Written by** `infer_strand`, `flip_allele_stats`

</div>
</details>

<details class="status-field" markdown="1">
<summary><code>fixed</code><span>Flags · 1–0</span></summary>
<div id="status-field-fixed" class="status-field__body" markdown="1">

Changes gwaslab made to the variant (liftover through a reverse-strand chain block sets lifted and rc for SNPs; indels there are left unmapped).

<ul class="status-field__values">
<li><code>0x00</code> <code>none</code></li>
<li><code>0x01</code> <code>swapped</code></li>
<li><code>0x02</code> <code>rc</code></li>
<li><code>0x04</code> <code>strand_flipped</code></li>
<li><code>0x08</code> <code>normalized</code></li>
<li><code>0x10</code> <code>lifted</code></li>
<li><code>0x20</code> <code>from_rsid</code></li>
</ul>

**Written by** `flip_allele_stats`, `normalize_allele`, `liftover`, `rsid_to_chrpos`

</div>
</details>
<!-- /status:fields -->

</div>

<details class="status-disclosure" markdown="1">
<summary>Notes on individual values</summary>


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

</details>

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
from gwaslab_agent.schema import status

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
from gwaslab_agent.schema import status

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
gwaslab-agent ops filter-status --in s.gsf --preset coords_ok,alleles_ok --out s.gsf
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
| 15 / 16 | `panel` = `not_found` or `strand` = `not_in_panel` / `panel` = `multiple` |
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
cannot produce, convert back to another value. `to_legacy` passes 7-digit codes and `<NA>`
through and raises `ValueError` for values that are neither 7-digit nor field codes.

The 7-digit code holds less than the field code, so `to_legacy` drops `dup`, `stats`,
`filled`, `panel` (except what the strand digit implies), `source` `ref_sumstats` /
`panel_alleles` and `fixed` `lifted` / `from_rsid`, and writes the nearest 7-digit value for
`align` `no_ref` (unchecked) and `rc_ambiguous` (not on reference), `allele` `insertion` /
`deletion` (indel), `mnp` (long indel), `same` / `missing` (non-ACGT), `rsid` `assigned` /
`conflict` (valid) and `missing` (unchecked), built SNPIDs (valid / invalid form), missing
SNPID (unchecked), missing CHR/POS (invalid), `strand` `blocked` / `skipped` (unchecked),
`af_missing` (not in panel) and `assumed_forward` / `assumed_reverse` (forward / reverse).

<details class="status-disclosure" markdown="1">
<summary>Round-trip exceptions</summary>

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

</details>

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
