# QC and Filtering

GWASLab checks the statistics of a study, removes duplicated variants and filters variants by
value, region, kind or STATUS. Every op below changes `ss` in place and returns it, so calls can
be chained. The ops record a step; the log shows what each one removed.

| Op | Main options | What it does |
|---|---|---|
| `basic_check()` | `remove=False`, `remove_dup=False`, `normalize=True`, `threads=1` | Runs the standard QC steps in order ([table below](#all-in-one-qc-basic_check)). |
| `check_sanity()` | `cols`, `ranges`, `float_tolerance=1e-7`, `remove=True` | Removes (or flags) variants whose statistics are out of range. |
| `check_data_consistency()` | `rtol=1e-3`, `atol=1e-3`, `equal_nan=True` | Logs disagreements between related statistics; the table is not changed. |
| `remove_dup()` | `mode="dm"`, `keep="first"`, `keep_col="P"`, `remove_na=False`, `keep_ascend=True` | Removes duplicated and multiallelic variants. |
| `fill_data()` | `cols`, `overwrite=False`, `only_sig=False`, `sig_level=5e-8`, `ref_path` | Derives missing statistics ([Z, P and χ²](calculations/z-p-chi-square.md)). |
| `filter_value()` | `expr` | Keeps rows where a SQL expression is true. |
| `filter_flanking()` | `variant_ids`, `window_kb=500` | Keeps variants near the given variants. |
| `filter_region()` | `region` or `bed`, `keep=True` | Keeps (or drops) variants in a region or BED intervals. |
| `filter_variants()` | `kind`, `keep=True`, `build` | Keeps (or drops) SNPs, indels, palindromic SNPs, the HLA region or HapMap3 variants. |
| `filter_status()` | `preset`, `fields`, `keep=True` | Keeps (or drops) variants by their [STATUS](StatusCode.md). |

## Statistics sanity check: `check_sanity()`

```python
ss.check_sanity()                                        # default columns and ranges
ss.check_sanity(ranges={"P": [1e-300, 1], "INFO": [0.8, 2]})
ss.check_sanity(cols=["P", "MAF", "T"], remove=False)    # flag instead of removing
```

Each checked column is converted to its canonical type and every variant outside the range is
**removed**. With `remove=False` the variants are kept and the STATUS `stats` field gets the
bit of the column (`p_range`, `effect_range`, `eaf_range`, `n_range`). A missing or
unparseable value is out of range. A checked column whose values are all missing or all out
of range is dropped instead. Columns that are not in the table are skipped.

- `cols` lists the columns to check. By default: P, MLOG10P, INFO, Z, BETA, SE, EAF, CHISQ,
  F, N, N_CASE, N_CONTROL, OR, OR_95L, OR_95U, HR, HR_95L, HR_95U. MAF and T have ranges but
  are checked only when listed. A listed column without a range check, such as HWE_P, is
  named in the log and left unchecked.
- `ranges` replaces the default range of a column as `[low, high]`. A range that is not two
  numbers raises `UsageError`.
- Float columns use open bounds widened by `float_tolerance` on both sides, so EAF uses
  −1e-7 < EAF < 1 + 1e-7. N, N_CASE, N_CONTROL and T use closed bounds without tolerance;
  N values are rounded down to integers first (N = 1000.7 becomes 1000).

Default ranges, from the [reserved columns](reference/columns.md):

| Column | Type | Range |
|---|---|---|
| N, N_CASE, N_CONTROL | Int64 | 0 ≤ value ≤ 2³¹−1 |
| EAF | float64 | 0 < EAF < 1 (with tolerance, so 0 and 1 pass) |
| MAF (only when listed) | float64 | 0 < MAF < 0.5 |
| INFO | float64 | 0 < INFO < 2; INFO > 1 also gives a warning |
| P | float64 | 0 < P < 1 (with tolerance, so 0 and 1 pass); P = 0 gives a warning |
| MLOG10P | float64 | 0 < MLOG10P < 99999 |
| BETA | float64 | −100 < BETA < 100 |
| SE | float64 | 0 < SE < ∞ (with tolerance, so SE = 0 passes) |
| Z | float64 | −9999 < Z < 9999 |
| T (only when listed) | float64 | −99999 ≤ T ≤ 99999 |
| CHISQ, F | float64 | 0 < value < ∞ |
| OR, HR | float64 | 0 < value < 100 |
| OR_95L, OR_95U, HR_95L, HR_95U | float64 | 0 < value < ∞ |

When more than 1% of the variants, and at least 10, share the smallest P (or the largest
MLOG10P), a warning says the values may be capped by the source.

`check_sanity` does not check the DIRECTION column.

## Consistency of related statistics: `check_data_consistency()`

```python
ss.check_data_consistency()
```

Compares, where the columns exist: MLOG10P with −log10 P from BETA/SE, P with P from BETA/SE,
P with 10^−MLOG10P, and N with N_CASE + N_CONTROL. P pairs are compared on the −log10 scale:
a pair passes when the fold change is at most 1 + `rtol` or the two −log10 P values differ by
at most `rtol` of the larger one, so significant variants are checked as closely as others and
P below the float64 range (P = 0) is compared through BETA/SE. MLOG10P pairs use `rtol`/`atol`.
A pair with one missing value is not counted. The log gives the number of inconsistent
variants and the one with the largest difference, named by SNPID, else rsID, else CHR:POS
(by row label when none exists). For P it also splits the count into differences within 5 %
on the −log10 scale (likely rounding of BETA/SE) and larger ones. Nothing is removed.

## Remove duplicated or multiallelic variants: `remove_dup()`

```python
ss.remove_dup()                                  # mode="dm", keep the smallest P
ss.remove_dup(mode="c", keep="last")
ss.remove_dup(keep_col="INFO", keep_ascend=False)
```

The table is first sorted by `keep_col` (stable sort, missing values last) so that the record
to keep comes first; `keep_col=None` keeps the current order. With `keep_col="P"` and two or
more rows with P = 0, rows are ordered by −log10(P) descending instead: MLOG10P when present,
otherwise a temporary value from Z, BETA/SE or P. No column is added or changed.

`mode` combines these letters; the rules run in this order:

| Letter | Rule |
|---|---|
| `d` | all duplicate rules: `s`, `r` and `c` |
| `s` | same SNPID |
| `r` | same rsID |
| `c` | same CHR, POS, EA and NEA |
| `m` | multiallelic: same CHR and POS |
| `n` | afterwards, also remove rows with a missing value in the key columns (as `remove_na=True`) |

Rows with a missing key value are never grouped by that rule. With a TRAIT column (QTL
tables) the groups are formed within each trait. `keep` chooses `"first"`, `"last"` or
`"none"` (remove the whole group). Kept rows get the STATUS `dup` field: `unique`,
`duplicate_kept` or `multiallelic`. When `keep_col` is set, the table is sorted by CHR and
POS afterwards.

## Filter by expression: `filter_value()`

```python
ss.filter_value(expr="P < 5e-8 AND BETA > 0")
ss.filter_value(expr="INFO > 0.8 AND EAF BETWEEN 0.01 AND 0.99")
ss.filter_value(expr="NOT (CHR = 6 AND POS BETWEEN 25000000 AND 34000000)")
ss.filter_value(expr="status_align = 'match'")
```

`expr` is a SQL `WHERE` expression over column names. Rows where it is NULL are dropped.
`status_<field>` reads a STATUS field by its value names.

## Filter by position: `filter_flanking()` and `filter_region()`

```python
ss.filter_flanking(variant_ids=["rs123456", "1:12345:A:G"], window_kb=500)
ss.filter_region(region="7:126253550-128253550")     # 1-based, inclusive
ss.filter_region(bed="exclude.bed", keep=False)      # BED: 0-based, half-open
```

`filter_flanking` keeps variants within `window_kb` of each listed variant (SNPID or rsID); an
id that is not in the table is an error. `filter_region` takes exactly one of `region` and
`bed`.

## Filter by variant kind or STATUS: `filter_variants()` and `filter_status()`

```python
ss.filter_variants(kind="palindromic", keep=False)  # drop A/T and C/G SNPs
ss.filter_variants(kind="indel", keep=False)
ss.filter_variants(kind="hla", keep=False)          # chr6:25,000,000-34,000,000
ss.filter_variants(kind="hapmap3")                  # by rsID (CHR:POS when missing) and alleles
ss.filter_status(preset="harmonised")
ss.filter_status(fields={"align": "match|flip"})
```

## All-in-one QC: `basic_check()`

```python
ss.basic_check(remove=False, remove_dup=False, normalize=True, threads=1)
```

`basic_check` runs these ops with their defaults. For other settings, run the single ops
([recipe](guides/qc/basic-check.md#run-the-steps-yourself)); there are no `*_kwargs`
parameters.

| Step | Op | What it does |
|---|---|---|
| 1 | `fix_id` | Classifies SNPID and rsID in STATUS (`snpid`, `rsid`). With its defaults nothing is extracted or rebuilt; `fix_id(fixchrpos=True, fixeanea=True, fixid=True, ...)` does that. |
| 2 | `fix_chr` | Converts CHR labels (`chr1`, `01`, `1.0`, `X`, `MT`/`M`) to integers (X 23, Y 24, MT 25 for human). CHR below the species minimum (0) is always removed. With `remove=True` every label that is not a chromosome of the species is removed, numeric ones such as 26 included. |
| 3 | `fix_pos` | Removes `,` and `_` separators and converts POS to Int64. A fractional (13.5), infinite or too-large (1e20) POS becomes missing (STATUS `pos` invalid). POS ≤ 0 or ≥ 250,000,000 is always removed; with `remove=True` missing POS is removed too. |
| 4 | `fix_allele` | Upper-cases EA and NEA and classifies the variant in STATUS `allele`. With `remove=True` missing, non-ACGT or equal alleles are removed. |
| 5 | `check_sanity` | Default columns and ranges (above). Out-of-range rows are removed even with `remove=False`. |
| 6 | `check_data_consistency` | Logs disagreements; nothing is removed. |
| 7 | `normalize_allele` | With `normalize=True`, trims and left-aligns MNPs and long indels. |
| 8 | `remove_dup` | With `remove_dup=True`, default `mode="dm"`, keeping the smallest P. |
| 9 | `sort_coordinate`, `sort_column` | Sorts rows by CHR and POS and columns into the standard order. |

`remove` applies only to the CHR, POS and allele checks. See the
[QC decision tree](QCDecisionTree.md) for every branch and the STATUS it writes, and
[Basic check](guides/qc/basic-check.md) for a worked example.

## Typical workflows

```python
import gwaslab_agent as gl

ss = gl.Sumstats("sumstats.txt.gz", fmt="plink2")
ss.basic_check(remove=True, remove_dup=True)
ss.filter_variants(kind="palindromic", keep=False)
ss.filter_variants(kind="hla", keep=False)
ss.filter_value(expr="INFO > 0.8 AND EAF > 0.01 AND EAF < 0.99")
```

Before LDSC:

```python
ss.filter_variants(kind="hapmap3")
ss.filter_variants(kind="hla", keep=False)
ss.filter_value(expr="INFO > 0.9 AND MAF > 0.01")
```

??? note "Changes from v4"
    `check_sanity(n=..., p=..., beta=...)` became `check_sanity(cols=..., ranges=...)`, and
    out-of-range variants are removed unless `remove=False`. `remove_dup(remove=True)` became
    `remove_na=True`. `filter_value` uses SQL instead of pandas query syntax. The filters
    `filter_flanking_by_id`, `filter_flanking_by_chrpos`, `filter_region_in`/`_out`,
    `filter_palindromic`, `filter_snp`, `filter_indel`, `filter_hapmap3`, `exclude_hla`,
    `filter_in` and `filter_out` became `filter_flanking`, `filter_region`,
    `filter_variants` and `filter_value`, all in place without `inplace`. The `mac` range and
    the DIRECTION check are gone.
