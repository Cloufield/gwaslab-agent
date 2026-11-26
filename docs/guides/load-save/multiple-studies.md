---
title: Multiple studies
summary: Merge two or more studies into one table with aligned alleles, for comparison, meta-analysis, colocalization and MR.
ops:
  - io.load_multi
  - multi.merge
  - multi.to_long
stage: load-save
skill: true
---

# Multiple studies

Joins several studies by position and alleles into one wide table: one row per variant,
one set of columns per study (`BETA_1`, `BETA_2`, …). Effect alleles are aligned, so the
studies' effects can be compared directly.

<!-- gl:summary -->
<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab-agent io load-multi</code><code>gl.load_multi()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--out">out · multi</span></div>

[All parameters →](../../reference/io.md#ioload_multi){ .gl-opcard__link }
</div>

<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab-agent io merge</code><code>ms.merge()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--in">in · multi</span><span class="gl-pill gl-pill--out">out · multi</span></div>

[All parameters →](../../reference/multi.md#multimerge){ .gl-opcard__link }
</div>

<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab-agent io to-long</code><code>ms.to_long()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--in">in · multi</span><span class="gl-pill gl-pill--out">out · table</span></div>

[All parameters →](../../reference/multi.md#multito_long){ .gl-opcard__link }
</div>
<!-- /gl -->

## When to use

- Every op that works on more than one study takes this merged object: Miami and stacked
  plots, effect comparison, meta-analysis, colocalization, Mendelian randomization,
  joint lead variants (`get_lead_multi`).
- Compare one variant across studies: [long table](#one-row-per-study).
- Run [two-sample MR and plot sensitivity results](../../tutorial/09-several-studies.md#two-sample-mendelian-randomization).
- One study against a reference panel or template is not this: see
  [harmonization](../../Harmonization.md).

## Quick start

=== "CLI"

    ```bash
    gwaslab-agent io load-multi \
      --paths bbj_bmi.txt.gz bbj_height.txt.gz \
      --fmt ssf --names BMI HEIGHT --build 19 --out bmi_height.gsf
    ```

=== "Python"

    ```python
    --8<-- "examples/guides/multiple_studies.py:quick"
    ```

The log reports how many variants each study has, how many are shared, and how many had
their alleles swapped to match:

```text
-Study 1 (BMI): 13,479,178 variants
-Study 2 (HEIGHT): 13,479,295 variants
-Variants in the merged table: 13,479,295 (in all studies: 13,479,178)
-Aligning study 1: 13,479,178 variants matched, 0 with swapped alleles
-Aligning study 2: 13,479,295 variants matched, 0 with swapped alleles
```

The merged table:

```text
CHR  POS     EA  NEA  STATUS_1             EAF_1     BETA_1     SE_1      P_1   STATUS_2             EAF_2     BETA_2     SE_2      P_2
1    751343  A   T    1152922604118474752  0.148008  -0.000594  0.004687  0.90  1152922604118474752  0.147979  -0.002072  0.002948  0.48
```

`SNPID` and `rsID` come first when the studies have them (these SSF files have neither).

## Before you start

<!-- gl:requirements multi.merge -->
- Two or more studies: `gwaslab-agent io merge` (Python `gl.SumstatsMulti`).
<!-- /gl -->
- All studies on the same genome build and of the same species: studies with different
  known builds or species raise an `InputError` ([liftover](../../LiftOver.md) first);
  an unknown build (`99`) is ignored.
- Each study checked with [basic check](../qc/basic-check.md), so chromosomes,
  positions and alleles are written the same way. `load_multi` loads the files as they are.
- Memory for all studies at once: two 13.5 M-variant studies need about 8 GB.

## Recipes

### Check each study, then merge

```python
--8<-- "examples/guides/multiple_studies.py:checked"
```

`gl.SumstatsMulti` takes loaded `Sumstats` and leaves them unchanged. Without `names`, a
study is named by its trait when all traits are known and distinct, else by its study name.
In the CLI, load and check each study into its own GSF, then merge:

```bash
gwaslab-agent io load --path bbj_bmi.txt.gz --fmt ssf --build 19 \
  --trait BMI --out bmi.gsf
gwaslab-agent qc basic-check --in bmi.gsf --out bmi.gsf
gwaslab-agent io load --path bbj_height.txt.gz --fmt ssf \
  --build 19 \
  --trait Height --out height.gsf
gwaslab-agent qc basic-check --in height.gsf --out height.gsf
gwaslab-agent multi merge --in bmi.gsf --in height.gsf \
  --out bmi_height.gsf
```

### Keep only shared variants

```python
--8<-- "examples/guides/multiple_studies.py:shared"
```

By default the table holds the union of variants, with the columns of a study empty
(`STATUS_i` is NA) where it lacks the variant. `keep_all_variants=False`
(CLI `--no-keep-all-variants`) keeps the variants present in every study.

### How alleles are aligned

Variants match on `CHR`, `POS` and the allele pair in either order. Each merged variant
uses the current `EA` and `NEA` of the first study that contains it. A study with the
alleles in reverse order has its allele-dependent statistics, including `BETA`, `EAF`,
`DAF` and `DIRECTION`, flipped to match. Its `STATUS` records the swap. The log line
`N with swapped alleles` counts these rows per study.

Run single-study harmonization before merging when you need FASTA alignment or strand
inference. To recover status flags lost in an earlier export, merge the original studies again.

### One row per study

```python
--8<-- "examples/guides/multiple_studies.py:long"
```

```text
STUDY   CHR  POS       EA  NEA  STATUS   EAF       BETA      SE        P
BMI     18   57851097  C   T    1990099  0.227613  0.043639  0.003791  1.1e-30
Height  18   57851097  C   T    1990099  0.227574  0.019943  0.002406  1.2e-16
```

Without `variant_ids` every variant is stacked. `out=` writes the table
(`.tsv`, `.tsv.gz`, `.parquet`).

```bash
gwaslab-agent multi to-long --in bmi_height.gsf \
  --variant-ids 18:57851097 --out mc4r.tsv
```

### Save and reopen

```python
--8<-- "examples/guides/multiple_studies.py:gsf"
```

A multi GSF holds the merged table and the full metadata of every study in one file.
Open it with `gl.load_multi`; `gl.load` raises an `InputError` for a multi GSF. After
reopening, the studies are rebuilt from the saved table, so `merge()` starts from the
table as saved (with any earlier filter).
Every CLI op on several studies takes it as `--in bmi_height.gsf`, or one `--in` per
single-study GSF.

## Key options

<!-- gl:options io.load_multi paths fmt names keep_all_variants build -->
| Python | CLI | Default | Meaning |
|---|---|---|---|
| `paths` | `--paths` | required | Input files, one per study (glob patterns are expanded in sorted order); GSF files (`.gsf`) are read as saved. A single multi GSF (written by `SumstatsMulti.to_gsf`) is read back as it was saved. |
| `fmt` | `--fmt` | `"auto"` | Formatbook format of the non-GSF inputs (`gwaslab-agent list formats`) or `auto`. |
| `names` | `--names` | `null` | Study names; the file names without extensions when omitted (or the names stored in a GSF). |
| `keep_all_variants` | `--keep-all-variants` | `true` | Keep the union of variants; with `--no-keep-all-variants` only the variants present in every study. |
| `build` | `--build` | `"99"` | Genome build of the non-GSF inputs (`19`, `38`, or `99` for unknown). |
<!-- /gl -->

## Troubleshooting

| Symptom | Cause | Fix |
|---|---|---|
| Few variants shared between studies | Different builds, or chromosome/allele notation differs | Same build for all; run basic check on each study before merging |
| `names has 2 entries for 4 files` | A glob in `paths` matched more files than expected | Quote and narrow the pattern, or list the files |
| `to_long(variant_ids=["rs…"])` returns nothing | The merged table has no `rsID` | Use `CHR:POS`, or [assign rsIDs](../../AssignrsID.md) before merging |
| Out of memory | Every study is in memory, plus the merged table | Filter each study first (e.g. HapMap3, a region), or merge fewer studies |
| A two-study op fails with a usage error | Pairwise ops (Miami plot, coloc, MR, effect comparison) take exactly two studies | Merge only the two studies |

## See also

- [Miami and stacked plots](../../MiamiPlot.md): plot the merged studies.
- [Meta-analysis](../../MetaAnalysis.md): combine effects across studies.
- [Load sumstats](load.md): load options for each study.

??? note "Changes from v4"
    `SumstatsPair` and `SumstatsSet` were removed. Two or more studies are one
    `SumstatsMulti`; `gl.SumstatsMulti([a, b])` replaces `gl.SumstatsPair(a, b)`, and the
    long table of `SumstatsSet` is `SumstatsMulti.to_long()`.
