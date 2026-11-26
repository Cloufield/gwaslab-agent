---
title: Basic check
summary: Standardize IDs, CHR, POS and alleles, check statistics, and optionally drop bad and duplicated variants.
ops:
  - qc.basic_check
stage: qc
skill: true
---

# Basic check

Runs the standard QC in one call: fixes the notation of IDs, chromosomes, positions and
alleles, removes out-of-range statistics, normalizes indels and sorts the table. Every
variant gets a [STATUS code](../../StatusCode.md) that records what was found.

[Open the QC decision tree](../../QCDecisionTree.md){ .md-button }

<!-- gl:summary -->
<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab-agent qc check</code><code>ss.qc()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--in">in · sumstats</span><span class="gl-pill gl-pill--out">out · sumstats</span></div>

[All parameters →](../../reference/qc.md#qcbasic_check){ .gl-opcard__link }
</div>
<!-- /gl -->

## When to use

- When a loaded study needs standardized coordinates, alleles or statistics checks.
- Before [harmonization](../../Harmonization.md), [lead variants](../loci/lead-variants.md)
  and plots.
- For other settings of a single step, run the single ops instead
  ([recipe](#run-the-steps-yourself)).

## Quick start

=== "CLI"

    ```bash
    gwaslab-agent io load --path raw.tsv.gz --fmt auto \
      --build 19 --out s.gsf
    gwaslab-agent qc basic-check --in s.gsf --remove \
      --remove-dup --out s.gsf
    ```

=== "Python"

    ```python
    --8<-- "examples/guides/basic_check.py:quick"
    ```

The last log line counts the rows before and after:

```text
Finished qc.basic_check in 5.191s: 63 → 19 rows, 18 → 18 columns
```

## Before you start

<!-- gl:requirements qc.basic_check -->
- Sumstats loaded (`gl.load(...)`; CLI `gwaslab-agent io load ... --out s.gsf`).
<!-- /gl -->
- `CHR`, `POS`, `EA`, `NEA` or an ID from which they can be read (`CHR:POS:NEA:EA`);
  statistics columns are checked when present.
- The genome build, if you know it: pass `build=` when loading. Otherwise basic check
  tries to infer it from HapMap3 variants at the end.
- Keep the input and write QC results to a separate path. Even with `remove=False`,
  the sanity check can remove rows with out-of-range statistics. Check the row counts
  and log after running. For inspection without changes, examine the input directly.

## Recipes

### What the steps do

| Step | Op | Fixes | Removes with `remove=True` |
|---|---|---|---|
| 1 | `qc.fix_id` | Classifies the current `SNPID` and `rsID` | — |
| 2 | `qc.fix_chr` | `chr1` → `1`, `X` → `23` | unknown or invalid CHR |
| 3 | `qc.fix_pos` | `1,234` → `1234`, to integer | missing or unparseable POS; out-of-bounds POS is filtered under either setting |
| 4 | `qc.fix_allele` | upper case | missing or non-ACGT alleles |
| 5 | `qc.check_sanity` | — | out-of-range P, BETA, SE, EAF, N… (always) |
| 6 | `qc.check_data_consistency` | reports BETA/SE vs P mismatches | — |
| 7 | `qc.normalize_allele` | left-aligns and trims indels (`normalize=True`) | — |
| 8 | `qc.remove_dup` | — | duplicated and multi-allelic variants (`remove_dup=True`) |
| 9 | `qc.sort_coordinate`, `qc.sort_column` | sorts rows and columns | — |

### Fix and flag, keep questionable variants

```python
--8<-- "examples/guides/basic_check.py:flag_only"
```

With `remove=False`, some questionable rows stay in the table with a STATUS
code (36 of 63 rows here). See the [QC decision tree](../../QCDecisionTree.md#basic-qc)
for the filters that still remove rows.

### Run the steps yourself

```python
--8<-- "examples/guides/basic_check.py:custom"
```

Use this to change a single step, such as the POS upper limit or a P range.

### As a pipeline

```bash
gwaslab-agent run qc-standard --in raw.tsv.gz --out-dir qc/
```

## Key options

<!-- gl:options qc.basic_check remove remove_dup normalize threads -->
| Python | CLI | Default | Meaning |
|---|---|---|---|
| `remove` | `--remove` | `false` | Remove variants with bad CHR, POS or alleles. |
| `remove_dup` | `--remove-dup` | `false` | Remove duplicated and multiallelic variants. |
| `normalize` | `--normalize` | `true` | Normalize indels. |
| `threads` | `--threads` | `1` | Number of processes for indel normalization. |
<!-- /gl -->

## Troubleshooting

| Symptom | Cause | Fix |
|---|---|---|
| Rows dropped although `remove=False` | `check_sanity` always removes out-of-range statistics | Expected; run the steps yourself with wider `ranges` |
| `P` equals zero for strong associations | Very small P values can underflow | Preserve the source `MLOG10P` when available and check which significance column the downstream op uses |
| `Bounded MLOG10P values detected` warning | The source capped very small P values | Check the source; recompute from BETA/SE with `qc.fill_data` |
| `unable to infer genome build (tie)` | Too few HapMap3 variants, build not given | Load with `build="19"` or `"38"` |
| Many variants with bad alleles | Alleles in another column, or `<CN0>`-style symbolic alleles | Check `--fmt`; symbolic alleles cannot be harmonized |
| Slow on indel-rich data | Indel normalization is single-process | `threads=4` |

## See also

- [Hardy–Weinberg equilibrium](../../calculations/hardy-weinberg.md) explains how to use an upstream HWE P value.
- [Standardization](../../Standardization.md): each fix op in detail.
- [QC and filtering](../../QC&Filtering.md): sanity ranges and filters.
- [Status codes](../../StatusCode.md): how to read STATUS.
- [Harmonization](../../Harmonization.md): the next step.

??? note "Changes from v4"
    The `*_kwargs` parameters (`fix_chr_kwargs`, `sanity_check_stats_kwargs`, …) were
    dropped; run the single ops for other settings. `threads` only affects indel
    normalization.
