---
title: Lead variants
summary: Return the most significant variant of each significant locus.
ops:
  - ops.get_lead
stage: loci
skill: true
---

# Lead variants

Groups significant variants into loci by distance and returns the most significant
variant of each locus, one row per locus.

<!-- gl:summary -->
<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab ops get-lead</code><code>Sumstats.get_lead()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--in">in · sumstats</span><span class="gl-pill gl-pill--out">out · table</span></div>

[All parameters →](../../reference/ops.md#opsget_lead){ .gl-opcard__link }
</div>
<!-- /gl -->

## When to use

- List the independent-by-distance loci of a GWAS for a results table.
- Pick regions for [regional plots](../plot/regional-plot.md) or fine-mapping.
- Need LD-based independence instead of distance? Use [clumping](../../Clumping.md)
  (`analysis.clump`, needs PLINK and a reference panel).
- Need to know which loci are new? Use [novel loci](../../ExtractNovel.md) on the leads.
- Several studies: `SumstatsMulti.get_lead_multi()`.

## Quick start

=== "CLI"

    ```bash
    gwaslab ops get-lead --in t2d.gsf --out leads.tsv
    ```

=== "Python"

    ```python
    --8<-- "examples/guides/lead_variants.py:quick"
    ```

On the BBJ type 2 diabetes sumstats this returns 75 loci:

| SNPID | rsID | CHR | POS | EA | NEA | BETA | SE | P |
|---|---|---|---|---|---|---|---|---|
| 1:22046558_A_C | rs10799708 | 1 | 22046558 | C | A | 0.0607 | 0.0103 | 3.94e-09 |
| 1:51174330_C_T | rs11205760 | 1 | 51174330 | C | T | 0.0723 | 0.0113 | 1.38e-10 |
| 2:27742603_T_C | rs780093 | 2 | 27742603 | C | T | -0.0690 | 0.0088 | 4.36e-15 |

All input columns are kept.

## Before you start

<!-- gl:requirements ops.get_lead -->
- Sumstats loaded and checked: `basic_check` (CLI `gwaslab qc basic-check`).
<!-- /gl -->
- `MLOG10P` or `P`. `MLOG10P` is used when present (it keeps P values below 1e-308);
  `use_p=True` ranks by `P` instead.
- A genome build only for `anno=True`.

## Recipes

### Change the threshold or the locus window

```python
--8<-- "examples/guides/lead_variants.py:threshold"
```

Variants that pass `sig_level` and lie within `window_kb` of each other form one locus.
A smaller window splits loci (75 → 77 at 250 kb); a looser threshold adds loci
(75 → 179 at 1e-5).

### Add the nearest gene

```python
--8<-- "examples/guides/lead_variants.py:anno"
```

`GENE` is the nearest gene and `LOCATION` the distance to it in bp (0 inside the gene).
Genes come from Ensembl for the sumstats build (`source="refseq"` or `gtf_path=` for
others).

### Write the table

```python
--8<-- "examples/guides/lead_variants.py:save"
```

```bash
gwaslab ops get-lead --in t2d.gsf --sig-level 1e-5 --window-kb 250 --anno --out leads.tsv.gz
```

### Leads and novel loci in one run

```bash
gwaslab run lead-and-novel --in raw.tsv.gz --set known_path=known.tsv --out-dir out/
```

## Key options

<!-- gl:options ops.get_lead sig_level window_kb use_p anno source gtf_path wc_correction -->
| Python | CLI | Default | Meaning |
|---|---|---|---|
| `sig_level` | `--sig-level` | `5e-08` | Genome-wide significance threshold on P. |
| `window_kb` | `--window-kb` | `500` | Variants within this distance (kb) of a more significant variant belong to its locus. |
| `use_p` | `--use-p` | `false` | Rank by P instead of MLOG10P. |
| `anno` | `--anno` | `false` | Add the nearest gene (LOCATION, GENE). |
| `source` | `--source` | `"ensembl"` | Gene annotation source for `anno`. |
| `gtf_path` | `--gtf-path` | `null` | Custom GTF for `anno`. |
| `wc_correction` | `--wc-correction` | `false` | Add winner's-curse-corrected effects (BETA_WC). |
<!-- /gl -->

## Troubleshooting

| Symptom | Cause | Fix |
|---|---|---|
| Empty table, log says `No lead snps at given significance threshold` | Nothing passes `sig_level` | Check the P column; loosen `sig_level` |
| Exit 3 `get_lead needs MLOG10P or P` | Neither column was loaded | Fill it: `gwaslab qc fill-data --in s.gsf --cols P --out s.gsf` |
| One huge locus spanning megabases | Significant variants keep chaining within `window_kb` (e.g. the MHC) | Expected for distance grouping; use clumping for LD-independent signals |

## See also

- [Clumping](../../Clumping.md): LD-based independent signals.
- [Novel loci](../../ExtractNovel.md): compare leads with known loci or the GWAS Catalog.
- [Regional plot](../plot/regional-plot.md): plot one locus.

??? note "Changes from v4"
    `get_lead(windowsizekb=500, scaled=..., gls=...)` is `get_lead(window_kb=500)`.
    `scaled` was dropped (`MLOG10P` is used when present; `use_p=True` forces `P`); `gls`
    was dropped (the result is always a DataFrame); `out=` writes it to a file.
    `gl.plot_lead_overlap()` was removed; use `SumstatsMulti.get_lead_multi()`.
