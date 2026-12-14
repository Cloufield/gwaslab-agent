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
<div class="gl-opcard__calls"><code>gwaslab-agent loci lead</code><code>ss.lead_variants()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--in">in · sumstats</span><span class="gl-pill gl-pill--out">out · table</span><span class="gl-pill">needs · CHR, POS, MLOG10P|P</span><span class="gl-pill gl-pill--req">network?</span></div>

[All parameters →](../../reference/ops.md#opsget_lead){ .gl-opcard__link }
</div>
<!-- /gl -->

## When to use

- List the independent-by-distance loci of a GWAS for a results table.
- Pick regions for [regional plots](../plot/regional-plot.md) or fine-mapping.
- Need LD-based independence instead of distance? Use [clumping](../../Clumping.md)
  (`analysis.clump`, with a reference panel and a choice of built-in or PLINK 2 backend).
- Need to know which loci are new? Use [novel loci](../../ExtractNovel.md) on the leads.
- Several studies: `SumstatsMulti.lead_variants()`.

## Quick start

=== "CLI"

    ```bash
    gwaslab-agent loci lead --in t2d.gsf --out leads.tsv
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
- Sumstats loaded and checked: `ss.qc()` (CLI `gwaslab-agent qc check`).
- Columns `CHR`, `POS`, `MLOG10P|P`.
- network access for some options or files not cached yet (see the parameters).
<!-- /gl -->
- `MLOG10P` or `P`. `MLOG10P` is used when present (it keeps P values below 1e-308);
  `use_p=True` ranks by `P` instead.
- A genome build only for `anno=True`.

## How it works

`get_lead` reads the sumstats and returns a new table; `s.data` is not changed.

<!-- gl:flow ops.get_lead -->
<ol class="gl-diagram-flow" aria-label="Operation steps" role="list" markdown="0">
<li class="glf-node glf-io gl-diagram-card gl-diagram-input"><strong class="gl-diagram-title">Sumstats</strong><span class="gl-diagram-meta">input</span></li>
<li class="glf-node gl-diagram-card"><em aria-hidden="true">1</em><strong class="gl-diagram-title">Check the options</strong><span class="gl-diagram-meta">log <code>-Processing</code></span></li>
<li class="glf-node gl-diagram-card"><em aria-hidden="true">2</em><strong class="gl-diagram-title">Pick the ranking column</strong><span class="gl-diagram-meta">log <code>-Using</code></span></li>
<li class="glf-node gl-diagram-card"><em aria-hidden="true">3</em><strong class="gl-diagram-title">Keep the significant variants</strong><span class="gl-diagram-meta">log <code>-Found</code></span></li>
<li class="glf-node gl-diagram-card"><em aria-hidden="true">4</em><strong class="gl-diagram-title">Group into loci</strong><span class="gl-diagram-meta">log <code>-Grouping into loci</code></span></li>
<li class="glf-node gl-diagram-card"><em aria-hidden="true">5</em><strong class="gl-diagram-title">Pick one lead per locus</strong><span class="gl-diagram-meta">log <code>-Identified</code></span></li>
<li class="glf-node gl-diagram-card gl-diagram-input"><em aria-hidden="true">6</em><strong class="gl-diagram-title">Nearest gene</strong><span class="glf-tag gl-diagram-label">optional</span><span class="gl-diagram-meta">log <code>-Assigning gene names</code></span></li>
<li class="glf-node gl-diagram-card gl-diagram-input"><em aria-hidden="true">7</em><strong class="gl-diagram-title">Winner's curse</strong><span class="glf-tag gl-diagram-label">optional</span><span class="gl-diagram-meta">log <code>-Conducting Winner's Curse</code></span></li>
<li class="glf-node glf-io gl-diagram-card gl-diagram-input"><strong class="gl-diagram-title">table</strong><span class="gl-diagram-meta">returned</span></li>
</ol>
<!-- /gl -->

1. **Check the options.** `sig_level` must be in (0, 1] and `window_kb` at least 0;
   `wc_correction=True` needs `BETA` and `SE`. Otherwise the op stops with an input error
   (exit 3). `log: -Processing`
2. **Pick the ranking column.** `MLOG10P` when present, else `P`; `use_p=True` forces
   `P`. Only that column is used: a variant with `MLOG10P` missing is not significant even
   if its `P` is. `log: -Using`
3. **Keep the significant variants.** `P ≤ sig_level` (or `MLOG10P ≥ −log10(sig_level)`,
   compared in float64). On the `MLOG10P` route a variant that also has a finite, non-zero
   `P` is tested on `P`, so a Float32 `MLOG10P` (which rounds P = 5.0000001e-8 to the
   threshold) gives the same leads as `P`; `MLOG10P` decides where `P` is missing or 0.
   `CHR` and `POS` are read as integers (`X`, `Y`, `MT` → 23, 24, 25); significant variants
   without a valid `CHR` or `POS` are skipped with a warning (`log?: -Skipped`).
   `log: -Found`
4. **Group into loci.** Significant variants are sorted by `CHR` and `POS`; a new locus
   starts at each chromosome and wherever two consecutive significant variants are more
   than `window_kb` apart (exactly `window_kb` apart stays one locus). Loci chain: a locus can be longer than `window_kb`, and a
   variant can be further than `window_kb` from its lead (on the BBJ T2D data one locus
   spans 1.5 Mb). With a `TRAIT` column (QTL tables) loci are formed per trait.
   `log: -Grouping into loci`
5. **Pick one lead per locus.** The variant with the smallest `P` (largest `MLOG10P`); on a
   tie, the one with the smaller `POS`. The leads keep every input column.
   `log: -Identified`
6. **Nearest gene** (`anno=True`). Adds `LOCATION` and `GENE`, see the recipe below.
   `log?: -Assigning gene names`
7. **Winner's curse** (`wc_correction=True`). Adds `BETA_WC` by correcting each
   lead's effect for selection at `sig_level`. See the
   [conditional mean equation](../../methods/winners-curse.md). A lead with a missing
   `BETA` or `SE`, or `SE ≤ 0`, gets `BETA_WC` NaN and a warning; the other leads are
   corrected. A `sig_level` below about 1e-16 stops with an input error, because the
   selection threshold is not finite in float64.
   `log?: -Conducting Winner's Curse`

No significant variant: the table is empty, with the same columns and dtypes as a
non-empty result (including `LOCATION`, `GENE` and `BETA_WC` when requested), and the log
says `No lead snps at given significance threshold`.

## Recipes

### Change the threshold or the locus window

```python
--8<-- "examples/guides/lead_variants.py:threshold"
```

Significant variants at most `window_kb` apart form one locus (see How it works).
A smaller window splits loci (75 → 77 at 250 kb); a looser threshold adds loci
(75 → 179 at 1e-5).

### Add the nearest gene

```python
--8<-- "examples/guides/lead_variants.py:anno"
```

`GENE` is the nearest gene and `LOCATION` the distance to it in bp: 0 inside the gene,
negative when the variant is before the gene start and positive after its end, in genomic
coordinates (not strand-aware). With no gene within 1 Mb, or no `CHR`/`POS`, `LOCATION` is
the sentinel `1000000` and `GENE` is `Unknown`.
Genes come from Ensembl for the sumstats build (`source="refseq"` or `gtf_path=` for
others).

### Write the table

```python
--8<-- "examples/guides/lead_variants.py:save"
```

```bash
gwaslab-agent ops get-lead --in t2d.gsf --sig-level 1e-5 \
  --window-kb 250 \
  --anno --out leads.tsv.gz
```

### Leads and novel loci in one run

```bash
gwaslab-agent run lead-and-novel --in raw.tsv.gz \
  --set known_path=known.tsv --out-dir out/
```

## Key options

<!-- gl:options ops.get_lead sig_level window_kb use_p anno source gtf_path wc_correction -->
| Python | CLI | Default | Meaning |
|---|---|---|---|
| `sig_level` | `--sig-level` | `5e-08` | Genome-wide significance threshold on P. A row is significant when P ≤ `sig_level`; MLOG10P decides only where P is missing or 0 (underflow). No significant variant gives an empty table with the same columns. |
| `window_kb` | `--window-kb` | `500` | Significant variants more than this distance (kb) apart start a new locus; a locus can be longer than this when significant variants keep following each other. |
| `use_p` | `--use-p` | `false` | Rank by P instead of MLOG10P. |
| `anno` | `--anno` | `false` | Add the nearest gene (LOCATION, GENE). |
| `source` | `--source` | `"ensembl"` | Gene annotation source for `anno`. |
| `gtf_path` | `--gtf-path` | `null` | Custom GTF for `anno`. |
| `wc_correction` | `--wc-correction` | `false` | Add winner's-curse-corrected effects (BETA_WC). A lead with missing BETA or SE ≤ 0 gets a missing BETA_WC with a warning; `sig_level` below about 1e-16 raises `InputError`. |
<!-- /gl -->

## Troubleshooting

| Symptom | Cause | Fix |
|---|---|---|
| Empty table, log says `No lead snps at given significance threshold` | Nothing passes `sig_level` | Check the P column; loosen `sig_level` |
| Exit 3 `ops.get_lead needs column(s) MLOG10P or P` | Neither column was loaded | Fill it: `gwaslab-agent qc fill-data --in s.gsf --cols P --out s.gsf` |
| One huge locus spanning megabases | Significant variants keep chaining within `window_kb` (e.g. the MHC) | Expected for distance grouping; use clumping for LD-independent signals |
| Exit 3 `get_lead with wc_correction needs columns BETA and SE` | `wc_correction=True` on sumstats without effects | Fill them (`gwaslab-agent qc fill-data --in s.gsf --cols BETA SE --out s.gsf`) or drop `wc_correction` |
| Log warns `Skipped N significant variants without a valid CHR or POS` | Rows with missing or unreadable coordinates | Run `basic_check` first; it fixes or removes them |

## See also

- [Lead variants and density](../../methods/lead-variants-and-density.md) explains distance-connected loci and fixed windows.

- [Clumping](../../Clumping.md): LD-based independent signals.
- [Novel loci](../../ExtractNovel.md): compare leads with known loci or the GWAS Catalog.
- [Regional plot](../plot/regional-plot.md): plot one locus.

??? note "Changes from v4"
    `get_lead(windowsizekb=500, scaled=..., gls=...)` is `get_lead(window_kb=500)`.
    `scaled` was dropped (`MLOG10P` is used when present; `use_p=True` forces `P`); `gls`
    was dropped (the result is always a DataFrame); `out=` writes it to a file.
    `gl.plot_lead_overlap()` was removed; use `SumstatsMulti.get_lead_multi()`.
