# MR-MEGA clean-room rewrite: interface contract

This file states only what GWASLab needs from the MR-MEGA modules: function names, inputs,
outputs and GWASLab conventions. It says nothing about how MR-MEGA computes its results.
The method comes from `SPEC.md` in this folder, written from the published paper and the
MR-MEGA user documentation only.

## Modules

1. `src/gwaslab_agent/algorithm/heterogeneity/mrmega.py` (layer L0): pure NumPy/SciPy
   numerics. No pandas, I/O or logging. The implementer chooses the function names; give each
   public function a NumPy docstring with `Parameters`, `Returns`, a `Notes` section with the
   formula in `$...$`/`$$...$$` LaTeX, and `References`. Never write "Default is".
2. `src/gwaslab_agent/extension/mrmega/mrmega.py` (layer L3 `extension/`): the table
   adapter. It may import NumPy, SciPy, pandas, the standard library, the L0 module above,
   `gwaslab_agent.common.errors.UsageError` and `gwaslab_agent.common.log.Log`.

## Public entry points (in the adapter)

```python
def meta_regress_mrmega_python(sumstats_multi, num_pcs=2, use_genomic_control=True,
                               use_gco=True, min_maf=0.01, log=None,
                               selected_marker_snpids=None) -> pandas.DataFrame | None
def meta_regress_mrmega(...same parameters...)  # alias that calls the function above
```

The public op `run_meta_regression` calls
`meta_regress_mrmega_python(self.data, num_pcs=..., use_genomic_control=...,
use_gco=..., min_maf=..., log=self.log)`.

### Input

- `sumstats_multi`: a pandas DataFrame, or an object whose `.data` attribute is one;
  otherwise raise `UsageError`.
- One row per variant, alleles already aligned across studies. Required columns `CHR`
  (integer chromosome) and `POS`. `SNPID`, `EA`, `NEA` are copied to the output when present.
- Study `i` (an integer ≥ 1; numbers need not be contiguous) supplies `BETA_i`, `SE_i`,
  `EAF_i` and optionally `N_i`. Studies are found from these column names and processed in
  increasing study number. Missing `CHR`/`POS` or a study lacking any of `BETA_i`, `SE_i`,
  `EAF_i`, or no study at all: raise `UsageError` naming the missing columns.
- A study contributes to a variant when its BETA, SE and EAF are finite, SE > 0 and
  0 ≤ EAF ≤ 1 (nullable dtypes and `pd.NA` count as missing).
- `num_pcs`: non-negative integer, else `UsageError`. `min_maf`: real in [0, 0.5), else
  `UsageError`. `selected_marker_snpids`: optional list of `SNPID`s to use as the markers
  for the ancestry axes instead of the automatic selection.
- `log`: a `Log`; create one when `None`. Write short progress lines (studies, axes,
  markers used, output genomic-control factor) and warnings for degenerate cases.

### Output

One row per input variant, **sorted by `CHR`, then `POS` (stable)**, with these columns in
this order and dtypes:

| Column | dtype | Meaning |
| --- | --- | --- |
| `beta_0`, `se_0`, …, `beta_T`, `se_T` | float64 | Coefficients and SEs: intercept (0) and one per ancestry axis, `T = num_pcs` |
| `chisq_association`, `ndf_association`, `P-value_association` | float64 | Association test |
| `chisq_ancestry_het`, `ndf_ancestry_het`, `P-value_ancestry_het` | float64 | Heterogeneity correlated with ancestry |
| `chisq_residual_het`, `ndf_residual_het`, `P-value_residual_het` | float64 | Residual heterogeneity |
| `lnBF` | float64 | Log Bayes factor of association, as defined in SPEC.md |
| `Comments` | object (str) | `""` when fitted; otherwise one reason (below) |
| `Ncohort` | int64 | Number of contributing studies |
| `Nsample` | int64 | Sample size over contributing studies (0 when no `N_i`), as defined in SPEC.md |
| `EAF` | float64 | Pooled effect-allele frequency, as defined in SPEC.md |
| `Effects` | object (str) | One character per study in study order: `+`, `-`, `0` (zero effect) or `?` (not contributing) |
| `SNPID`, `CHR`, `POS`, `EA`, `NEA` | as input | Identifiers, when present |
| `BETA`, `SE` | float64 | Copies of `beta_0`, `se_0` |
| `P` | float64 | Copy of `P-value_association` |
| `Z` | float64 | `beta_0 / se_0` |
| `Q_HET`, `DOF`, `P_HET` | float64 | Copies of the residual-heterogeneity chi-square, df and P |
| `I2_HET` | float64 | `max(0, (Q_HET − DOF) / Q_HET)` |

Unfitted variants have NaN statistics. `Comments` values:

- `NoValidStudies`: no contributing study;
- `SmallCohortCount`: too few contributing studies for the requested model (the minimum
  comes from SPEC.md);
- `NoAncestryMarkers`: `num_pcs > 0` and no usable marker for the ancestry axes;
- `collinear`: the design restricted to the contributing studies is rank deficient;
- `NumericalFailure`: the fit produced non-finite results.

Return an empty DataFrame (or `None`) when the input has no rows.

## Conventions

- P values from chi-square statistics must keep relative precision for very strong signals
  (use upper-tail functions such as `scipy.stats.chi2.sf` or `scipy.special.chdtrc`, never
  `1 − cdf`).
- Fits are vectorised: variants that share the same set of contributing studies can be fitted
  together. Process large tables in blocks to bound memory.
- Results must not depend on the input row order beyond the documented output sort.
