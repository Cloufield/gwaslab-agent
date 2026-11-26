# Per-SNP R² and F

`get_per_snp_r2` estimates the fraction of phenotype variance explained by
each variant. See [Per-SNP R² and F](calculations/per-snp-r2.md) for the
formulas, examples and limitations of the different calculation routes.

## Inputs and outputs

- Quantitative traits use `BETA` and `EAF`. With `estimate_var_y=True`, also
  supply `SE` and `N`.
- Binary traits use log-odds `BETA`, `EAF`, case and control counts and
  population prevalence. Case and control counts can be columns
  `N_CASE` and `N_CONTROL` or arguments `n_case` and `n_control`.
- Results include `SNPR2`, `F` when `N` is present, and `ADJUSTED_SNPR2`
  when `adjusted=True`.

See the [operation reference](reference/ops.md#opsget_per_snp_r2) for the
full argument list.

## Examples

**Basic usage for quantitative trait:**

```python
import gwaslab_agent as gl

# Load sumstats
mysumstats = gl.load(
    "study.tsv.gz",
    snpid="SNP", chrom="CHR", pos="POS", ea="ALT", nea="REF",
    neaf="Frq", beta="BETA", se="SE", n="N",
)

# Calculate per-SNP R² with default settings (var_y=1)
mysumstats.get_per_snp_r2()

# View results
print(mysumstats.data[["SNPID", "BETA", "EAF", "SNPR2", "F"]].head())
```

**Quantitative trait with estimated Var(Y):**

```python
# Estimate Var(Y) from SE, N, and MAF
mysumstats.get_per_snp_r2(estimate_var_y=True)
```

**Quantitative trait with custom Var(Y):**

```python
# Provide known variance of the phenotype
mysumstats.get_per_snp_r2(var_y=2.5)
```

**Binary trait:**

```python
# For binary traits, provide case/control counts and prevalence
mysumstats.get_per_snp_r2(mode="b",
                          n_case=8500,
                          n_control=161500,
                          prevalence=0.10)
```

**With adjusted R²:**

```python
# Calculate adjusted R²
mysumstats.get_per_snp_r2(adjusted=True)
```

**Custom k for F-statistic:**

```python
# Use k=10 for F-statistic calculation
mysumstats.get_per_snp_r2(k=10)

# Or use all SNPs as k
mysumstats.get_per_snp_r2(k=None)
```
