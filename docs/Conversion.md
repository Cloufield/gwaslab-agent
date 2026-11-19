# Statistics conversion

Use `fill_data` to derive summary-statistic columns from those already present.
See [Z, P and χ²](calculations/z-p-chi-square.md) for formulas, source
priorities, degrees of freedom and extreme P values.

## fill_data()

```python
mysumstats.fill_data(cols=["MLOG10P", "Z"])
```

The method fills in rounds so new columns can supply later conversions.
It skips existing target columns unless `overwrite=True`. Request
`P_MANTISSA` and `P_EXPONENT` alongside `MLOG10P` to keep the two columns
that represent P in scientific notation.

See the [operation reference](reference/qc.md#qcfill_data) for the
supported targets and options.

## Examples

!!! example "Basic conversion"
    ```python
    # Raw data with **BETA**, **SE**, **P**
    # **SNPID**	**CHR**	**POS**	**EA**	**NEA**	**EAF**	**BETA**	**SE**	**P**	**STATUS**
    # 1:725932_G_A	1	725932	G	A	0.9960	-0.0737	0.1394	0.5970	9999999

    # Fill missing statistics
    # GWASLab will automatically search for equivalent statistics
    mysumstats.fill_data(cols=["MLOG10P", "Z", "OR", "OR_95L", "OR_95U"])

    ```

!!! example "Fill statistics in a significant subset"
    ```python
    mysumstats.filter_value(expr="P < 5e-8")
    mysumstats.fill_data(cols=["MLOG10P", "Z"])
    ```

!!! example "Overwrite existing columns"
    ```python
    # Overwrite existing **MLOG10P** values
    mysumstats.fill_data(
        cols=["MLOG10P"],
        overwrite=True
    )
    ```

!!! example "Fill single column"
    ```python
    # Fill a single column
    mysumstats.fill_data(cols=["Z"])
    ```

!!! example "Fill MAF from EAF"
    ```python
    # Calculate **MAF** from **EAF**
    mysumstats.fill_data(cols=["MAF"])
    # **MAF** = min(**EAF**, 1-**EAF**)
    ```

!!! example "Extreme P values"
    ```python
    # From existing Z or BETA and SE, retaining a scientific-notation representation
    mysumstats.fill_data(cols=["MLOG10P", "P_MANTISSA", "P_EXPONENT"])
    ```

!!! example "Fill SIGNIFICANT column"
    ```python
    # Create a SIGNIFICANT column based on **P**-value threshold
    mysumstats.fill_data(
        cols=["SIG"],
        sig_level=5e-8
    )
    # Creates SIGNIFICANT column: True if **P** < 5e-8 or **MLOG10P** > 7.3
    ```
