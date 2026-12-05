# QC report

A QC report combines basic QC, a table of pass/warn/fail checks, a table of significant
lead variants, a Manhattan–QQ plot, a data summary and the processing log. It can include
regional plots for individual lead variants. Install the `viz` extra for plotting.

## Generate a report

=== "Python"

    ```python
    import gwaslab_agent as gl

    s = gl.load("sumstats.tsv.gz", fmt="auto", build="19")
    files = s.report(out="qc_report.html")
    print(files["report"])
    ```

=== "CLI"

    ```bash
    gwaslab-agent io load --path sumstats.tsv.gz --fmt auto --build 19 --out raw.gsf
    gwaslab-agent viz report --in raw.gsf --out qc_report.html
    ```

The report runs basic QC before selecting lead variants. In Python it applies the
checks to the supplied object. Use `s.copy().report(...)` to keep the original
study for another analysis.

Use `.html` for an HTML report or `.pdf` for a PDF. PDF conversion requires
`weasyprint` and its system libraries. If PDF conversion is unavailable, GWASLab
writes HTML. Check the returned `report` path for the file that was written.

## Read the checks

The report opens with an overall result and a table of checks. Each check reads the table
after this run's QC and is marked PASS, WARN, FAIL, NOT CHECKED (its columns are missing) or
INFO (shown, not judged). The overall result is the worst PASS, WARN or FAIL.

| Check | Warns or fails when |
| --- | --- |
| Variants after QC | Fails when none is left; warns when QC removed more than 10% |
| Required columns | Fails without CHR, POS, EA, NEA or an association statistic; warns without an effect or SE |
| Genome build | Warns when the build is unknown |
| Sample size (N) | Warns without N or N_CASE and N_CONTROL |
| Effect allele frequency | Warns without EAF |
| Duplicate variants | Warns when rows repeat CHR, POS, EA and NEA |
| Genomic inflation (lambda GC) | Warns outside 0.9–1.1; INFO for fewer than 1,000 variants |
| P vs BETA/SE | Warns when more than 1% of variants differ beyond the tolerance of `check_data_consistency` |
| Regional plots | Warns when a regional plot failed |

Lambda GC above 1.1 is not proof of confounding: a large polygenic study can exceed it. The
intercept of LD score regression separates the two.

The same checks, the overall result, the variant counts before and after QC, the lead
variants and the written files are saved as JSON next to the report (`qc_report.json` for
`qc_report.html`). Read its path from `files["report_json"]`, or from the CLI result.

```python
import json

record = json.loads(files["report_json"].read_text())
print(record["verdict"])
for check in record["checks"]:
    print(check["status"], check["name"], check["detail"])
```

## Configure checks and plots

Pass each operation's options in the corresponding dictionary. For regional plots,
use an indexed reference VCF in the study's genome build to colour variants by LD.
GWASLab takes the region window from `get_lead_kwargs["window_kb"]`.

```python
files = s.report(
    out="qc_report.html",
    report_title="GWAS quality control",
    basic_check_kwargs={"remove": True, "remove_dup": True},
    get_lead_kwargs={"sig_level": 5e-8, "window_kb": 500},
    mqq_plot_kwargs={"style_overrides": {"save.dpi": 300}},
    regional_plot_kwargs={"ld_vcf": "reference.vcf.gz", "build": "19"},
)
```

The CLI accepts these dictionaries as JSON.

```bash
gwaslab-agent viz report --in raw.gsf --out qc_report.html \
  --basic-check-kwargs '{"remove": true, "remove_dup": true}' \
  --get-lead-kwargs '{"sig_level": 5e-8, "window_kb": 500}' \
  --mqq-plot-kwargs '{"style_overrides": {"save.dpi": 300}}' \
  --regional-plot-kwargs '{"ld_vcf": "reference.vcf.gz", "build": "19"}'
```

## Export the checked summary statistics

Pass `output_kwargs` with `out` and options from the
[save guide](guides/load-save/save.md). The default export format is `gwaslab`.
Read the actual exported path from `files["sumstats"]`.

=== "Python"

    ```python
    files = s.report(
        out="qc_report.html",
        output_kwargs={"out": "checked", "fmt": "gwaslab"},
    )
    print(files["sumstats"])
    ```

=== "CLI"

    ```bash
    gwaslab-agent viz report --in raw.gsf --out qc_report.html \
      --output-kwargs '{"out": "checked", "fmt": "gwaslab"}'
    ```

The returned files include `report`, `report_json` and `plots`. The plot directory sits next to the
report. When a regional plot fails, the report can still be written and
`regional_plot_errors` points to the table of affected variants and errors.

[Report parameters](reference/viz.md#vizreport) · [CLI report workflow](CLI.md#qc-report)
