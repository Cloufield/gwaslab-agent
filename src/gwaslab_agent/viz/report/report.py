"""Report rendering for GWASLab (L3).

The steps of a QC report (basic QC, harmonization, lead variants, plots, output) and its
checks run on the ``Sumstats`` object in ``gwaslab_agent.sumstats.report.generate_qc_report``;
this module only writes the HTML (or PDF) from their results. Every label and value is
HTML-escaped.
"""

import html
import math
import os
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from gwaslab_agent.common.log import Log

# Try to import PDF generation library
try:
    import weasyprint
    HAS_WEASYPRINT = True
except ImportError:
    HAS_WEASYPRINT = False
    weasyprint = None


def write_qc_report(
    *,
    output_path: Path,
    n_variants: int,
    lead_variants: pd.DataFrame,
    mqq_plot_path: Path | None,
    regional_plots: list[dict[str, Any]],
    report_title: str,
    plots_dir: Path,
    processing_steps: list[str],
    harmonization_performed: bool,
    output_files: list[str],
    summary_dict: dict[str, Any] | None,
    log_text: str,
    log: Log,
    checks: list[dict[str, Any]] | None = None,
    verdict: str | None = None,
    n_variants_before: int | None = None,
    generated: str | None = None,
) -> Path:
    """Write the QC report as HTML, or PDF when ``output_path`` ends with ``.pdf``.

Parameters
----------
output_path : Path
    Report path (``.html`` or ``.pdf``).
n_variants : int
    Number of variants in the sumstats.
lead_variants : pandas.DataFrame
    Lead variants table.
mqq_plot_path : Path or None
    Manhattan-QQ plot image.
regional_plots : list of dict
    Regional plot records (``variant_id``, ``chrom``, ``pos``, ``plot_path``, ...).
report_title : str
    Report title.
plots_dir : Path
    Directory holding the plot images.
processing_steps : list of str
    Steps that were run.
harmonization_performed : bool
    Whether harmonization ran.
output_files : list of str
    Sumstats files written by the report.
summary_dict : dict, optional
    Output of ``Sumstats.summary()``.
log_text : str
    Log text included in the report.
log : Log
    Log for progress messages.
checks : list of dict, optional
    Report checks (``id``, ``name``, ``status``, ``value``, ``detail``), shown first.
verdict : str, optional
    Overall result of the checks: ``pass``, ``warn`` or ``fail``.
n_variants_before : int, optional
    Number of variants before QC.
generated : str, optional
    Time stamp shown in the report; now by default.

Returns
-------
Path
    The written report; the HTML file when PDF conversion is unavailable or fails.
"""
    output_path_obj = Path(output_path)
    output_dir = output_path_obj.parent
    log.write("\nGenerating HTML report...")
    html_content = _generate_html_report(
        n_variants=n_variants,
        lead_variants=lead_variants,
        mqq_plot_path=mqq_plot_path,
        regional_plots=regional_plots,
        report_title=report_title,
        output_dir=output_dir,
        processing_steps=processing_steps,
        harmonization_performed=harmonization_performed,
        output_files=output_files,
        summary_dict=summary_dict,
        log_text=log_text,
        checks=checks or [],
        verdict=verdict,
        n_variants_before=n_variants_before,
        generated=generated or pd.Timestamp.now().strftime("%Y-%m-%d %H:%M:%S"),
    )
    html_path = output_path_obj.with_suffix(".html")  # always written; the PDF is made from it
    html_path.write_text(html_content, encoding="utf-8")
    if output_path_obj.suffix.lower() != ".pdf":
        log.write(f"\nReport saved to: {output_path}")
        log.write("=" * 80)
        return output_path_obj
    return _to_pdf(html_content, output_path_obj, html_path, log)


def _to_pdf(html_content: str, pdf_path: Path, html_path: Path, log: Log) -> Path:
    """Convert the report to PDF with weasyprint; the HTML file when that is not possible."""
    log.write("\nConverting HTML to PDF...")
    if HAS_WEASYPRINT:
        try:
            # base_url lets weasyprint resolve the relative image paths
            weasyprint.HTML(string=html_content, base_url=str(pdf_path.parent)).write_pdf(pdf_path)
            log.write(f"PDF report saved to: {pdf_path}")
            log.write("=" * 80)
            return pdf_path
        except Exception as e:  # noqa: BLE001 — weasyprint fails in many system-specific ways; the HTML report is the fallback
            log.write(f"WARNING: Failed to generate PDF with weasyprint: {e}")
            log.write("  Note: weasyprint may require additional system dependencies.")
            log.write("  On Ubuntu/Debian: sudo apt-get install python3-weasyprint")
            log.write("  Or install via pip: pip install weasyprint")
            log.write("HTML report saved instead.")
    else:
        log.write("WARNING: weasyprint is not installed. HTML report saved instead.")
        log.write("To generate PDF reports, install weasyprint:")
        log.write("  pip install weasyprint")
    log.write(f"HTML report saved to: {html_path}")
    log.write("=" * 80)
    return html_path


# --- value formatting ---------------------------------------------------------------------

def _is_missing(value: Any) -> bool:
    if value is None:
        return True
    try:
        return bool(pd.isna(value))
    except (TypeError, ValueError):  # lists, dicts
        return False


def _fmt(value: Any, kind: str | None = None) -> str:
    """Plain text for a value: ``kind`` is ``p`` (2 significant digits, exponent), ``pct``
    (a fraction shown as a percentage) or ``None``; dicts and lists are flattened."""
    if isinstance(value, dict):
        return "; ".join(f"{k}: {_fmt(v)}" for k, v in value.items()) or "none"
    if isinstance(value, (list, tuple, np.ndarray)):
        return ", ".join(_fmt(v) for v in value) or "none"
    if _is_missing(value):
        return ""
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, int):
        return f"{value:,}"
    if isinstance(value, float):
        if not math.isfinite(value):
            return str(value)
        if kind == "pct":
            return f"{value:.2%}"
        if kind == "p":
            return f"{value:.2e}"
        if value.is_integer() and abs(value) < 1e15:
            return f"{int(value):,}"
        return f"{value:.4g}"
    return str(value)


def _cell(value: Any, kind: str | None = None) -> str:
    return html.escape(_fmt(value, kind))


def _table(headers: list[str], rows: list[list[str]], cls: str = "") -> str:
    """A table from escaped cell HTML; ``headers`` are plain text."""
    head = "".join(f"<th>{html.escape(h)}</th>" for h in headers)
    body = "\n".join("<tr>" + "".join(f"<td>{c}</td>" for c in row) + "</tr>" for row in rows)
    attr = f' class="{cls}"' if cls else ""
    return f"<table{attr}>\n<thead><tr>{head}</tr></thead>\n<tbody>\n{body}\n</tbody>\n</table>"


def _counts(info: dict[str, Any], keys: list[str] | None = None,
            label=lambda k: k) -> list[list[str]]:
    """Rows of label, count and percentage from a ``summary()`` section, where each count
    ``k`` has its fraction under ``"k percentage"``."""
    keys = [k for k in info if not k.endswith(" percentage")] if keys is None else keys
    return [[f"<strong>{html.escape(label(k))}</strong>", _cell(info[k]), _cell(info.get(f"{k} percentage"), "pct")]
            for k in keys]


def _img(path: Path, output_dir: Path, alt: str) -> str:
    src = html.escape(os.path.relpath(path, output_dir), quote=True)
    return f'<div class="plot-container"><img src="{src}" alt="{html.escape(alt, quote=True)}"></div>'


# --- sections -------------------------------------------------------------------------------

_STATUS_LABEL = {"pass": "PASS", "warn": "WARN", "fail": "FAIL", "skip": "NOT CHECKED", "info": "INFO"}
_VERDICT_TEXT = {
    "pass": "All checks passed.",
    "warn": "Some checks need attention; read the warnings below.",
    "fail": "At least one check failed; the results are not usable as they are.",
}


def _badge(status: str) -> str:
    return f'<span class="badge badge-{html.escape(status)}">{_STATUS_LABEL.get(status, status.upper())}</span>'


def _check_value(check: dict[str, Any]) -> str:
    kind = "pct" if check.get("id") in ("p_consistency", "eaf") else None
    value = check.get("value")
    if check.get("id") == "lambda_gc" and isinstance(value, float):
        return html.escape(f"{value:.3f}")
    return _cell(value, kind)


def _verdict_banner(verdict: str | None) -> str:
    if not verdict:
        return ""
    return (f'<div class="verdict verdict-{html.escape(verdict)}">{_badge(verdict)} '
            f'{html.escape(_VERDICT_TEXT.get(verdict, ""))} <a href="#checks">See the checks.</a></div>')


def _checks_section(checks: list[dict[str, Any]]) -> str:
    rows = [[_badge(c["status"]), f"<strong>{html.escape(c['name'])}</strong>", _check_value(c),
             html.escape(c.get("detail", ""))] for c in checks]
    return _table(["Result", "Check", "Value", "Detail"], rows, cls="checks")


def _summary_section(*, n_variants: int, n_variants_before: int | None, lead_variants: pd.DataFrame,
                     processing_steps: list[str], harmonization_performed: bool,
                     output_files: list[str]) -> str:
    items: list[tuple[str, str]] = []
    if n_variants_before is not None:
        items.append(("Variants before QC", _cell(n_variants_before)))
    items.append(("Variants after QC" if n_variants_before is not None else "Total variants", _cell(n_variants)))
    n_leads = 0 if lead_variants is None else len(lead_variants)
    items.append(("Lead variants", _cell(n_leads)))
    if n_leads and "P" in lead_variants.columns:
        items.append(("Minimum P-value", _cell(pd.to_numeric(lead_variants["P"], errors="coerce").min(), "p")))
    if processing_steps:
        items.append(("Steps run in this report", _cell(processing_steps)))
    items.append(("Harmonization", "performed" if harmonization_performed else "not run"))
    if output_files:
        items.append(("Output files", _cell(output_files)))
    body = "\n".join(f'<div class="summary-item"><strong>{html.escape(k)}:</strong> {v}</div>' for k, v in items)
    return f'<div class="summary">\n{body}\n</div>'


_LEAD_COLUMNS = ["SNPID", "CHR", "POS", "EA", "NEA", "P", "MLOG10P", "BETA", "SE"]


def _leads_section(lead_variants: pd.DataFrame) -> str:
    columns = [c for c in _LEAD_COLUMNS if c in lead_variants.columns] or lead_variants.columns.tolist()[:10]
    rows = [[_cell(row.get(c), "p" if c == "P" else None) for c in columns] for _, row in lead_variants.iterrows()]
    return _table(columns, rows)


def _regional_section(regional_plots: list[dict[str, Any]], output_dir: Path) -> str:
    parts = []
    for i, info in enumerate(regional_plots, 1):
        lines = [f"<h3>Locus {i}: {_cell(info['variant_id'])}</h3>",
                 f"<p><strong>Location:</strong> chr{_cell(info['chrom'])}:{_cell(info['pos'])}</p>"]
        for key, label, kind in (("p", "P-value", "p"), ("mlog10p", "-log10(P)", None),
                                 ("beta", "BETA", None), ("se", "SE", None)):
            if not _is_missing(info.get(key)):
                lines.append(f"<p><strong>{label}:</strong> {_cell(info[key], kind)}</p>")
        if Path(info["plot_path"]).exists():
            lines.append(_img(Path(info["plot_path"]), output_dir, f"Regional plot for {info['variant_id']}"))
        parts.append('<div class="variant-info">\n' + "\n".join(lines) + "\n</div>")
    return "\n".join(parts)


_OVERVIEW_SKIP = {"QC and Harmonization"}  # step records miss steps run inside report; see the checks


def _summary_tables(summary: dict[str, Any]) -> list[tuple[str, str, str]]:
    """(anchor, title, html) for each ``summary()`` section present."""
    out: list[tuple[str, str, str]] = []
    overview = summary.get("overview", summary.get("META"))
    if overview:
        rows = [[f"<strong>{html.escape(str(k))}</strong>", _cell(v)] for k, v in overview.items()
                if k not in _OVERVIEW_SKIP]
        out.append(("summary-overview", "Overview", _table(["Metric", "Value"], rows)))
    chroms = summary.get("chromosomes", summary.get("CHR"))
    if chroms:
        keys = [k for k in chroms if k.startswith("chr") and not k.endswith(" percentage")]
        rows = _counts(chroms, keys)
        if "Chromosomes_numbers" in chroms:
            rows.insert(0, ["<strong>Number of chromosomes</strong>", _cell(chroms["Chromosomes_numbers"]), ""])
        out.append(("summary-chromosome-distribution", "Chromosome distribution",
                    _table(["Chromosome", "Variants", "Percentage"], rows)))
    missing = summary.get("missing_values", summary.get("MISSING")) or {}
    if missing.get("Missing_total", 0):
        rows = _counts(missing, label=lambda k: "Any column" if k == "Missing_total" else k[len("Missing_"):])
        out.append(("summary-missing-values", "Missing values", _table(["Column", "Missing", "Percentage"], rows)))
    if summary.get("MAF"):
        out.append(("summary-maf-distribution", "Minor allele frequency (MAF)",
                    _table(["Category", "Variants", "Percentage"], _counts(summary["MAF"]))))
    p_info = summary.get("p_values", summary.get("P"))
    if p_info:
        rows = _counts(p_info, [k for k in p_info if k != "Minimum" and not k.endswith(" percentage")])
        if "Minimum" in p_info:
            rows.insert(0, ["<strong>Minimum P</strong>", _cell(p_info["Minimum"], "p"), ""])
        out.append(("summary-pvalue-statistics", "P-values", _table(["Metric", "Variants", "Percentage"], rows)))
    status = summary.get("variant_status")
    if status:
        total = sum(v.get("count", 0) for v in status.values() if isinstance(v, dict)) or 1
        rows = [[f"<code>{html.escape(code)}</code>", _cell(v.get("explanation", v.get("description", ""))),
                 _cell(v.get("count", 0)), _cell(v.get("count", 0) / total, "pct")]
                for code, v in status.items() if isinstance(v, dict)]
        out.append(("summary-variant-status", "Variant status",
                    _table(["Status code", "Fields set", "Variants", "Percentage"], rows)))
    out.extend(_metadata_tables(summary))
    return out


_METADATA_LABELS = {
    "variant_number": ("Variants", None),
    "min_P": ("Minimum P", "p"),
    "min_minor_allele_freq": ("Minimum minor allele frequency", None),
    "sample_size": ("Maximum N", None),
    "sample_size_median": ("Median N", None),
    "sample_size_min": ("Minimum N", None),
}


def _metadata_tables(summary: dict[str, Any]) -> list[tuple[str, str, str]]:
    out = []
    for key, anchor, title in (("variants", "summary-variant-metadata", "Variant metadata"),
                               ("samples", "summary-sample-metadata", "Sample size")):
        info = summary.get(key)
        if info:
            rows = []
            for k, v in info.items():
                label, kind = _METADATA_LABELS.get(k, (k, None))
                rows.append([f"<strong>{html.escape(label)}</strong>", _cell(v, kind)])
            out.append((anchor, title, _table(["Metric", "Value"], rows)))
    return out


def _citation() -> str:
    """The GWASLab reference, from ``citations.yaml``."""
    from gwaslab_agent.common.citations import citation_entries, format_citation

    return "Please cite GWASLab when using this report: " + format_citation(citation_entries(["gwaslab"])[0])


def _generate_html_report(
    *,
    n_variants: int,
    lead_variants: pd.DataFrame,
    mqq_plot_path: Path | None,
    regional_plots: list[dict[str, Any]],
    report_title: str,
    output_dir: Path,
    processing_steps: list[str],
    harmonization_performed: bool,
    output_files: list[str],
    summary_dict: dict[str, Any] | None,
    log_text: str,
    checks: list[dict[str, Any]],
    verdict: str | None,
    n_variants_before: int | None,
    generated: str,
) -> str:
    """The report HTML; sections that have no content are left out of the page and the contents."""
    has_leads = lead_variants is not None and len(lead_variants) > 0
    sections: list[tuple[str, str, str, list[tuple[str, str]]]] = []  # anchor, title, html, sub-entries
    if checks:
        sections.append(("checks", "Checks", _checks_section(checks), []))
    sections.append(("summary", "Summary", _summary_section(
        n_variants=n_variants, n_variants_before=n_variants_before, lead_variants=lead_variants,
        processing_steps=processing_steps, harmonization_performed=harmonization_performed,
        output_files=output_files), []))
    if mqq_plot_path and Path(mqq_plot_path).exists():
        sections.append(("manhattan-qq-plot", "Manhattan-QQ plot", _img(Path(mqq_plot_path), output_dir, "MQQ plot"), []))
    if has_leads:
        sections.append(("lead-variants", "Lead variants", _leads_section(lead_variants), []))
    if regional_plots:
        sections.append(("regional-plots", "Regional plots", _regional_section(regional_plots, output_dir), []))
    if summary_dict:
        tables = _summary_tables(summary_dict)
        body = "\n".join(f'<div class="summary-category"><h3 id="{a}">{html.escape(t)}</h3>\n{h}\n</div>'
                         for a, t, h in tables)
        sections.append(("summary-statistics", "Summary statistics", body, [(a, t) for a, t, _ in tables]))
    if log_text:
        sections.append(("processing-log", "Processing log",
                         f'<div class="log-container">{html.escape(log_text)}</div>', []))
    sections.append(("citation", "Citation", f'<div class="summary">{html.escape(_citation())}</div>', []))

    toc = []
    for anchor, title, _, subs in sections:
        sub = "".join(f'<li><a href="#{a}">{html.escape(t)}</a></li>' for a, t in subs)
        toc.append(f'<li><a href="#{anchor}">{html.escape(title)}</a>' + (f"<ul>{sub}</ul>" if sub else "") + "</li>")
    body = "\n".join(f'<div class="section">\n<h2 id="{a}">{html.escape(t)}</h2>\n{h}\n</div>' for a, t, h, _ in sections)
    title = html.escape(report_title)
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>{title}</title>
<style>{_CSS}</style>
</head>
<body>
<div class="container">
<h1>{title}</h1>
<div class="timestamp">Generated: {html.escape(generated)}</div>
{_verdict_banner(verdict) if checks else ""}
<div class="toc">
<h2 id="toc">Contents</h2>
<ul>
{chr(10).join(toc)}
</ul>
</div>
{body}
</div>
</body>
</html>
"""


_CSS = """
body { font-family: Arial, sans-serif; line-height: 1.6; margin: 0; padding: 20px; background-color: #f5f5f5; }
.container { max-width: 1200px; margin: 0 auto; background-color: white; padding: 30px;
  box-shadow: 0 0 10px rgba(0,0,0,0.1); }
h1 { color: #2c3e50; border-bottom: 3px solid #3498db; padding-bottom: 10px; }
h2 { color: #34495e; margin-top: 30px; border-bottom: 2px solid #ecf0f1; padding-bottom: 5px; }
h3 { color: #7f8c8d; margin-top: 20px; }
.section { margin: 20px 0; }
.plot-container { text-align: center; margin: 20px 0; }
.plot-container img { max-width: 100%; height: auto; border: 1px solid #ddd; border-radius: 4px;
  box-shadow: 0 2px 4px rgba(0,0,0,0.1); }
table { width: 100%; border-collapse: collapse; margin: 20px 0; }
th, td { border: 1px solid #ddd; padding: 10px 12px; text-align: left; vertical-align: top; }
th { background-color: #3498db; color: white; font-weight: bold; }
tr:nth-child(even) { background-color: #f2f2f2; }
.summary { background-color: #ecf0f1; padding: 15px; border-radius: 5px; margin: 20px 0; }
.summary-item { margin: 5px 0; }
.variant-info { background-color: #f8f9fa; padding: 15px; border-left: 4px solid #3498db; margin: 15px 0; }
.timestamp { color: #7f8c8d; font-size: 0.9em; margin-top: 10px; }
.log-container { background-color: #2c3e50; color: #ecf0f1; padding: 15px; border-radius: 5px; margin: 20px 0;
  font-family: 'Courier New', monospace; font-size: 0.85em; max-height: 500px; overflow-y: auto;
  white-space: pre-wrap; word-wrap: break-word; }
.summary-category { margin: 20px 0; }
.summary-category h3 { color: #3498db; border-bottom: 1px solid #3498db; padding-bottom: 5px; }
.toc { background-color: #f8f9fa; border: 1px solid #dee2e6; border-radius: 6px; padding: 16px 20px;
  margin: 20px 0 30px 0; }
.toc h2 { margin-top: 0; border-bottom: none; padding-bottom: 0; }
.toc ul { margin: 8px 0 0 0; padding-left: 22px; }
.toc li { margin: 4px 0; }
.toc a { color: #2c3e50; text-decoration: none; }
.toc a:hover { color: #3498db; text-decoration: underline; }
.badge { display: inline-block; min-width: 4.5em; padding: 2px 8px; border-radius: 4px; font-size: 0.8em;
  font-weight: bold; text-align: center; color: white; background-color: #7f8c8d; }
.badge-pass { background-color: #1e7e34; }
.badge-warn { background-color: #b35c00; }
.badge-fail { background-color: #b02a37; }
.verdict { padding: 12px 15px; border-radius: 5px; margin: 15px 0; border-left: 6px solid #7f8c8d;
  background-color: #f8f9fa; }
.verdict-pass { border-left-color: #1e7e34; }
.verdict-warn { border-left-color: #b35c00; }
.verdict-fail { border-left-color: #b02a37; }
table.checks td:first-child { width: 7em; }
"""
