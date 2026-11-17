"""Report rendering for GWASLab (L3).

The steps of a QC report (basic QC, harmonization, lead variants, plots, output) run on
the ``Sumstats`` object in ``gwaslab.sumstats.report.generate_qc_report``; this module only
writes the HTML (or PDF) from their results.
"""

from typing import Optional, Dict, Any, List
import os
import pandas as pd
from pathlib import Path
from gwaslab.common.log import Log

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
    mqq_plot_path: Optional[Path],
    regional_plots: List[Dict[str, Any]],
    report_title: str,
    plots_dir: Path,
    processing_steps: List[str],
    harmonization_performed: bool,
    output_files: List[str],
    summary_dict: Optional[Dict[str, Any]],
    log_text: str,
    log: Log,
    verbose: bool = True,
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
verbose : bool
    Write progress to the log.

Returns
-------
Path
    The written report; the HTML file when PDF conversion is unavailable or fails.
"""
    output_path_obj = Path(output_path)
    output_dir = output_path_obj.parent
    output_format = output_path_obj.suffix.lower()
    log.write("\nGenerating HTML report...", verbose=verbose)

    html_content = _generate_html_report(
        n_variants=n_variants,
        lead_variants=lead_variants,
        mqq_plot_path=mqq_plot_path,
        regional_plots=regional_plots,
        report_title=report_title,
        output_dir=output_dir,
        plots_dir=plots_dir,
        use_absolute_paths=False,
        processing_steps=processing_steps,
        harmonization_performed=harmonization_performed,
        output_files=output_files,
        summary_dict=summary_dict,
        log_text=log_text
    )
    
    # Save HTML report (always save HTML as intermediate)
    html_path = output_path_obj.with_suffix('.html')
    with open(html_path, 'w', encoding='utf-8') as f:
        f.write(html_content)
    
    # Convert to PDF if requested
    if output_format == '.pdf':
        pdf_path = output_path_obj
        log.write("\nConverting HTML to PDF...", verbose=verbose)
        
        if HAS_WEASYPRINT:
            try:
                # Convert HTML to PDF using weasyprint
                # base_url allows weasyprint to resolve relative paths for images
                weasyprint.HTML(string=html_content, base_url=str(output_dir)).write_pdf(pdf_path)
                log.write(f"PDF report saved to: {pdf_path}", verbose=verbose)
                log.write("=" * 80, verbose=verbose)
                return pdf_path
            except Exception as e:  # noqa: BLE001 — weasyprint fails in many system-specific ways; the HTML report is the fallback
                log.write(f"WARNING: Failed to generate PDF with weasyprint: {e}", verbose=verbose)
                log.write("  Note: weasyprint may require additional system dependencies.", verbose=verbose)
                log.write("  On Ubuntu/Debian: sudo apt-get install python3-weasyprint", verbose=verbose)
                log.write("  Or install via pip: pip install weasyprint", verbose=verbose)
                log.write("HTML report saved instead.", verbose=verbose)
                log.write(f"HTML report saved to: {html_path}", verbose=verbose)
                log.write("=" * 80, verbose=verbose)
                return html_path
        else:
            log.write("WARNING: weasyprint is not installed. HTML report saved instead.", verbose=verbose)
            log.write("To generate PDF reports, install weasyprint:", verbose=verbose)
            log.write("  pip install weasyprint", verbose=verbose)
            log.write(f"HTML report saved to: {html_path}", verbose=verbose)
            log.write("=" * 80, verbose=verbose)
            return html_path
    else:
        # HTML format
        log.write(f"\nReport saved to: {output_path}", verbose=verbose)
        log.write("=" * 80, verbose=verbose)
        return output_path_obj



def _generate_html_report(
    n_variants: int,
    lead_variants: pd.DataFrame,
    mqq_plot_path: Optional[Path],
    regional_plots: Dict[str, Path],
    report_title: str,
    output_dir: Path,
    plots_dir: Path,
    use_absolute_paths: bool = False,
    processing_steps: Optional[List[str]] = None,
    harmonization_performed: bool = False,
    output_files: Optional[List[str]] = None,
    summary_dict: Optional[Dict[str, Any]] = None,
    log_text: str = ""
) -> str:
    """Generate HTML content for the QC report.
    
Parameters
----------
n_variants : int
    Number of variants in the sumstats
lead_variants : pd.DataFrame
    DataFrame containing lead variants
mqq_plot_path : Path or None
    Path to MQQ plot image
regional_plots : list
    List of dictionaries containing regional plot information
report_title : str
    Title for the report
output_dir : Path
    Output directory
plots_dir : Path
    Directory containing plot images
use_absolute_paths : bool, optional
    Whether to use absolute paths for images (deprecated, kept for compatibility)
processing_steps : list, optional
    List of processing steps performed
harmonization_performed : bool, optional
    Whether harmonization was performed
output_files : list, optional
    List of output file paths
Returns
-------
str
    HTML content as string
"""
    if processing_steps is None:
        processing_steps = []
    if output_files is None:
        output_files = []
    html_parts = []
    
    # HTML header
    html_parts.append("""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>{}</title>
    <style>
        body {{
            font-family: Arial, sans-serif;
            line-height: 1.6;
            margin: 0;
            padding: 20px;
            background-color: #f5f5f5;
        }}
        .container {{
            max-width: 1200px;
            margin: 0 auto;
            background-color: white;
            padding: 30px;
            box-shadow: 0 0 10px rgba(0,0,0,0.1);
        }}
        h1 {{
            color: #2c3e50;
            border-bottom: 3px solid #3498db;
            padding-bottom: 10px;
        }}
        h2 {{
            color: #34495e;
            margin-top: 30px;
            border-bottom: 2px solid #ecf0f1;
            padding-bottom: 5px;
        }}
        h3 {{
            color: #7f8c8d;
            margin-top: 20px;
        }}
        .section {{
            margin: 20px 0;
        }}
        .plot-container {{
            text-align: center;
            margin: 20px 0;
        }}
        .plot-container img {{
            max-width: 100%;
            height: auto;
            border: 1px solid #ddd;
            border-radius: 4px;
            box-shadow: 0 2px 4px rgba(0,0,0,0.1);
        }}
        table {{
            width: 100%;
            border-collapse: collapse;
            margin: 20px 0;
        }}
        th, td {{
            border: 1px solid #ddd;
            padding: 12px;
            text-align: left;
        }}
        th {{
            background-color: #3498db;
            color: white;
            font-weight: bold;
        }}
        tr:nth-child(even) {{
            background-color: #f2f2f2;
        }}
        .summary {{
            background-color: #ecf0f1;
            padding: 15px;
            border-radius: 5px;
            margin: 20px 0;
        }}
        .summary-item {{
            margin: 5px 0;
        }}
        .variant-info {{
            background-color: #f8f9fa;
            padding: 15px;
            border-left: 4px solid #3498db;
            margin: 15px 0;
        }}
        .timestamp {{
            color: #7f8c8d;
            font-size: 0.9em;
            margin-top: 30px;
        }}
        .log-container {{
            background-color: #2c3e50;
            color: #ecf0f1;
            padding: 15px;
            border-radius: 5px;
            margin: 20px 0;
            font-family: 'Courier New', monospace;
            font-size: 0.85em;
            max-height: 500px;
            overflow-y: auto;
            white-space: pre-wrap;
            word-wrap: break-word;
        }}
        .summary-table {{
            margin: 20px 0;
        }}
        .summary-table table {{
            width: 100%;
        }}
        .summary-category {{
            margin: 20px 0;
        }}
        .summary-category h3 {{
            color: #3498db;
            border-bottom: 1px solid #3498db;
            padding-bottom: 5px;
        }}
        .toc {{
            background-color: #f8f9fa;
            border: 1px solid #dee2e6;
            border-radius: 6px;
            padding: 16px 20px;
            margin: 20px 0 30px 0;
        }}
        .toc h2 {{
            margin-top: 0;
            border-bottom: none;
            padding-bottom: 0;
        }}
        .toc ul {{
            margin: 8px 0 0 0;
            padding-left: 22px;
        }}
        .toc li {{
            margin: 6px 0;
        }}
        .toc a {{
            color: #2c3e50;
            text-decoration: none;
        }}
        .toc a:hover {{
            color: #3498db;
            text-decoration: underline;
        }}
    </style>
</head>
<body>
    <div class="container">
        <h1>{}</h1>
        <div class="timestamp">Generated: {}</div>
    """.format(
        report_title,
        report_title,
        pd.Timestamp.now().strftime("%Y-%m-%d %H:%M:%S")
    ))

    # Table of contents (generated from available sections)
    toc_entries = [
        ("Summary", "summary"),
        ("Manhattan-QQ Plot", "manhattan-qq-plot"),
    ]
    if lead_variants is not None and len(lead_variants) > 0:
        toc_entries.append(("Lead Variants", "lead-variants"))
    if regional_plots:
        toc_entries.append(("Regional Plots", "regional-plots"))
    if summary_dict:
        toc_entries.extend([
            ("Summary Statistics", "summary-statistics"),
            ("Overview", "summary-overview"),
            ("Chromosome Distribution", "summary-chromosome-distribution"),
            ("Missing Values", "summary-missing-values"),
            ("Minor Allele Frequency (MAF) Distribution", "summary-maf-distribution"),
            ("P-value Statistics", "summary-pvalue-statistics"),
            ("Variant Status Summary", "summary-variant-status"),
            ("Variant Metadata", "summary-variant-metadata"),
        ])
    if log_text:
        toc_entries.append(("Processing Log", "processing-log"))
    toc_entries.append(("Citation", "citation"))

    toc_items_html = "\n".join(
        [f'                <li><a href="#{anchor}">{label}</a></li>' for label, anchor in toc_entries]
    )
    html_parts.append(f"""
        <div class="toc">
            <h2 id="toc">Table of Contents</h2>
            <ul>
{toc_items_html}
            </ul>
        </div>
    """)
    
    # Summary section
    html_parts.append("""
        <div class="section">
            <h2 id="summary">Summary</h2>
            <div class="summary">
    """)
    
    # Add basic statistics
    if n_variants is not None:
        html_parts.append(f'<div class="summary-item"><strong>Total Variants:</strong> {n_variants:,}</div>')
    
    if lead_variants is not None and len(lead_variants) > 0:
        html_parts.append(f'<div class="summary-item"><strong>Lead Variants:</strong> {len(lead_variants)}</div>')
        if "P" in lead_variants.columns:
            min_p = lead_variants["P"].min()
            html_parts.append(f'<div class="summary-item"><strong>Minimum P-value:</strong> {min_p:.2e}</div>')
    else:
        html_parts.append('<div class="summary-item"><strong>Lead Variants:</strong> 0</div>')
    
    # Add processing steps
    if processing_steps:
        html_parts.append(f'<div class="summary-item"><strong>Processing Steps:</strong> {", ".join(processing_steps)}</div>')
    
    # Add harmonization info
    if harmonization_performed:
        html_parts.append('<div class="summary-item"><strong>Harmonization:</strong> Performed</div>')
    
    # Add output files
    if output_files:
        html_parts.append(f'<div class="summary-item"><strong>Output Files:</strong> {", ".join(output_files)}</div>')
    
    html_parts.append("""
            </div>
        </div>
    """)
    
    # MQQ Plot section
    if mqq_plot_path and mqq_plot_path.exists():
        html_parts.append("""
        <div class="section">
            <h2 id="manhattan-qq-plot">Manhattan-QQ Plot</h2>
            <div class="plot-container">
        """)
        
        # Use relative path for images (weasyprint can resolve relative paths via base_url)
        img_path = os.path.relpath(mqq_plot_path, output_dir)
        html_parts.append(f'<img src="{img_path}" alt="MQQ Plot">')
        
        html_parts.append("""
            </div>
        </div>
        """)
    
    # Lead Variants Table
    if lead_variants is not None and len(lead_variants) > 0:
        html_parts.append("""
        <div class="section">
            <h2 id="lead-variants">Lead Variants</h2>
            <table>
        """)
        
        # Table header
        columns_to_show = ["SNPID", "CHR", "POS", "EA", "NEA", "P", "MLOG10P", "BETA", "SE"]
        available_columns = [col for col in columns_to_show if col in lead_variants.columns]
        
        if not available_columns:
            # Fallback to all columns
            available_columns = lead_variants.columns.tolist()[:10]  # Limit to first 10 columns
        
        html_parts.append("<thead><tr>")
        for col in available_columns:
            html_parts.append(f"<th>{col}</th>")
        html_parts.append("</tr></thead><tbody>")
        
        # Table rows
        for idx, row in lead_variants.iterrows():
            html_parts.append("<tr>")
            for col in available_columns:
                value = row.get(col, "")
                if pd.isna(value):
                    value = ""
                elif isinstance(value, float):
                    if col in ["P"]:
                        value = f"{value:.2e}"
                    elif col in ["MLOG10P", "BETA", "SE"]:
                        value = f"{value:.4f}"
                    else:
                        value = f"{value:.4f}"
                else:
                    value = str(value)
                html_parts.append(f"<td>{value}</td>")
            html_parts.append("</tr>")
        
        html_parts.append("</tbody></table></div>")
    
    # Regional Plots section
    if regional_plots:
        html_parts.append("""
        <div class="section">
            <h2 id="regional-plots">Regional Plots</h2>
        """)
        
        for i, plot_info in enumerate(regional_plots, 1):
            html_parts.append(f"""
            <div class="variant-info">
                <h3>Locus {i}: {plot_info['variant_id']}</h3>
                <p><strong>Location:</strong> chr{plot_info['chrom']}:{plot_info['pos']:,}</p>
            """)
            
            if plot_info.get('p') is not None:
                html_parts.append(f"<p><strong>P-value:</strong> {plot_info['p']:.2e}</p>")
            if plot_info.get('mlog10p') is not None:
                html_parts.append(f"<p><strong>-log10(P):</strong> {plot_info['mlog10p']:.4f}</p>")
            if plot_info.get('beta') is not None:
                html_parts.append(f"<p><strong>BETA:</strong> {plot_info['beta']:.4f}</p>")
            if plot_info.get('se') is not None:
                html_parts.append(f"<p><strong>SE:</strong> {plot_info['se']:.4f}</p>")
            
            if plot_info['plot_path'].exists():
                # Use relative path for images (weasyprint can resolve relative paths via base_url)
                img_path = os.path.relpath(plot_info['plot_path'], output_dir)
                html_parts.append(f"""
                <div class="plot-container">
                    <img src="{img_path}" alt="Regional Plot for {plot_info['variant_id']}">
                </div>
                """)
            
            html_parts.append("</div>")
        
        html_parts.append("</div>")
    
    # Summary Statistics section
    if summary_dict:
        html_parts.append("""
        <div class="section">
            <h2 id="summary-statistics">Summary Statistics</h2>
        """)
        
        # Overview
        if "overview" in summary_dict or "META" in summary_dict:
            overview = summary_dict.get("overview", summary_dict.get("META", {}))
            html_parts.append("""
            <div class="summary-category">
                <h3 id="summary-overview">Overview</h3>
                <table>
                    <thead><tr><th>Metric</th><th>Value</th></tr></thead>
                    <tbody>
            """)
            for key, value in overview.items():
                html_parts.append(f"<tr><td><strong>{key}</strong></td><td>{value}</td></tr>")
            html_parts.append("</tbody></table></div>")
        
        # Chromosomes
        if "chromosomes" in summary_dict or "CHR" in summary_dict:
            chr_info = summary_dict.get("chromosomes", summary_dict.get("CHR", {}))
            html_parts.append("""
            <div class="summary-category">
                <h3 id="summary-chromosome-distribution">Chromosome Distribution</h3>
                <table>
                    <thead><tr><th>Chromosome</th><th>Count</th></tr></thead>
                    <tbody>
            """)
            for key, value in chr_info.items():
                if key.startswith("chr") or key == "Chromosomes_numbers":
                    html_parts.append(f"<tr><td><strong>{key}</strong></td><td>{value}</td></tr>")
            html_parts.append("</tbody></table></div>")
        
        # Missing values
        if "missing_values" in summary_dict or "MISSING" in summary_dict:
            missing_info = summary_dict.get("missing_values", summary_dict.get("MISSING", {}))
            if missing_info and missing_info.get("Missing_total", 0) > 0:
                html_parts.append("""
                <div class="summary-category">
                    <h3 id="summary-missing-values">Missing Values</h3>
                    <table>
                        <thead><tr><th>Column</th><th>Missing Count</th></tr></thead>
                        <tbody>
                """)
                for key, value in missing_info.items():
                    if key.startswith("Missing_"):
                        col_name = key.replace("Missing_", "")
                        html_parts.append(f"<tr><td><strong>{col_name}</strong></td><td>{value:,}</td></tr>")
                html_parts.append("</tbody></table></div>")
        
        # MAF distribution
        if "MAF" in summary_dict:
            maf_info = summary_dict["MAF"]
            html_parts.append("""
            <div class="summary-category">
                <h3 id="summary-maf-distribution">Minor Allele Frequency (MAF) Distribution</h3>
                <table>
                    <thead><tr><th>Category</th><th>Count</th></tr></thead>
                    <tbody>
            """)
            for key, value in maf_info.items():
                html_parts.append(f"<tr><td><strong>{key}</strong></td><td>{value:,}</td></tr>")
            html_parts.append("</tbody></table></div>")
        
        # P-value statistics
        if "p_values" in summary_dict or "P" in summary_dict:
            p_info = summary_dict.get("p_values", summary_dict.get("P", {}))
            html_parts.append("""
            <div class="summary-category">
                <h3 id="summary-pvalue-statistics">P-value Statistics</h3>
                <table>
                    <thead><tr><th>Metric</th><th>Value</th></tr></thead>
                    <tbody>
            """)
            for key, value in p_info.items():
                if isinstance(value, float):
                    if "Minimum" in key:
                        html_parts.append(f"<tr><td><strong>{key}</strong></td><td>{value:.2e}</td></tr>")
                    else:
                        html_parts.append(f"<tr><td><strong>{key}</strong></td><td>{value:,}</td></tr>")
                else:
                    html_parts.append(f"<tr><td><strong>{key}</strong></td><td>{value}</td></tr>")
            html_parts.append("</tbody></table></div>")
        
        # Variant status
        if "variant_status" in summary_dict:
            status_info = summary_dict["variant_status"]
            html_parts.append("""
            <div class="summary-category">
                <h3 id="summary-variant-status">Variant Status Summary</h3>
                <table>
                    <thead><tr><th>Status Code</th><th>Description</th><th>Count</th></tr></thead>
                    <tbody>
            """)
            for key, value in status_info.items():
                if isinstance(value, dict):
                    desc = value.get("explanation", value.get("description", ""))
                    count = value.get("count", 0)
                    html_parts.append(f"<tr><td><strong>{key}</strong></td><td>{desc}</td><td>{count:,}</td></tr>")
            html_parts.append("</tbody></table></div>")
        
        # Variants metadata
        if "variants" in summary_dict:
            variants_info = summary_dict["variants"]
            html_parts.append("""
            <div class="summary-category">
                <h3 id="summary-variant-metadata">Variant Metadata</h3>
                <table>
                    <thead><tr><th>Metric</th><th>Value</th></tr></thead>
                    <tbody>
            """)
            for key, value in variants_info.items():
                if isinstance(value, float):
                    if "P" in key:
                        html_parts.append(f"<tr><td><strong>{key}</strong></td><td>{value:.2e}</td></tr>")
                    else:
                        html_parts.append(f"<tr><td><strong>{key}</strong></td><td>{value:.6f}</td></tr>")
                else:
                    html_parts.append(f"<tr><td><strong>{key}</strong></td><td>{value:,}</td></tr>")
            html_parts.append("</tbody></table></div>")
        
        # Samples metadata
        if "samples" in summary_dict:
            samples_info = summary_dict["samples"]
            html_parts.append("""
            <div class="summary-category">
                <h3>Sample Metadata</h3>
                <table>
                    <thead><tr><th>Metric</th><th>Value</th></tr></thead>
                    <tbody>
            """)
            for key, value in samples_info.items():
                if isinstance(value, float):
                    html_parts.append(f"<tr><td><strong>{key}</strong></td><td>{value:,.0f}</td></tr>")
                else:
                    html_parts.append(f"<tr><td><strong>{key}</strong></td><td>{value:,}</td></tr>")
            html_parts.append("</tbody></table></div>")
        
        html_parts.append("</div>")
    
    # Log section
    if log_text:
        html_parts.append("""
        <div class="section">
            <h2 id="processing-log">Processing Log</h2>
            <div class="log-container">
        """)
        # Escape HTML special characters in log text
        import html as html_module
        escaped_log = html_module.escape(log_text)
        html_parts.append(escaped_log)
        html_parts.append("""
            </div>
        </div>
        """)

    # Citation section
    html_parts.append("""
        <div class="section">
            <h2 id="citation">Citation</h2>
            <div class="summary">
                Please cite GWASLab when using this report: He, Y. et al. GWASLab: a Python toolkit for genome-wide association study summary statistics analysis and visualization.
            </div>
        </div>
    """)
    
    # Footer
    html_parts.append("""
    </div>
</body>
</html>
    """)
    
    return "\n".join(html_parts)

