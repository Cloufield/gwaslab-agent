"""L4 QC report: runs the report steps on a ``Sumstats`` object.

Basic QC, harmonization, lead variants, plots and output run here through the object's
ops; ``gwaslab_agent.viz.report.report.write_qc_report`` (L3) only writes the HTML/PDF.
"""

from __future__ import annotations

from gwaslab_agent.io.formats.tabular import write_delimited

from pathlib import Path
from typing import TYPE_CHECKING, Any, Dict, List, Optional, Tuple, Union

import pandas as pd

from gwaslab_agent.common.log import Log
from gwaslab_agent.ops.filter import _get_region_start_and_end
from gwaslab_agent.sumstats.report_checks import qc_checks, report_record, verdict
from gwaslab_agent.sumstats.viz_support import split_plot_kwargs


def _write_qc_report(**kwargs: Any) -> Any:
    """Write the HTML/PDF report; imports ``viz.report`` only when a report is written."""
    from gwaslab_agent.viz.report.report import write_qc_report

    return write_qc_report(**kwargs)


if TYPE_CHECKING:
    from gwaslab_agent.sumstats.sumstats import Sumstats

_PLOT_SAVE_KWARGS = {"dpi": 300, "bbox_inches": "tight", "facecolor": "white"}


def _with_verbose(method: Any, kwargs: Dict[str, Any], verbose: bool) -> Dict[str, Any]:
    """``kwargs`` with ``verbose`` set (unless given) when ``method`` takes it."""
    import inspect

    params = dict(kwargs)
    if "verbose" in inspect.signature(inspect.unwrap(method)).parameters:
        params.setdefault("verbose", verbose)
    return params


def _plot(method: Any, kwargs: Dict[str, Any], *, out: Path, **fixed: Any) -> None:
    """Call a plot op with keyword arguments, saving to ``out``.

    Keys that are not op parameters go to ``style_overrides``: v4 keyword arguments for
    ops still on the v4 plot code, dotted style keys (``"save.dpi"``) for rebuilt ops
    (§8 step 8b; those have no ``__style_replaced__``).
    """
    explicit, style = split_plot_kwargs(method, kwargs)
    explicit.update(fixed)
    if explicit.get("out") is None:
        explicit["out"] = out
    if hasattr(method, "__style_replaced__"):
        style.setdefault("save_kwargs", dict(_PLOT_SAVE_KWARGS))
    else:
        style.setdefault("save.dpi", _PLOT_SAVE_KWARGS["dpi"])
    method(style_overrides=style, **explicit)


def _plot_op(method: Any, kwargs: Dict[str, Any], *, out: Path) -> None:
    """Call a migrated (v5) plot op with its own parameters, saving to ``out``.

    Keys must be parameters of the op (style goes in ``style``/``style_overrides`` as
    dotted keys); unknown keys raise ``UsageError``.
    """
    import inspect

    from gwaslab_agent.common.errors import UsageError

    own = set(inspect.signature(inspect.unwrap(method)).parameters) - {"self"}
    unknown = sorted(set(kwargs) - own)
    if unknown:
        raise UsageError(f"{method.__name__} has no parameter(s) {', '.join(unknown)}; "
                         "visual settings go in style_overrides as dotted style keys")
    params = dict(kwargs)
    if params.get("out") is None:
        params["out"] = out
    method(**params)


def _write_report_json(path: Path, **record: Any) -> Path:
    """Write the report record (checks, verdict, counts, leads, files) as JSON; returns ``path``."""
    import json

    from gwaslab_agent.common.version import gwaslab_info

    files = {**record.pop("files"), "report_json": path}
    data = report_record(version=gwaslab_info()["version"], files=files, **record)
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    return path


def _regional_plots(sumstats: "Sumstats", lead_variants: pd.DataFrame, kwargs: Dict[str, Any], *,
                    plots_dir: Path, window_kb: int, log: Log,
                    verbose: bool) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """One regional plot per lead variant; returns the drawn plots and the failures."""
    regional_plots: List[Dict[str, Any]] = []
    regional_plot_errors: List[Dict[str, Any]] = []

    def failed(idx: Any, row: pd.Series, variant_id: Any, message: str) -> None:
        log.write(message, verbose=verbose)
        regional_plot_errors.append({"lead_index": idx, "variant_id": variant_id, "chrom": row.get("CHR", None),
                                     "pos": row.get("POS", None), "error_message": message})

    for idx, row in lead_variants.iterrows():
        chrom = row.get("CHR", None)
        pos = row.get("POS", None)
        try:
            if chrom is None or pd.isna(chrom) or pos is None or pd.isna(pos):
                failed(idx, row, row.get("SNPID", None), f"WARNING: Skipping lead variant {idx} - missing CHR or POS")
                continue
            region = _get_region_start_and_end(chrom, pos, window_kb=window_kb)
            region_plot_path = plots_dir / f"regional_plot_chr{chrom}_{pos}.png"
            _plot(sumstats.plot_region, kwargs, out=region_plot_path, region=f"{region[0]}:{region[1]}-{region[2]}")
            variant_id = row.get("SNPID", f"chr{chrom}:{pos}")
            if not region_plot_path.exists():
                failed(idx, row, variant_id, f"WARNING: Regional plot file not found at {region_plot_path}")
                continue
            regional_plots.append({
                "variant_id": variant_id,
                "chrom": chrom,
                "pos": pos,
                "p": row.get("P", None),
                "mlog10p": row.get("MLOG10P", None),
                "beta": row.get("BETA", None),
                "se": row.get("SE", None),
                "plot_path": region_plot_path,
                "region": region,
            })
            log.write(f"Created regional plot for {variant_id} (chr{chrom}:{pos})", verbose=verbose)
        except Exception as e:  # noqa: BLE001 — one failed locus does not stop the report
            failed(idx, row, row.get("SNPID", None), f"WARNING: Failed to create regional plot for variant {idx}: {e}")
    return regional_plots, regional_plot_errors


def generate_qc_report(
    sumstats: "Sumstats",
    output_path: Union[str, Path] = "gwas_qc_report.html",
    basic_check_kwargs: Optional[Dict[str, Any]] = None,
    harmonize_kwargs: Optional[Dict[str, Any]] = None,
    get_lead_kwargs: Optional[Dict[str, Any]] = None,
    mqq_plot_kwargs: Optional[Dict[str, Any]] = None,
    regional_plot_kwargs: Optional[Dict[str, Any]] = None,
    output_kwargs: Optional[Dict[str, Any]] = None,
    report_title: str = "GWAS Quality Control Report",
    verbose: bool = True,
) -> Dict[str, Path]:
    """Generate a QC report: basic QC, harmonization (optional), lead variants, MQQ plot,
    regional plots, output (optional) and the HTML/PDF report.

Parameters
----------
sumstats : Sumstats
    Sumstats object to analyze (modified by basic QC and harmonization).
output_path : str or Path, default "gwas_qc_report.html"
    Path to save the report (HTML or PDF when ``weasyprint`` is installed).
basic_check_kwargs : dict, optional
    Keyword arguments passed to ``basic_check()``.
harmonize_kwargs : dict, optional
    Keyword arguments passed to ``harmonize()``. When provided, harmonization runs after basic QC.
get_lead_kwargs : dict, optional
    Keyword arguments passed to ``get_lead()``.
mqq_plot_kwargs : dict, optional
    Parameters of ``plot_mqq`` (``sig_level``, ``anno``, ``style``, ``style_overrides``
    with dotted style keys, ...).
regional_plot_kwargs : dict, optional
    Keyword arguments for ``plot_region()`` (``ld_vcf``, ``gtf``, ``build``, ...; ``region``
    is set per lead variant); dotted style keys go to its
    ``style_overrides``.
output_kwargs : dict, optional
    Keyword arguments for ``save()`` (must include ``out``; ``fmt`` defaults to ``"gwaslab"``).
report_title : str, default "GWAS Quality Control Report"
    Title shown in the HTML report.
verbose : bool, default True
    Print progress messages; also passed to every step unless its kwargs set ``verbose``.

Returns
-------
dict of str to Path
    ``report`` (the written report), ``report_json`` (the checks, verdict, counts and lead
    variants as JSON, next to the report), ``plots`` (plot directory) and, when written,
    ``regional_plot_errors`` and ``sumstats``.

Examples
--------
    >>> import gwaslab_agent as gl
    >>> mysumstats = gl.Sumstats("sumstats.txt.gz")
    >>> files = gl.generate_qc_report(
    ...     mysumstats,
    ...     output_path="my_report.html",
    ...     get_lead_kwargs={"sig_level": 5e-8, "window_kb": 500}
    ... )
"""
    log = Log()
    with log.muted_if(not verbose):
        basic_check_kwargs = _with_verbose(sumstats.basic_check, basic_check_kwargs or {}, verbose)
        harmonize_kwargs = None if harmonize_kwargs is None else _with_verbose(sumstats.harmonize, harmonize_kwargs, verbose)
        get_lead_kwargs = _with_verbose(sumstats.get_lead, get_lead_kwargs or {}, verbose)
        mqq_plot_kwargs = _with_verbose(sumstats.plot_mqq, mqq_plot_kwargs or {}, verbose)
        regional_plot_kwargs = _with_verbose(sumstats.plot_region, regional_plot_kwargs or {}, verbose)

        output_path_obj = Path(output_path)
        output_dir = output_path_obj.parent
        output_dir.mkdir(parents=True, exist_ok=True)
        plots_dir = output_dir / f"{output_path_obj.stem}_plots"
        plots_dir.mkdir(exist_ok=True)
        files: Dict[str, Path] = {"plots": plots_dir}

        log.write("=" * 80, verbose=verbose)
        log.write(f"Generating QC Report: {report_title}", verbose=verbose)
        log.write("=" * 80, verbose=verbose)

        processing_steps, output_files = [], []  # type: List[str], List[str]

        # Step 1: Basic QC
        step_num = 1
        total_steps = 4 + (1 if harmonize_kwargs is not None else 0) + (1 if output_kwargs is not None else 0)
        log.write(f"\n[Step {step_num}/{total_steps}] Running basic QC...", verbose=verbose)
        n_before = len(sumstats.data)
        sumstats.basic_check(**basic_check_kwargs)
        log.write("Basic QC completed.", verbose=verbose)
        processing_steps.append("Basic QC")
        step_num += 1

        # Step 2: Harmonization (optional)
        harmonization_performed = False
        if harmonize_kwargs is not None:
            log.write(f"\n[Step {step_num}/{total_steps}] Running harmonization...", verbose=verbose)
            harmonize_kwargs.setdefault("basic_check", False)
            sumstats.harmonize(**harmonize_kwargs)
            log.write("Harmonization completed.", verbose=verbose)
            processing_steps.append("Harmonization")
            harmonization_performed = True
            step_num += 1

        # Step 3: Lead variants
        log.write(f"\n[Step {step_num}/{total_steps}] Extracting lead variants...", verbose=verbose)
        lead_variants = sumstats.get_lead(**get_lead_kwargs)
        if lead_variants is None or len(lead_variants) == 0:
            log.write("WARNING: No lead variants found. Report will contain only MQQ plot.", verbose=verbose)
            lead_variants = pd.DataFrame()
        else:
            log.write(f"Found {len(lead_variants)} lead variant(s).", verbose=verbose)

        # Step 4: MQQ plot
        step_num += 1
        log.write(f"\n[Step {step_num}/{total_steps}] Creating MQQ plot...", verbose=verbose)
        mqq_plot_path: Optional[Path] = plots_dir / "mqq_plot.png"
        try:
            _plot_op(sumstats.plot_mqq, mqq_plot_kwargs, out=mqq_plot_path)
            if mqq_plot_path.exists():
                log.write(f"MQQ plot saved to {mqq_plot_path}", verbose=verbose)
            else:
                log.write(f"WARNING: MQQ plot file not found at {mqq_plot_path}", verbose=verbose)
                mqq_plot_path = None
        except Exception as e:  # noqa: BLE001 — a failed plot leaves the rest of the report
            log.write(f"WARNING: Failed to create MQQ plot: {e}", verbose=verbose)
            mqq_plot_path = None

        # Step 5: Regional plots per lead variant (plot_region draws MLOG10P)
        step_num += 1
        if "MLOG10P" not in sumstats.data.columns and "P" in sumstats.data.columns:
            sumstats.fill_data(cols=["MLOG10P"], verbose=verbose)
        log.write(f"\n[Step {step_num}/{total_steps}] Creating regional plots for lead variants...", verbose=verbose)
        regional_plots, regional_plot_errors = _regional_plots(
            sumstats, lead_variants, regional_plot_kwargs, plots_dir=plots_dir,
            window_kb=get_lead_kwargs.get("window_kb", 500), log=log, verbose=verbose)
        log.write(f"\nCreated {len(regional_plots)} regional plot(s).", verbose=verbose)
        if regional_plot_errors:
            regional_error_path = output_dir / f"{output_path_obj.stem}_regional_plot_errors.tsv"
            write_delimited(pd.DataFrame(regional_plot_errors), regional_error_path, sep="\t", index=False)
            files["regional_plot_errors"] = regional_error_path
            log.write(
                f"Regional plot error report saved to: {regional_error_path} ({len(regional_plot_errors)} error(s))",
                verbose=verbose,
            )

        # Step 6: Summary
        log.write("\nGenerating summary statistics...", verbose=verbose)
        summary_dict = sumstats.summary()
        log.write("Summary generated.", verbose=verbose)

        # Step 7: Output sumstats (optional)
        if output_kwargs is not None:
            step_num += 1
            log.write(f"\n[Step {step_num}/{total_steps}] Outputting sumstats...", verbose=verbose)
            if "out" not in output_kwargs:
                log.write("WARNING: output_kwargs must include 'out' key. Skipping output.", verbose=verbose)
            else:
                save_kwargs = _with_verbose(sumstats.save, {"fmt": "gwaslab", **output_kwargs}, verbose)
                output_path_sumstats = sumstats.save(**save_kwargs)["sumstats"]
                log.write(f"Sumstats saved to: {output_path_sumstats}", verbose=verbose)
                processing_steps.append("Output")
                output_files.append(str(output_path_sumstats))
                files["sumstats"] = output_path_sumstats

        checks = qc_checks(sumstats.data, sumstats.meta, n_before=n_before, n_leads=len(lead_variants),
                           n_regional_failed=len(regional_plot_errors))
        generated = pd.Timestamp.now().strftime("%Y-%m-%d %H:%M:%S")
        files["report"] = _write_qc_report(
            output_path=output_path_obj,
            checks=checks,
            verdict=verdict(checks),
            n_variants_before=n_before,
            generated=generated,
            n_variants=len(sumstats.data),
            lead_variants=lead_variants,
            mqq_plot_path=mqq_plot_path,
            regional_plots=regional_plots,
            report_title=report_title,
            plots_dir=plots_dir,
            processing_steps=processing_steps,
            harmonization_performed=harmonization_performed,
            output_files=output_files,
            summary_dict=summary_dict,
            log_text=getattr(sumstats.log, "log_text", ""),
            log=log,
        )
        files["report_json"] = _write_report_json(
            output_path_obj.with_suffix(".json"), title=report_title, generated=generated, checks=checks,
            n_before=n_before, n_after=len(sumstats.data), lead_variants=lead_variants,
            steps=processing_steps, harmonized=harmonization_performed, files=files)
        log.write(f"QC checks: {verdict(checks)}; record saved to {files['report_json']}", verbose=verbose)
        return files
