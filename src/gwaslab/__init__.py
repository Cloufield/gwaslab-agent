"""GWASLab: summary statistics handling for agents and humans.

Importing gwaslab enables pandas copy-on-write (``mode.copy_on_write``), the default from
pandas 3.0 and the one process-wide setting GWASLab changes (ARCHITECTURE.md §7.3).
"""
from typing import TYPE_CHECKING, Optional, Dict, Any, Union, List
import pandas as pd

pd.set_option("mode.copy_on_write", True)

from gwaslab.sumstats.sumstats import Sumstats
from gwaslab.sumstats.multi import SumstatsMulti
from gwaslab.common.version import _show_version as show_version
from gwaslab.common.version import gwaslab_info

from gwaslab.analysis.r.susie import _run_susie_rss as _run_susie_rss_impl
from gwaslab.qc.fill import rank_based_int

from gwaslab.sumstats.pickle import dump_pickle
from gwaslab.sumstats.pickle import load_pickle as _load_pickle
from gwaslab.sumstats.sumstats import load_gsf
from gwaslab.reference.tabular import _read_tabular as read_tabular
from gwaslab.reference.tabular import read_bim
from gwaslab.reference.tabular import read_fam
from gwaslab.reference.tabular import read_psam
from gwaslab.reference.tabular import read_pvar
from gwaslab.reference.tabular import read_bgen_sample
from gwaslab.io.formats.gtf import read_gtf_file
from gwaslab.io.formats.bigwig_bigbed import read_bigwig
from gwaslab.io.formats.bigwig_bigbed import read_bigwig_intervals
from gwaslab.io.formats.bigwig_bigbed import read_bigwig_stats
from gwaslab.io.formats.bigwig_bigbed import read_bigbed

from gwaslab.viz.plots.lead_overlap import plot_lead_overlap as _plot_lead_overlap
from gwaslab.viz.plots.rg_heatmap import plot_rg as _plot_rg
from gwaslab.viz.plots.stacked_regional import plot_stacked_mqq as _plot_stacked_mqq
from gwaslab.viz.plots.scatter_with_reg import scatter as _scatter
from gwaslab.api.viz import plot_ld_block_with_log as _plot_ld_block
from gwaslab.viz.plots.track import plot_track
from gwaslab.viz.plots.arc import plot_arc
from gwaslab.viz.components.panel import Panel
from gwaslab.viz.plots.stacked_panel import plot_panels as _plot_panels
from gwaslab.api.viz import plot_sankey_with_log as _plot_sankey

from gwaslab.schema.chromosomes import get_NC_to_chr
from gwaslab.schema.chromosomes import get_NC_to_number
from gwaslab.schema.chromosomes import get_chr_to_NC
from gwaslab.schema.chromosomes import get_number_to_NC
from gwaslab.schema.chromosomes import get_chr_list
from gwaslab.schema.chromosomes import get_number_to_chr
from gwaslab.schema.chromosomes import get_chr_to_number
from gwaslab.reference.common_data import get_high_ld
from gwaslab.reference.common_data import get_format_dict
from gwaslab.reference.common_data import get_formats_list
from gwaslab.reference.download import list_formats_with_descriptions
from gwaslab.reference.download import remove_file
from gwaslab.reference.download import update_record
from gwaslab.reference.download import filter_downloaded_registry
from gwaslab.reference.download import infer_registry_kind
from gwaslab.reference.download import check_and_download
from gwaslab.common.settings import options
from gwaslab.common.settings import ensure_user_layout
from gwaslab.schema.reserved_headers import researved_header
from gwaslab.common.log import Log
from gwaslab.viz.components.params import VizParamsManager, load_viz_config
from gwaslab.sumstats.report import generate_qc_report

from gwaslab.api.io import load
from gwaslab.api.io import load_multi
from gwaslab.api.io import read_ldsc
from gwaslab.api.io import read_popcorn
from gwaslab.api.io import read_greml
from gwaslab.api.io import read_gtf
from gwaslab.api.io import read_bed
from gwaslab.api.io import read_bedpe
from gwaslab.api.reference import download_ref
from gwaslab.api.reference import check_available_ref
from gwaslab.api.reference import check_downloaded_ref
from gwaslab.api.reference import update_available_ref
from gwaslab.api.reference import update_formatbook
from gwaslab.api.reference import list_formats
from gwaslab.api.reference import check_format
from gwaslab.api.reference import get_path
from gwaslab.api.reference import add_local_data
from gwaslab.api.reference import remove_local_record
from gwaslab.api.reference import scan_downloaded_files
from gwaslab.api.reference import download_sumstats
from gwaslab.api.config import set_default_directory
from gwaslab.api.config import get_default_directory
from gwaslab.api.ops import get_power
from gwaslab.api.ops import get_beta
from gwaslab.api.ops import h2_obs_to_liab
from gwaslab.api.ops import h2_se_to_p
from gwaslab.api.ops import simulate_sumstats_region
from gwaslab.api.ops import simulate_sumstats_global
from gwaslab.api.analysis import gwascatalog_trait
from gwaslab.api.analysis import process_vcf_to_hfd5
from gwaslab.api.viz import plot_forest
from gwaslab.api.viz import plot_power
from gwaslab.api.viz import plot_power_x

__version__ = gwaslab_info()["version"]


_viz_params = VizParamsManager()
load_viz_config(_viz_params)


def load_pickle(path: str) -> Any:
    return _load_pickle(path)


load_pickle.__doc__ = _load_pickle.__doc__


def run_susie_rss(*args: Any, **kwargs: Any) -> Any:
    return _run_susie_rss_impl(*args, **kwargs)


run_susie_rss.__doc__ = _run_susie_rss_impl.__doc__


def _dedup_titles(names: list) -> list:
    seen, out = set(), []
    for i, n in enumerate(names):
        label = n if n not in seen else "{}_{}".format(n, i + 1)
        seen.add(label)
        out.append(label)
    return out


def plot_lead_overlap(objects: Any, **kwargs: Any) -> Any:
    params = _viz_params.merge("plot_lead_overlap", kwargs)
    params = _viz_params.filter(_plot_lead_overlap, params, key="plot_lead_overlap", log=Log(), verbose=params.get("verbose", True))
    objects = list(objects)
    if params.get("build") is None:  # per-study build from each Sumstats (the plot takes DataFrames)
        params["build"] = [str(getattr(o, "_build", None) or getattr(o, "build", None) or "19") for o in objects]
    if params.get("titles") is None and all(isinstance(o, Sumstats) for o in objects):
        names = [o.meta.get("gwaslab", {}).get("study_name") or "Sumstats_{}".format(i + 1)
                 for i, o in enumerate(objects)]
        params["titles"] = _dedup_titles([str(n) for n in names])
    frames = [o.data if isinstance(o, Sumstats) else o for o in objects]
    return _plot_lead_overlap(objects=frames, **params)

def plot_rg(ldscrg: Union[str, pd.DataFrame], **kwargs: Any) -> Any:
    params = _viz_params.merge("plot_rg", kwargs)
    params = _viz_params.filter(_plot_rg, params, key="plot_rg", log=Log(), verbose=params.get("verbose", True))
    return _plot_rg(ldscrg, **params)

def plot_stacked_mqq(objects: Any, **kwargs: Any) -> Any:
    mode = kwargs.get("mode", "r")
    reg_mode = mode if mode in ("r", "m", "mqq") else None
    params = _viz_params.merge("plot_stacked_mqq", kwargs, mode=reg_mode)
    params = _viz_params.filter(
        _plot_stacked_mqq,
        params,
        key="plot_stacked_mqq",
        mode=reg_mode,
        log=Log(),
        verbose=params.get("verbose", True),
    )
    frames = [o.data if isinstance(o, Sumstats) else o for o in objects]
    return _plot_stacked_mqq(frames, **params)

def scatter(df: Union[pd.DataFrame, Sumstats], x: str, y: str, **kwargs: Any) -> Any:
    params = _viz_params.merge("plot_scatter", kwargs)
    params = _viz_params.filter(_scatter, params, key="plot_scatter", log=Log(), verbose=params.get("verbose", True))
    return _scatter(df=df, x=x, y=y, **params)

def plot_ld_block(**kwargs: Any) -> Any:
    params = _viz_params.merge("plot_ld_block", kwargs)
    params = _viz_params.filter(_plot_ld_block, params, key="plot_ld_block", log=Log(), verbose=params.get("verbose", True))
    return _plot_ld_block(**params)

def plot_panels(panels: Any, **kwargs: Any) -> Any:
    params = _viz_params.merge("plot_panels", kwargs)
    params = _viz_params.filter(_plot_panels, params, key="plot_panels", log=Log(), verbose=params.get("verbose", True))
    return _plot_panels(panels, **params)

def plot_sankey(data: Union[pd.DataFrame, Sumstats], **kwargs: Any) -> Any:
    if "columns" not in kwargs:
        raise TypeError("plot_sankey() missing required argument: columns")
    columns = kwargs.pop("columns")
    params = _viz_params.merge("plot_sankey", kwargs)
    params = _viz_params.filter(_plot_sankey, params, key="plot_sankey", log=Log(), verbose=params.get("verbose", True))
    return _plot_sankey(data, columns, **params)


from gwaslab.viz.components.doc import build_gl_viz_docstring

_GL_VIZ_DOCS = (
    ("plot_lead_overlap", _plot_lead_overlap, None, "Venn/UpSet overlap of lead loci across studies.", (
        ("objects", "list", "Sumstats objects or lead-variant tables to compare."),
    )),
    ("plot_rg", _plot_rg, None, "Genetic correlation heatmap from LDSC results.", (
        ("ldscrg", "str or pandas.DataFrame", "LDSC genetic-correlation log or parsed results table."),
    )),
    ("plot_stacked_mqq", _plot_stacked_mqq, None, "Stacked Manhattan/QQ/regional panels from multiple Sumstats objects.", (
        ("objects", "list", "Sumstats objects to stack in one figure."),
    )),
    ("plot_panels", _plot_panels, None, "Stack multi-panel figure from Panel objects.", (
        ("panels", "list", "Panel layout objects from :class:`gwaslab.Panel`."),
    )),
    ("plot_ld_block", _plot_ld_block, None, "LD block as a 45-degree rotated inverted triangle from LD matrix or VCF.", ()),
    ("plot_sankey", _plot_sankey, None, "Sankey / alluvial diagram from categorical sumstats columns.", (
        ("data", "pandas.DataFrame or Sumstats", "Input sumstats with categorical columns."),
        ("columns", "list of str", "Column names defining Sankey stages (required)."),
    )),
)
for _key, _impl, _mode, _summary, _pos in _GL_VIZ_DOCS:
    _fn = globals()[_key]
    _fn.__doc__ = build_gl_viz_docstring(_key, _impl, _mode, summary=_summary, positional_params=_pos or None)

scatter.__doc__ = build_gl_viz_docstring(
    "plot_scatter",
    _scatter,
    None,
    summary="Scatter plot comparing two columns from sumstats.",
    positional_params=(
        ("df", "pandas.DataFrame or Sumstats", "Input data."),
        ("x", "str", "Column name for the x-axis."),
        ("y", "str", "Column name for the y-axis."),
    ),
)

__all__ = [
    "__version__",
    "Log",
    "Panel",
    "Sumstats",
    "SumstatsMulti",
    "VizParamsManager",
    "add_local_data",
    "check_available_ref",
    "check_downloaded_ref",
    "check_format",
    "download_ref",
    "download_sumstats",
    "dump_pickle",
    "generate_qc_report",
    "get_beta",
    "get_chr_list",
    "get_high_ld",
    "get_path",
    "get_power",
    "gwascatalog_trait",
    "gwaslab_info",
    "h2_obs_to_liab",
    "h2_se_to_p",
    "list_formats",
    "list_formats_with_descriptions",
    "load",
    "load_gsf",
    "load_multi",
    "load_pickle",
    "load_viz_config",
    "options",
    "plot_arc",
    "plot_forest",
    "plot_ld_block",
    "plot_lead_overlap",
    "plot_panels",
    "plot_power",
    "plot_power_x",
    "plot_rg",
    "plot_sankey",
    "plot_stacked_mqq",
    "plot_track",
    "process_vcf_to_hfd5",
    "rank_based_int",
    "read_bed",
    "read_bedpe",
    "read_bigwig",
    "read_bim",
    "read_fam",
    "read_greml",
    "read_gtf",
    "read_ldsc",
    "read_popcorn",
    "read_psam",
    "read_pvar",
    "read_tabular",
    "researved_header",
    "run_susie_rss",
    "scan_downloaded_files",
    "scatter",
    "show_version",
    "simulate_sumstats_global",
    "simulate_sumstats_region",
    "update_formatbook",
]

