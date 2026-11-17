"""GWASLab: summary statistics handling for agents and humans.

Importing gwaslab enables pandas copy-on-write (``mode.copy_on_write``), the default from
pandas 3.0 and the one process-wide setting GWASLab changes (ARCHITECTURE.md §7.3).
"""
from typing import Any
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

from gwaslab.api.viz import plot_ld_block
from gwaslab.api.viz import plot_track
from gwaslab.api.viz import plot_arc
from gwaslab.api.viz import plot_panels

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
from gwaslab.api.viz import plot_rg
from gwaslab.api.viz import plot_sankey

__version__ = gwaslab_info()["version"]


def load_pickle(path: str) -> Any:
    return _load_pickle(path)


load_pickle.__doc__ = _load_pickle.__doc__


def run_susie_rss(*args: Any, **kwargs: Any) -> Any:
    return _run_susie_rss_impl(*args, **kwargs)


run_susie_rss.__doc__ = _run_susie_rss_impl.__doc__


__all__ = [
    "__version__",
    "Log",
    "Sumstats",
    "SumstatsMulti",
    "add_local_data",
    "check_and_download",
    "check_available_ref",
    "check_downloaded_ref",
    "check_format",
    "download_ref",
    "download_sumstats",
    "dump_pickle",
    "ensure_user_layout",
    "filter_downloaded_registry",
    "generate_qc_report",
    "get_NC_to_chr",
    "get_NC_to_number",
    "get_beta",
    "get_chr_list",
    "get_chr_to_NC",
    "get_chr_to_number",
    "get_default_directory",
    "get_format_dict",
    "get_formats_list",
    "get_high_ld",
    "get_number_to_NC",
    "get_number_to_chr",
    "get_path",
    "get_power",
    "gwascatalog_trait",
    "gwaslab_info",
    "h2_obs_to_liab",
    "h2_se_to_p",
    "infer_registry_kind",
    "list_formats",
    "list_formats_with_descriptions",
    "load",
    "load_gsf",
    "load_multi",
    "load_pickle",
    "options",
    "plot_arc",
    "plot_forest",
    "plot_ld_block",
    "plot_panels",
    "plot_power",
    "plot_power_x",
    "plot_rg",
    "plot_sankey",
    "plot_track",
    "process_vcf_to_hfd5",
    "rank_based_int",
    "read_bed",
    "read_bedpe",
    "read_bgen_sample",
    "read_bigbed",
    "read_bigwig",
    "read_bigwig_intervals",
    "read_bigwig_stats",
    "read_bim",
    "read_fam",
    "read_greml",
    "read_gtf",
    "read_gtf_file",
    "read_ldsc",
    "read_popcorn",
    "read_psam",
    "read_pvar",
    "read_tabular",
    "remove_file",
    "remove_local_record",
    "researved_header",
    "run_susie_rss",
    "scan_downloaded_files",
    "set_default_directory",
    "show_version",
    "simulate_sumstats_global",
    "simulate_sumstats_region",
    "update_available_ref",
    "update_formatbook",
    "update_record",
]

