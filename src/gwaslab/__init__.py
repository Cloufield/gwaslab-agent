"""GWASLab: summary statistics handling for agents and humans.

Importing gwaslab enables pandas copy-on-write (``mode.copy_on_write``), the default from
pandas 3.0 and the one process-wide setting GWASLab changes (ARCHITECTURE.md §7.3).
"""
import pandas as _pd

_pd.set_option("mode.copy_on_write", True)

from gwaslab import io as io
from gwaslab import catalog as catalog
from gwaslab.phenotype import Phenotype, PhenotypeStudy
from gwaslab.sumstats.sumstats import Sumstats
from gwaslab.sumstats.multi import SumstatsMulti
from gwaslab.common.version import _show_version as show_version
from gwaslab.common.version import gwaslab_info

from gwaslab.sumstats.pickle import dump_pickle
from gwaslab.sumstats.pickle import load_pickle
from gwaslab.sumstats.sumstats import load_gsf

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
from gwaslab.io.formatbook import get_format_dict
from gwaslab.io.formatbook import get_formats_list
from gwaslab.reference.download import list_formats_with_descriptions
from gwaslab.reference.download import remove_file
from gwaslab.reference.download import update_record
from gwaslab.reference.download import filter_downloaded_registry
from gwaslab.reference.download import infer_registry_kind
from gwaslab.reference.download import check_and_download
from gwaslab.common.settings import options
from gwaslab.common.settings import ensure_user_layout
from gwaslab.common.log import Log
from gwaslab.sumstats.report import generate_qc_report

from gwaslab.api.io import read_prs
from gwaslab.api.io import load
from gwaslab.api.io import load_multi
from gwaslab.api.io import validate_ssf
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
from gwaslab.api.reference import download_pgs, download_datasets
from gwaslab.api.config import set_default_directory
from gwaslab.api.config import get_default_directory
from gwaslab.api.ops import get_power
from gwaslab.api.ops import get_beta
from gwaslab.api.ops import h2_obs_to_liab
from gwaslab.api.ops import h2_se_to_p
from gwaslab.api.ops import simulate_sumstats_region
from gwaslab.api.ops import simulate_sumstats_global
from gwaslab.api.phenotype import (
    assemble_phenotype, phenotype_pca, plot_ancestry_pcs, plot_covariates, plot_phenotype_pcs, prepare_gwas, summarize_phenotypes,
)
from gwaslab.api.analysis import evaluate_prs
from gwaslab.api.analysis import gwascatalog_trait
from gwaslab.api.analysis import process_vcf_to_hfd5, score_pgs
from gwaslab.api.viz import plot_prs_comparison, plot_prs_distribution, plot_prs_quantiles, plot_prs_roc
from gwaslab.api.viz import plot_forest
from gwaslab.api.viz import plot_power
from gwaslab.api.viz import plot_power_x
from gwaslab.api.viz import plot_rg
from gwaslab.api.viz import plot_sankey
from gwaslab.api.viz import plot_scatter

__version__ = gwaslab_info()["version"]

# Names resolved on first access so ``import gwaslab`` does not load implementation
# packages (gwaslab.analysis*, gwaslab.viz*; ARCHITECTURE.md §7.2).
_LAZY = {
    "run_susie_rss": ("gwaslab.analysis.r.susie", "_run_susie_rss"),
    "rank_based_int": ("gwaslab.qc.fill", "rank_based_int"),
}


def __getattr__(name):
    if name not in _LAZY:
        raise AttributeError(f"module 'gwaslab' has no attribute {name!r}")
    from importlib import import_module

    module, attr = _LAZY[name]
    value = getattr(import_module(module), attr)
    globals()[name] = value
    return value


def __dir__():
    return sorted(set(globals()) | set(_LAZY))


__all__ = [
    "__version__",
    "catalog",
    "io",
    "Log",
    "Phenotype",
    "PhenotypeStudy",
    "assemble_phenotype",
    "phenotype_pca",
    "plot_ancestry_pcs",
    "plot_phenotype_pcs",
    "plot_covariates",
    "prepare_gwas",
    "summarize_phenotypes",
    "Sumstats",
    "SumstatsMulti",
    "add_local_data",
    "check_and_download",
    "check_available_ref",
    "check_downloaded_ref",
    "check_format",
    "download_ref",
    "download_sumstats",
    "download_pgs",
    "download_datasets",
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
    "plot_scatter",
    "plot_track",
    "process_vcf_to_hfd5",
    "rank_based_int",
    "remove_file",
    "remove_local_record",
    "run_susie_rss",
    "evaluate_prs",
    "read_prs",
    "plot_prs_comparison",
    "plot_prs_distribution",
    "plot_prs_quantiles",
    "plot_prs_roc",
    "score_pgs",
    "scan_downloaded_files",
    "set_default_directory",
    "show_version",
    "simulate_sumstats_global",
    "simulate_sumstats_region",
    "update_available_ref",
    "update_formatbook",
    "update_record",
    "validate_ssf",
]

