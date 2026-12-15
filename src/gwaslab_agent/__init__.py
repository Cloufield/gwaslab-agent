"""GWASLab: summary statistics handling for agents and humans.

Importing gwaslab enables pandas copy-on-write (``mode.copy_on_write``), the default from
pandas 3.0 and the one process-wide setting GWASLab changes (ARCHITECTURE.md §7.3).
"""
import pandas as _pd

_pd.set_option("mode.copy_on_write", True)

from gwaslab_agent import io as io
from gwaslab_agent import catalog as catalog
from gwaslab_agent.phenotype import Phenotype, PhenotypeStudy
from gwaslab_agent.sumstats.sumstats import Sumstats
from gwaslab_agent.sumstats.multi import SumstatsMulti
from gwaslab_agent.common.version import _show_version as show_version
from gwaslab_agent.common.version import gwaslab_info

from gwaslab_agent.sumstats.pickle import dump_pickle
from gwaslab_agent.sumstats.pickle import load_pickle
from gwaslab_agent.sumstats.sumstats import load_gsf

from gwaslab_agent.api.viz import plot_ld_block
from gwaslab_agent.api.viz import plot_track
from gwaslab_agent.api.viz import plot_arc
from gwaslab_agent.api.viz import plot_panels

from gwaslab_agent.schema.chromosomes import get_NC_to_chr
from gwaslab_agent.schema.chromosomes import get_NC_to_number
from gwaslab_agent.schema.chromosomes import get_chr_to_NC
from gwaslab_agent.schema.chromosomes import get_number_to_NC
from gwaslab_agent.schema.chromosomes import get_chr_list
from gwaslab_agent.schema.chromosomes import get_number_to_chr
from gwaslab_agent.schema.chromosomes import get_chr_to_number
from gwaslab_agent.reference.common_data import get_high_ld
from gwaslab_agent.io.formatbook import get_format_dict
from gwaslab_agent.io.formatbook import get_formats_list
from gwaslab_agent.reference.download import list_formats_with_descriptions
from gwaslab_agent.reference.download import remove_file
from gwaslab_agent.reference.download import update_record
from gwaslab_agent.reference.download import filter_downloaded_registry
from gwaslab_agent.reference.download import infer_registry_kind
from gwaslab_agent.reference.download import check_and_download
from gwaslab_agent.common.settings import options
from gwaslab_agent.common.settings import ensure_user_layout
from gwaslab_agent.common.log import Log
from gwaslab_agent.sumstats.report import generate_qc_report

from gwaslab_agent.api.io import read_prs
from gwaslab_agent.api.io import load
from gwaslab_agent.api.io import load_multi
from gwaslab_agent.api.io import validate_ssf
from gwaslab_agent.api.reference import download_ref
from gwaslab_agent.api.reference import check_available_ref
from gwaslab_agent.api.reference import check_downloaded_ref
from gwaslab_agent.api.reference import update_available_ref
from gwaslab_agent.api.reference import list_formats
from gwaslab_agent.api.reference import check_format
from gwaslab_agent.api.reference import get_path
from gwaslab_agent.api.reference import add_local_data
from gwaslab_agent.api.reference import remove_local_record
from gwaslab_agent.api.reference import scan_downloaded_files
from gwaslab_agent.api.reference import download_sumstats
from gwaslab_agent.api.reference import download_pgs, download_datasets
from gwaslab_agent.api.config import set_default_directory
from gwaslab_agent.api.config import get_default_directory
from gwaslab_agent.api.ops import get_power
from gwaslab_agent.api.ops import get_beta
from gwaslab_agent.api.ops import h2_obs_to_liab
from gwaslab_agent.api.ops import h2_se_to_p
from gwaslab_agent.api.ops import simulate_sumstats_region
from gwaslab_agent.api.ops import simulate_sumstats_global
from gwaslab_agent.api.phenotype import (
    assemble_phenotype, phenotype_pca, plot_ancestry_pcs, plot_covariates, plot_phenotype_pcs, prepare_gwas, summarize_phenotypes,
)
from gwaslab_agent.api.analysis import compute_ld_scores, evaluate_prs, make_ld_annotations
from gwaslab_agent.api.analysis import gwascatalog_trait
from gwaslab_agent.api.analysis import process_vcf_to_hfd5, score_pgs
from gwaslab_agent.api.viz import plot_prs_comparison, plot_prs_distribution, plot_prs_quantiles, plot_prs_roc
from gwaslab_agent.api.viz import plot_forest
from gwaslab_agent.api.viz import plot_power
from gwaslab_agent.api.viz import plot_power_x
from gwaslab_agent.api.viz import plot_rg
from gwaslab_agent.api.viz import plot_sankey
from gwaslab_agent.api.viz import plot_scatter

__version__ = gwaslab_info()["version"]

# Names resolved on first access so ``import gwaslab_agent`` does not load implementation
# packages (gwaslab_agent.analysis*, gwaslab_agent.viz*; ARCHITECTURE.md §7.2).
_LAZY = {
    "run_susie_rss": ("gwaslab_agent.analysis.r.susie", "_run_susie_rss"),
    "rank_based_int": ("gwaslab_agent.qc.fill", "rank_based_int"),
}


def __getattr__(name):
    if name not in _LAZY:
        raise AttributeError(f"module 'gwaslab_agent' has no attribute {name!r}")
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
    "compute_ld_scores",
    "evaluate_prs",
    "make_ld_annotations",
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
    "update_record",
    "validate_ssf",
]

