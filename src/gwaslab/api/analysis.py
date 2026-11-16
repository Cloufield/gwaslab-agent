"""L4 api: analyses that need no loaded sumstats (GWAS Catalog queries, reference conversion)."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Optional

from gwaslab.analysis.process_h5 import process_vcf_to_hfd5 as _process_vcf_to_hfd5_impl
from gwaslab.common.numpy_doc import merge_numpy_docstrings
from gwaslab.common.registry import op

if TYPE_CHECKING:
    import pandas as pd

    from gwaslab.common.log import Log


@op(group="analysis", input="none", output="table")
def gwascatalog_trait(
    efo: str,
    source: str = "NCBI",
    sig_level: float = 5e-8,
    show_child_traits: bool = True,
    use_cache: bool = True,
    cache_dir: str = "./",
    verbose: bool = True,
    log: Optional["Log"] = None,
) -> "pd.DataFrame":
    """Fetch the associations reported in the GWAS Catalog for an EFO trait.

Parameters
----------
efo : str
    EFO trait identifier (for example ``EFO_0001360``).
source : str
    Source of the reported positions (``NCBI`` or ``Ensembl``).
sig_level : float
    Keep associations with P below this level.
show_child_traits : bool
    Include associations of child traits.
use_cache : bool
    Read a cached response from ``cache_dir`` when available.
cache_dir : str
    Directory of the response cache.
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    Reported associations (0 when the GWAS Catalog request fails).
"""
    from gwaslab.analysis.gwascatalog import gwascatalog_trait as _gwascatalog_trait

    kwargs: dict[str, Any] = {} if log is None else {"log": log}
    return _gwascatalog_trait(
        efo, source=source, sig_level=sig_level, show_child_traits=show_child_traits,
        use_cache=use_cache, cache_dir=cache_dir, verbose=verbose, **kwargs,
    )


def _with_impl_doc(fn: Any) -> Any:
    fn.__doc__ = merge_numpy_docstrings(fn.__doc__ or "", _process_vcf_to_hfd5_impl.__doc__ or "")
    return fn


@op(group="analysis", input="none", output="value", params_from=_process_vcf_to_hfd5_impl)
@_with_impl_doc
def process_vcf_to_hfd5(*args: Any, **kwargs: Any) -> str:
    """Convert a reference VCF to per-chromosome HDF5 files for rsID-to-position lookup."""
    from gwaslab.analysis.process_h5 import process_vcf_to_hfd5 as _process_vcf_to_hfd5

    return _process_vcf_to_hfd5(*args, **kwargs)
