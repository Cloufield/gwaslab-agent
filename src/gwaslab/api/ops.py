"""L4 api: computations that need no loaded sumstats (power, heritability scale, simulation)."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable, List, Optional, Tuple, Union

from gwaslab.common.numpy_doc import merge_numpy_docstrings
from gwaslab.common.registry import op
from gwaslab.ops.power import get_beta as _get_beta_impl
from gwaslab.ops.power import get_power as _get_power_impl
from gwaslab.ops.simulate import simulate_sumstats_global as _simulate_global_impl
from gwaslab.ops.simulate import simulate_sumstats_region as _simulate_region_impl

if TYPE_CHECKING:
    import pandas as pd

    from gwaslab.sumstats.sumstats import Sumstats


def _impl_doc(impl: Callable[..., Any]) -> Callable[[Callable[..., Any]], Callable[..., Any]]:
    """Complete a summary-only docstring with the implementation's sections (``**kwargs`` ops)."""

    def deco(fn: Callable[..., Any]) -> Callable[..., Any]:
        fn.__doc__ = merge_numpy_docstrings(fn.__doc__ or "", impl.__doc__ or "")
        return fn

    return deco


@op(group="ops", input="none", output="value", params_from=_get_power_impl)
@_impl_doc(_get_power_impl)
def get_power(*args: Any, **kwargs: Any) -> Any:
    """Calculate the statistical power of a genetic association test."""
    from gwaslab.ops.power import get_power as _get_power

    return _get_power(*args, **kwargs)


@op(group="ops", input="none", output="table", params_from=_get_beta_impl)
@_impl_doc(_get_beta_impl)
def get_beta(*args: Any, **kwargs: Any) -> "pd.DataFrame":
    """Calculate the effect sizes that reach a target power across allele frequencies."""
    from gwaslab.ops.power import get_beta as _get_beta

    return _get_beta(*args, **kwargs)


@op(group="ops", input="none", output="value")
def h2_obs_to_liab(h2_obs: float, P: float, K: float, se_obs: Optional[float] = None) -> Union[float, Tuple[float, float]]:
    """Convert observed-scale SNP heritability of a binary trait to the liability scale.

Parameters
----------
h2_obs : float
    Heritability on the observed scale.
P : float
    Proportion of cases in the study sample.
K : float
    Prevalence of the trait in the population.
se_obs : float, optional
    Standard error on the observed scale; when given, the converted SE is returned too.

Returns
-------
float or tuple of float
    Liability-scale heritability, or ``(h2_liab, se_liab)`` when ``se_obs`` is given.
"""
    from gwaslab.ops.h2 import h2_obs_to_liab as _h2_obs_to_liab

    return _h2_obs_to_liab(h2_obs, P, K, se_obs=se_obs)


@op(group="ops", input="none", output="value")
def h2_se_to_p(h2: float, se: float) -> float:
    """Convert a heritability estimate and its SE to a one-sided P-value.

Parameters
----------
h2 : float
    Heritability estimate.
se : float
    Standard error of the estimate.

Returns
-------
float
    One-sided P-value for h2 > 0.
"""
    from gwaslab.ops.h2 import h2_se_to_p as _h2_se_to_p

    return _h2_se_to_p(h2, se)


@op(group="ops", input="none", output="sumstats", params_from=_simulate_region_impl)
@_impl_doc(_simulate_region_impl)
def simulate_sumstats_region(vcf_path: str, **kwargs: Any) -> Tuple["Sumstats", List[str]]:
    """Simulate summary statistics for one region from a reference panel LD model."""
    from gwaslab.ops.simulate import simulate_sumstats_region as _simulate_sumstats_region

    return _simulate_sumstats_region(vcf_path, **kwargs)


@op(group="ops", input="none", output="sumstats", params_from=_simulate_global_impl)
@_impl_doc(_simulate_global_impl)
def simulate_sumstats_global(vcf_path: str, **kwargs: Any) -> Tuple["Sumstats", List[str]]:
    """Simulate genome-wide summary statistics from a reference panel LD model."""
    from gwaslab.ops.simulate import simulate_sumstats_global as _simulate_sumstats_global

    return _simulate_sumstats_global(vcf_path, **kwargs)
