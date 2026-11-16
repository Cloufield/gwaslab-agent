"""L4 api: computations that need no loaded sumstats (power, heritability scale, simulation)."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable, List, Optional, Tuple, Union

from gwaslab.common.numpy_doc import merge_numpy_docstrings
from gwaslab.common.registry import op
from gwaslab.ops.power import get_beta as _get_beta_impl
from gwaslab.ops.power import get_power as _get_power_impl
from pathlib import Path
from typing import Literal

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


@op(group="ops", input="none", output="sumstats")
def simulate_sumstats_region(
    vcf_path: Path,
    *,
    region: str | None = None,
    trait: Literal["quant", "binary"] = "quant",
    n_samples: int | None = 300_000,
    n_case: int | None = None,
    n_ctrl: int | None = None,
    mode: Literal["sparse", "polygenic"] = "sparse",
    pi: float = 2e-3,
    n_causal: int = 1,
    effect_sd: float = 0.05,
    alpha: float = 0.0,
    h2: float | None = None,
    trait_model: Literal["linear", "liability"] = "linear",
    maf_min: float = 0.01,
    maf_max: float = 0.5,
    eaf_min: float = 0.0,
    eaf_max: float = 1.0,
    exclude_rare: bool = False,
    rare_maf_threshold: float = 0.01,
    thin: float | None = None,
    causal_maf_min: float | None = None,
    causal_maf_max: float | None = None,
    causal_eaf_min: float | None = None,
    causal_eaf_max: float | None = None,
    n_drop_rate: float = 0.0,
    n_drop_min: float = 0.5,
    use_info: bool = True,
    info_mean: float = 0.95,
    info_sd: float = 0.05,
    info_min: float = 0.3,
    info_max: float = 1.0,
    lambda_gc: float = 1.0,
    sigma_strat: float = 0.0,
    seed: int = 1,
    causal_idx: list[int] | None = None,
    causal_beta: list[float] | None = None,
    tabix: bool | None = None,
    study: str = "Simulated_Study",
    trait_name: str = "Simulated_Trait",
    build: str = "38",
    verbose: bool = True,
) -> "Sumstats":
    """Simulate summary statistics for one region from a reference panel LD model.

Parameters
----------
vcf_path : Path
    VCF/BCF reference panel with genotypes and AF in INFO.
region : str, optional
    Region ``CHR:START-END`` (1-based, inclusive); all VCF variants when omitted.
trait : {"quant", "binary"}
    Quantitative or case-control trait.
n_samples : int, optional
    Sample size of a quantitative trait (required for ``trait="quant"``).
n_case : int, optional
    Number of cases (required for ``trait="binary"``).
n_ctrl : int, optional
    Number of controls (required for ``trait="binary"``).
mode : {"sparse", "polygenic"}
    ``sparse``: exactly ``n_causal`` causal variants; ``polygenic``: each variant causal with probability ``pi``.
pi : float
    Causal fraction for ``mode="polygenic"``.
n_causal : int
    Number of causal variants for ``mode="sparse"``.
effect_sd : float
    SD of causal effects (standardized units) when ``alpha`` is 0.
alpha : float
    MAF dependence of effect variance, ``[2p(1-p)]^(-alpha)``; 0 means MAF-independent.
h2 : float, optional
    Target regional heritability used to rescale causal effects.
trait_model : {"linear", "liability"}
    For binary traits, ``liability`` attenuates the causal mean with a probit liability factor.
maf_min : float
    Minimum MAF of simulated variants.
maf_max : float
    Maximum MAF of simulated variants.
eaf_min : float
    Minimum EAF of simulated variants.
eaf_max : float
    Maximum EAF of simulated variants.
exclude_rare : bool
    Exclude variants with MAF below ``rare_maf_threshold``.
rare_maf_threshold : float
    MAF threshold used by ``exclude_rare``.
thin : float, optional
    Fraction of variants (0-1, exclusive) randomly kept after filtering.
causal_maf_min : float, optional
    Minimum MAF of variants eligible as causal.
causal_maf_max : float, optional
    Maximum MAF of variants eligible as causal.
causal_eaf_min : float, optional
    Minimum EAF of variants eligible as causal.
causal_eaf_max : float, optional
    Maximum EAF of variants eligible as causal.
n_drop_rate : float
    Fraction of variants whose N is reduced (missingness/QC).
n_drop_min : float
    Minimum N multiplier for those variants.
use_info : bool
    Use the VCF INFO score when present; otherwise INFO is simulated.
info_mean : float
    Mean of simulated INFO scores.
info_sd : float
    SD of simulated INFO scores.
info_min : float
    Lower clip of INFO scores.
info_max : float
    Upper clip of INFO scores.
lambda_gc : float
    Global inflation (cryptic relatedness) applied to the noise term.
sigma_strat : float
    Population stratification strength (LD-shaped bias).
seed : int
    Random seed.
causal_idx : list of int, optional
    Explicit 0-based causal indices in the filtered variant order (with ``causal_beta``).
causal_beta : list of float, optional
    Effect sizes for ``causal_idx``.
tabix : bool, optional
    Use tabix for region queries; auto-detected when omitted.
study : str
    Study name stored in meta.
trait_name : str
    Trait name stored in meta.
build : str
    Genome build of the reference panel.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    Simulated sumstats (with ``IS_CAUSAL`` and ``BETA_TRUE`` columns). The causal variant IDs
    and the main settings are in ``meta["gwaslab"]["simulation"]``.
"""
    from gwaslab.common.log import Log
    from gwaslab.ops.simulate import simulate_sumstats_region as _simulate_sumstats_region

    log = Log()
    data, causal_ids = _simulate_sumstats_region(
        vcf_path, region=region, trait=trait, n_samples=n_samples, n_case=n_case, n_ctrl=n_ctrl,
        mode=mode, pi=pi, n_causal=n_causal, effect_sd=effect_sd, alpha=alpha, h2=h2,
        trait_model=trait_model, maf_min=maf_min, maf_max=maf_max, eaf_min=eaf_min, eaf_max=eaf_max,
        exclude_rare=exclude_rare, rare_maf_threshold=rare_maf_threshold, thin=thin,
        causal_maf_min=causal_maf_min, causal_maf_max=causal_maf_max,
        causal_eaf_min=causal_eaf_min, causal_eaf_max=causal_eaf_max,
        n_drop_rate=n_drop_rate, n_drop_min=n_drop_min, use_info=use_info, info_mean=info_mean,
        info_sd=info_sd, info_min=info_min, info_max=info_max, lambda_gc=lambda_gc,
        sigma_strat=sigma_strat, seed=seed, causal_idx=causal_idx, causal_beta=causal_beta,
        tabix=tabix, log=log, verbose=verbose,
    )
    settings = {"function": "simulate_sumstats_region", "region": region, "trait": trait, "mode": mode,
                "n_causal": n_causal, "pi": pi, "h2": h2, "alpha": alpha, "seed": seed}
    return _simulated_sumstats(data, causal_ids, settings, log=log, study=study, trait_name=trait_name,
                               build=build, verbose=verbose)


@op(group="ops", input="none", output="sumstats")
def simulate_sumstats_global(
    vcf_path: Path,
    *,
    chromosomes: list[str] | None = None,
    trait: Literal["quant", "binary"] = "quant",
    n_samples: int | None = 300_000,
    n_case: int | None = None,
    n_ctrl: int | None = None,
    mode: Literal["polygenic", "sparse"] = "polygenic",
    pi: float = 2e-3,
    n_causal: int | None = None,
    h2: float = 0.1,
    alpha: float = 0.2,
    trait_model: Literal["linear", "liability"] = "linear",
    maf_min: float = 0.01,
    maf_max: float = 0.5,
    eaf_min: float = 0.0,
    eaf_max: float = 1.0,
    exclude_rare: bool = False,
    rare_maf_threshold: float = 0.01,
    thin: float | None = None,
    causal_maf_min: float | None = None,
    causal_maf_max: float | None = None,
    causal_eaf_min: float | None = None,
    causal_eaf_max: float | None = None,
    window_bp: int = 1_000_000,
    null_mode: Literal["ld_panel", "iid_far"] | None = None,
    ld_window_bp: int | None = None,
    n_drop_rate: float = 0.0,
    n_drop_min: float = 0.5,
    use_info: bool = True,
    info_mean: float = 0.95,
    info_sd: float = 0.05,
    info_min: float = 0.3,
    info_max: float = 1.0,
    lambda_gc: float = 1.0,
    sigma_strat: float = 0.0,
    seed: int = 1,
    tabix: bool | None = None,
    study: str = "Simulated_Study",
    trait_name: str = "Simulated_Trait",
    build: str = "19",
    verbose: bool = True,
) -> "Sumstats":
    """Simulate genome-wide summary statistics from a reference panel LD model.

Parameters
----------
vcf_path : Path
    VCF/BCF reference panel with genotypes and AF in INFO.
chromosomes : list of str, optional
    Chromosomes to simulate; all contigs in the VCF header when omitted.
trait : {"quant", "binary"}
    Quantitative or case-control trait.
n_samples : int, optional
    Sample size of a quantitative trait (required for ``trait="quant"``).
n_case : int, optional
    Number of cases (required for ``trait="binary"``).
n_ctrl : int, optional
    Number of controls (required for ``trait="binary"``).
mode : {"polygenic", "sparse"}
    ``polygenic``: each variant causal with probability ``pi``; ``sparse``: exactly ``n_causal`` causals.
pi : float
    Causal fraction for ``mode="polygenic"``.
n_causal : int, optional
    Number of causal variants for ``mode="sparse"``; about 0.1% of variants when omitted.
h2 : float
    Target genome-wide heritability.
alpha : float
    MAF dependence of effect variance, ``[2p(1-p)]^(-alpha)``.
trait_model : {"linear", "liability"}
    For binary traits, ``liability`` attenuates the causal mean with a probit liability factor.
maf_min : float
    Minimum MAF of simulated variants.
maf_max : float
    Maximum MAF of simulated variants.
eaf_min : float
    Minimum EAF of simulated variants.
eaf_max : float
    Maximum EAF of simulated variants.
exclude_rare : bool
    Exclude variants with MAF below ``rare_maf_threshold``.
rare_maf_threshold : float
    MAF threshold used by ``exclude_rare``.
thin : float, optional
    Fraction of variants (0-1, exclusive) randomly kept per chromosome after filtering.
causal_maf_min : float, optional
    Minimum MAF of variants eligible as causal.
causal_maf_max : float, optional
    Maximum MAF of variants eligible as causal.
causal_eaf_min : float, optional
    Minimum EAF of variants eligible as causal.
causal_eaf_max : float, optional
    Maximum EAF of variants eligible as causal.
window_bp : int
    Block size in base pairs.
null_mode : {"ld_panel", "iid_far"}, optional
    ``ld_panel``: panel LD genome-wide; ``iid_far``: i.i.d. null Z outside causal LD windows.
    Default ``iid_far`` for sparse mode, else ``ld_panel``.
ld_window_bp : int, optional
    Radius in base pairs of the LD panel around each causal under ``iid_far``; defaults to ``window_bp``.
n_drop_rate : float
    Fraction of variants whose N is reduced (missingness/QC).
n_drop_min : float
    Minimum N multiplier for those variants.
use_info : bool
    Use the VCF INFO score when present; otherwise INFO is simulated.
info_mean : float
    Mean of simulated INFO scores.
info_sd : float
    SD of simulated INFO scores.
info_min : float
    Lower clip of INFO scores.
info_max : float
    Upper clip of INFO scores.
lambda_gc : float
    Global inflation applied to the noise term.
sigma_strat : float
    Population stratification strength.
seed : int
    Random seed.
tabix : bool, optional
    Use tabix for region queries; auto-detected when omitted.
study : str
    Study name stored in meta.
trait_name : str
    Trait name stored in meta.
build : str
    Genome build of the reference panel.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    Simulated sumstats (with ``IS_CAUSAL`` and ``BETA_TRUE`` columns). The causal variant IDs
    and the main settings are in ``meta["gwaslab"]["simulation"]``.
"""
    from gwaslab.common.log import Log
    from gwaslab.ops.simulate import simulate_sumstats_global as _simulate_sumstats_global

    log = Log()
    data, causal_ids = _simulate_sumstats_global(
        vcf_path, chromosomes=chromosomes, trait=trait, n_samples=n_samples, n_case=n_case,
        n_ctrl=n_ctrl, mode=mode, pi=pi, n_causal=n_causal, h2=h2, alpha=alpha,
        trait_model=trait_model, maf_min=maf_min, maf_max=maf_max, eaf_min=eaf_min, eaf_max=eaf_max,
        exclude_rare=exclude_rare, rare_maf_threshold=rare_maf_threshold, thin=thin,
        causal_maf_min=causal_maf_min, causal_maf_max=causal_maf_max,
        causal_eaf_min=causal_eaf_min, causal_eaf_max=causal_eaf_max,
        window_bp=window_bp, null_mode=null_mode, ld_window_bp=ld_window_bp,
        n_drop_rate=n_drop_rate, n_drop_min=n_drop_min, use_info=use_info, info_mean=info_mean,
        info_sd=info_sd, info_min=info_min, info_max=info_max, lambda_gc=lambda_gc,
        sigma_strat=sigma_strat, seed=seed, tabix=tabix, log=log, verbose=verbose,
    )
    settings = {"function": "simulate_sumstats_global", "chromosomes": chromosomes, "trait": trait,
                "mode": mode, "n_causal": n_causal, "pi": pi, "h2": h2, "alpha": alpha, "seed": seed}
    return _simulated_sumstats(data, causal_ids, settings, log=log, study=study, trait_name=trait_name,
                               build=build, verbose=verbose)


def _simulated_sumstats(data: "pd.DataFrame", causal_ids: list[str], settings: dict, *, log: "Log",
                        study: str, trait_name: str, build: str, verbose: bool) -> "Sumstats":
    """Wrap a simulated table in a Sumstats; causal ids and settings go to ``meta["gwaslab"]["simulation"]``."""
    from gwaslab.sumstats.sumstats import Sumstats

    sumstats = Sumstats(data, fmt="gwaslab", study=study, trait=trait_name, build=build, verbose=verbose)
    sumstats.log.combine(log, pre=True)
    sumstats.meta["gwaslab"]["simulation"] = {**settings, "causal_variant_ids": list(causal_ids)}
    return sumstats
