"""L4 api: computations that need no loaded sumstats (power, heritability scale, simulation)."""

from __future__ import annotations

from typing import TYPE_CHECKING, List, Optional, Tuple, Union

from gwaslab_agent.common.registry import op
from pathlib import Path
from typing import Literal

if TYPE_CHECKING:
    import pandas as pd

    from gwaslab_agent.common.log import Log

    from gwaslab_agent.sumstats.sumstats import Sumstats


@op(group="ops", input="none", output="value", topic="stats", cite_when={"skol2006": "mode=\"b\" (case-control power)", "zhang_yu1998": "an odds ratio converted to a relative risk (or_to_rr=True)"})
def get_power(
    *,
    mode: Literal["b", "q"] = "b",
    genotype_rr: Optional[float] = None,
    genotype_or: Optional[float] = None,
    effect_size: float = 0.3,
    allele_freq: float = 0.1,
    n_samples: int = 10000,
    n_case: int = 2000,
    n_control: int = 15000,
    prevalence: float = 0.15,
    or_to_rr: Optional[bool] = None,
    daf: float = 0.2,
    sig_level: float = 5e-8,
    var_y: float = 1.0,
    verbose: bool = True,
) -> float:
    """Calculate the statistical power of a genetic association test.

Parameters
----------
mode : {"b", "q"}
    ``b``: binary trait (case-control); ``q``: quantitative trait.
genotype_rr : float, optional
    Genotype relative risk of the risk allele (``b``).
genotype_or : float, optional
    Genotype odds ratio of the risk allele (``b``); used when ``genotype_rr`` is not given.
effect_size : float
    Per-allele effect: BETA for ``q``, log odds ratio for ``b`` when neither
    ``genotype_rr`` nor ``genotype_or`` is given.
allele_freq : float
    Effect allele frequency (``q``).
n_samples : int
    Sample size (``q``).
n_case : int
    Number of cases (``b``).
n_control : int
    Number of controls (``b``).
prevalence : float
    Disease prevalence in the population (``b``).
or_to_rr : bool, optional
    For OR or log-OR, omit to use additive log odds. Use ``False`` for the
    historical OR≈RR approximation or ``True`` for the Zhang & Yu OR→RR conversion.
daf : float
    Effect allele frequency (``b``).
sig_level : float
    Significance threshold.
var_y : float
    Phenotype variance (``q``).
verbose : bool
    Write progress to the log.

Returns
-------
float
    Power (0-1).
"""
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.common.registry import record_citation
    from gwaslab_agent.ops.power import get_power as _get_power

    if mode == "b":
        record_citation("skol2006")
        if or_to_rr:
            record_citation("zhang_yu1998")
    return _get_power(mode=mode, genotype_rr=genotype_rr, genotype_or=genotype_or, beta=effect_size,
                      eaf=allele_freq, n=n_samples, ncase=n_case, ncontrol=n_control, prevalence=prevalence,
                      or_to_rr=or_to_rr, daf=daf, sig_level=sig_level, vary=var_y, log=Log(verbose=verbose))


@op(group="ops", input="none", output="table", topic="stats", cite_when={"skol2006": "mode=\"b\" (case-control power)", "zhang_yu1998": "an odds ratio converted to a relative risk (or_to_rr=True)"})
def get_beta(
    *,
    mode: Literal["q", "b"] = "q",
    target_power: float = 0.8,
    n_samples: Optional[int] = None,
    n_case: Optional[int] = None,
    n_control: Optional[int] = None,
    prevalence: Optional[float] = None,
    or_to_rr: Optional[bool] = None,
    eaf_range: Optional[List[float]] = None,
    beta_range: Optional[List[float]] = None,
    sig_level: float = 5e-8,
    var_y: float = 1.0,
    n_matrix: int = 500,
    out: Optional[Path] = None,
    verbose: bool = True,
) -> "pd.DataFrame":
    """Calculate the effect sizes that reach a target power across allele frequencies.

Parameters
----------
mode : {"q", "b"}
    ``q``: quantitative trait; ``b``: binary trait (case-control).
target_power : float
    Target power (0-1).
n_samples : int, optional
    Sample size (``q``).
n_case : int, optional
    Number of cases (``b``).
n_control : int, optional
    Number of controls (``b``).
prevalence : float, optional
    Disease prevalence in the population (``b``).
or_to_rr : bool, optional
    For binary traits, omit to use additive log odds. Use ``False`` for the
    historical OR≈RR approximation or ``True`` for the Zhang & Yu OR→RR conversion.
eaf_range : list of float, optional
    ``[min, max]`` allele frequency; ``[0.0001, 0.5]`` when not given.
beta_range : list of float, optional
    ``[min, max]`` effect size; ``[0.0001, 10]`` when not given.
sig_level : float
    Significance threshold.
var_y : float
    Phenotype variance (``q``).
n_matrix : int
    Resolution of the frequency-by-effect grid.
out : Path, optional
    Write the table to this path (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pd.DataFrame
    Columns 0 (allele frequency) and 1 (effect size). Each frequency returns
    the smallest-magnitude grid effect that reaches the target, when one exists.
"""
    from gwaslab_agent.common.errors import UsageError
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.io.table import write_table
    from gwaslab_agent.ops.power import get_beta as _get_beta, get_beta_binary as _get_beta_binary

    log = Log(verbose=verbose)
    eafs = eaf_range if eaf_range is not None else (0.0001, 0.5)
    betas = beta_range if beta_range is not None else (0.0001, 10)
    if mode == "q":
        table = _get_beta(mode="q", eaf_range=eafs, beta_range=betas, t=target_power, n=n_samples,
                          sig_level=sig_level, vary=var_y, n_matrix=n_matrix, log=log)
    elif mode == "b":
        from gwaslab_agent.common.registry import record_citation

        record_citation("skol2006", *(["zhang_yu1998"] if or_to_rr else []))
        table = _get_beta_binary(prevalence=prevalence, ncase=n_case, ncontrol=n_control, eaf_range=eafs,
                                 beta_range=betas, t=target_power, sig_level=sig_level,
                                 n_matrix=n_matrix, or_to_rr=or_to_rr, log=log)
    else:
        raise UsageError(f"mode must be 'b' or 'q', got {mode!r}")
    write_table(table, out, log=log)
    return table


@op(group="ops", input="none", output="value", topic="h2_rg", cite=("lee2011",))
def h2_obs_to_liab(h2_obs: float, *, p_sample: float, k_pop: float,
                   se_obs: Optional[float] = None) -> Union[float, Tuple[float, float]]:
    """Convert observed-scale SNP heritability of a binary trait to the liability scale.

Parameters
----------
h2_obs : float
    Heritability on the observed scale.
p_sample : float
    Proportion of cases in the study sample.
k_pop : float
    Prevalence of the trait in the population.
se_obs : float, optional
    Standard error on the observed scale; when given, the converted SE is returned too.

Returns
-------
float or tuple of float
    Liability-scale heritability, or ``(h2_liab, se_liab)`` when ``se_obs`` is given.
"""
    from gwaslab_agent.algorithm.core.h2 import h2_obs_to_liab as _h2_obs_to_liab

    return _h2_obs_to_liab(h2_obs, p_sample=p_sample, k_pop=k_pop, se_obs=se_obs)


@op(group="ops", input="none", output="value", topic="h2_rg")
def h2_se_to_p(h2: float, *, h2_se: float) -> float:
    """Convert a heritability estimate and its SE to a one-sided P-value for h2 > 0.

Parameters
----------
h2 : float
    Heritability estimate.
h2_se : float
    Standard error of the estimate.

Returns
-------
float
    ``1 - Phi(h2 / h2_se)``, the one-sided P of the test of h2 > 0; a negative
    estimate gives a P above 0.5. NaN when ``h2_se`` is not finite and positive.
"""
    from gwaslab_agent.algorithm.core.h2 import h2_se_to_p as _h2_se_to_p

    return _h2_se_to_p(h2, h2_se)


@op(group="ops", input="none", output="sumstats", topic="stats", cite=("susie_rss",), cite_when={"falconer1965": "trait=\"binary\" with trait_model=\"liability\""})
def simulate_sumstats_region(
    vcf_path: Path,
    *,
    region: str | None = None,
    trait: Literal["quant", "binary"] = "quant",
    n_samples: int | None = 300_000,
    n_case: int | None = None,
    n_ctrl: int | None = None,
    prevalence: float | None = None,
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
    build: str = "99",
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
prevalence : float, optional
    Population prevalence of a binary trait, in (0, 1); defaults to the sample case fraction.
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
    Genome build of the reference panel (``19`` or ``38``); unknown (``99``) when omitted.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    Simulated sumstats (with ``IS_CAUSAL`` and ``BETA_TRUE`` columns). The causal variant IDs
    and the main settings are in ``meta["gwaslab"]["simulation"]``.
"""
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.ops.simulate import simulate_sumstats_region as _simulate_sumstats_region
    log = Log()
    data, causal_ids = _simulate_sumstats_region(
        vcf_path, region=region, trait=trait, n_samples=n_samples, n_case=n_case, n_ctrl=n_ctrl,
        prevalence=prevalence, mode=mode, pi=pi, n_causal=n_causal, effect_sd=effect_sd, alpha=alpha, h2=h2,
        trait_model=trait_model, maf_min=maf_min, maf_max=maf_max, eaf_min=eaf_min, eaf_max=eaf_max,
        exclude_rare=exclude_rare, rare_maf_threshold=rare_maf_threshold, thin=thin, causal_maf_min=causal_maf_min,
        causal_maf_max=causal_maf_max, causal_eaf_min=causal_eaf_min, causal_eaf_max=causal_eaf_max,
        n_drop_rate=n_drop_rate, n_drop_min=n_drop_min, use_info=use_info, info_mean=info_mean, info_sd=info_sd,
        info_min=info_min, info_max=info_max, lambda_gc=lambda_gc, sigma_strat=sigma_strat, seed=seed,
        causal_idx=causal_idx, causal_beta=causal_beta, tabix=tabix, log=log,
    )
    settings = {"function": "simulate_sumstats_region", "region": region, "trait": trait, "mode": mode, "n_causal":
                n_causal, "pi": pi, "prevalence": prevalence, "h2": h2, "alpha": alpha, "seed": seed}
    return _simulated_sumstats(data, causal_ids, settings, log=log, study=study, trait_name=trait_name,
                               build=build, verbose=verbose)


@op(group="ops", input="none", output="sumstats", topic="stats", cite=("susie_rss",), cite_when={"falconer1965": "trait=\"binary\" with trait_model=\"liability\""})
def simulate_sumstats_global(
    vcf_path: Path,
    *,
    chromosomes: list[str] | None = None,
    trait: Literal["quant", "binary"] = "quant",
    n_samples: int | None = 300_000,
    n_case: int | None = None,
    n_ctrl: int | None = None,
    prevalence: float | None = None,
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
    build: str = "99",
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
prevalence : float, optional
    Population prevalence of a binary trait, in (0, 1); defaults to the sample case fraction.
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
    Genome build of the reference panel (``19`` or ``38``); unknown (``99``) when omitted.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    Simulated sumstats (with ``IS_CAUSAL`` and ``BETA_TRUE`` columns). The causal variant IDs
    and the main settings are in ``meta["gwaslab"]["simulation"]``.
"""
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.ops.simulate import simulate_sumstats_global as _simulate_sumstats_global
    log = Log()
    data, causal_ids = _simulate_sumstats_global(
        vcf_path, chromosomes=chromosomes, trait=trait, n_samples=n_samples, n_case=n_case, n_ctrl=n_ctrl,
        prevalence=prevalence, mode=mode, pi=pi, n_causal=n_causal, h2=h2, alpha=alpha, trait_model=trait_model,
        maf_min=maf_min, maf_max=maf_max, eaf_min=eaf_min, eaf_max=eaf_max, exclude_rare=exclude_rare,
        rare_maf_threshold=rare_maf_threshold, thin=thin, causal_maf_min=causal_maf_min,
        causal_maf_max=causal_maf_max, causal_eaf_min=causal_eaf_min, causal_eaf_max=causal_eaf_max,
        window_bp=window_bp, null_mode=null_mode, ld_window_bp=ld_window_bp, n_drop_rate=n_drop_rate,
        n_drop_min=n_drop_min, use_info=use_info, info_mean=info_mean, info_sd=info_sd, info_min=info_min,
        info_max=info_max, lambda_gc=lambda_gc, sigma_strat=sigma_strat, seed=seed, tabix=tabix, log=log,
    )
    settings = {"function": "simulate_sumstats_global", "chromosomes": chromosomes, "trait": trait, "mode": mode,
                "n_causal": n_causal, "pi": pi, "prevalence": prevalence, "h2": h2, "alpha": alpha, "seed": seed}
    return _simulated_sumstats(data, causal_ids, settings, log=log, study=study, trait_name=trait_name,
                               build=build, verbose=verbose)


def _simulated_sumstats(data: "pd.DataFrame", causal_ids: list[str], settings: dict, *, log: "Log",
                        study: str, trait_name: str, build: str, verbose: bool) -> "Sumstats":
    """Wrap a simulated table in a Sumstats; causal ids and settings go to ``meta["gwaslab"]["simulation"]``."""
    from gwaslab_agent.sumstats.sumstats import Sumstats

    sumstats = Sumstats(data, fmt="gwaslab", study=study, trait=trait_name, build=build, verbose=verbose)
    sumstats.log.combine(log, pre=True)
    sumstats.meta["gwaslab"]["simulation"] = {**settings, "causal_variant_ids": list(causal_ids)}
    return sumstats
