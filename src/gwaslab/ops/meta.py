"""L2 ops: inverse-variance fixed- and random-effects meta-analysis of a wide multi-study table."""

from __future__ import annotations

import pandas as pd
import numpy as np
from gwaslab.common.log import Log
import gc

#: Columns added by the random-effects model.
RANDOM_EFFECTS_COLUMNS = ["BETA_RANDOM", "SE_RANDOM", "Z_RANDOM", "P_RANDOM"]

############################################################################################################################################################################

def meta_analyze_multi(
    sumstats_multi: pd.DataFrame,
    *,
    random_effects: bool = False,
    nstudy: int = 1,
    match_allele: bool = True,
    log: Log,
) -> pd.DataFrame:
    r"""Meta-analyse the studies ``_1`` ... ``_nstudy`` of a wide table (inverse-variance weights).

Parameters
----------
sumstats_multi : pd.DataFrame
    Wide table with CHR, POS, EA, NEA, SNPID and BETA_i, SE_i, N_i, EAF_i per study.
random_effects : bool
    Also compute the DerSimonian-Laird random-effects model (``RANDOM_EFFECTS_COLUMNS``).
nstudy : int
    Number of studies.
match_allele : bool
    Reserved; the alleles of the wide table are already aligned.
log : Log
    Log to write to.

Returns
-------
pd.DataFrame
    One row per variant with BETA, SE, Z, P, N, EAF, DOF, DIRECTION, Q_HET, I2_HET, P_HET and, with
    ``random_effects``, the random-effects columns.

Notes
-----
#### Fixed effects

$$
\begin{aligned}
w_i &= s_i^{-2}, \qquad W=\sum_i w_i \\
b_F &= \frac{\sum_i w_i b_i}{W}, \qquad s_F=W^{-1/2}
\end{aligned}
$$

For $m$ contributing, independent studies with aligned effect estimates
$b_i$ and standard errors $s_i>0$, $b_F$ is the fixed-effect estimate and
$s_F$ its standard error. The pooled Wald statistic is $Z=b_F/s_F$ and its
two-sided normal tail is $P=2[1-\Phi(|Z|)]$.

#### Heterogeneity

$$
\begin{aligned}
Q &= \sum_i w_i(b_i-b_F)^2 \\
I^2 &= \max\!\left(0,\frac{Q-(m-1)}{Q}\right)
\end{aligned}
$$

The wide-table implementation computes Cochran's Q with the algebraically equivalent
$\sum_i w_i b_i^2-(\sum_i w_i b_i)^2/W$. When $m\ge2$, `DOF` is $m-1$,
and `P_HET` is $\Pr(\chi^2_{m-1}\ge Q)$. The $I^2$ expression applies when
$Q>0$. The implementation uses zero when $Q=0$. `I2_HET` is a fraction, so
$0.875$ represents $87.5\%$.

#### Random effects

$$
\begin{aligned}
C &= W-\frac{\sum_i w_i^2}{W} \\
\hat\tau^2 &= \max\!\left(0,\frac{Q-(m-1)}{C}\right), \quad C>0 \\
w_i^* &= (s_i^2+\hat\tau^2)^{-1}
\end{aligned}
$$

DerSimonian–Laird estimates between-study variance with
$\hat\tau^2$. The random-effects model uses $w_i^*$ in the same
weighted-mean and standard-error formulas. The random-effects Z and P use the
same normal approximation. When $\hat\tau^2=0$, GWASLab reuses the fixed
effect and standard error.

References
----------
Willer, C. J., Li, Y., & Abecasis, G. R. (2010). [METAL](https://csg.sph.umich.edu/abecasis/publications/pdf/Bioinformatics.vol.26-pp.2190.pdf). Bioinformatics, 26(17), 2190–2191.

Higgins, J. P. T., & Thompson, S. G. (2002). [Quantifying heterogeneity in a meta-analysis](https://pubmed.ncbi.nlm.nih.gov/12111919/). Statistics in Medicine, 21(11), 1539–1558.

DerSimonian, R., & Laird, N. (1986). [Meta-analysis in clinical trials](https://pubmed.ncbi.nlm.nih.gov/3802833/). Controlled Clinical Trials, 7(3), 177–188.
"""
    from scipy.stats import norm
    from scipy.stats.distributions import chi2
    ###########################################################################
    log.write(" -Initiating result DataFrame...")
    
    # Deduplicate BEFORE creating _INDEX to prevent same variant with different _INDEX
    # Always use CHR:POS:EA:NEA to determine duplicates (more reliable than SNPID)
    # This is much faster than groupby loops - uses vectorized pandas operations
    n_before = len(sumstats_multi)
    variant_cols = ["CHR", "POS", "EA", "NEA"]
    if all(col in sumstats_multi.columns for col in variant_cols):
        sumstats_multi = sumstats_multi.drop_duplicates(subset=variant_cols, keep="first")
    else:
        log.write(" -Warning: Missing required columns (CHR, POS, EA, NEA) for deduplication", verbose=True)
    
    n_after = len(sumstats_multi)
    if n_before > n_after:
        log.write(" -Removed {} duplicate variants before meta-analysis".format(n_before - n_after), verbose=True)
    
    # Now create _INDEX after deduplication - each variant gets unique _INDEX
    sumstats_multi = sumstats_multi.assign(_INDEX=np.arange(len(sumstats_multi)))
    results_df = _init_result_df(sumstats_multi)
    ##########################################################################


    log.write(" -Iterating through {} datasets to compute statistics for fixed-effect model...".format(nstudy))
    for i in range(nstudy):
        n="N_{}".format(i+1)
        beta="BETA_{}".format(i+1)
        se="SE_{}".format(i+1)
        eaf="EAF_{}".format(i+1)
        single_study_cols=[n,beta,se,eaf,"SNPID","_INDEX"]
        # Filter for valid studies: BETA not null, SE not null and > 0, N and EAF not null
        valid_mask = (
            ~sumstats_multi["BETA_{}".format(i+1)].isna() &
            ~sumstats_multi[se].isna() &
            (sumstats_multi[se] > 0) &
            ~sumstats_multi[n].isna() &
            ~sumstats_multi[eaf].isna()
        )
        to_use_sumstats = sumstats_multi.loc[valid_mask, single_study_cols].drop_duplicates(subset="_INDEX").set_index("_INDEX")


        sumstats_index = to_use_sumstats.index

        results_df_not_in_sumstat_index = results_df.index[~results_df.index.isin(to_use_sumstats.index)]
        
        # N and DOF
        results_df.loc[sumstats_index, "N"]         += to_use_sumstats[n].fillna(0)
        results_df.loc[sumstats_index, "DOF"]       += 1        
        
        # BEAT and SE
        # Calculate weights (inverse variance) - SE is already validated to be > 0
        weights = 1 / (to_use_sumstats[se]**2)
        results_df.loc[sumstats_index,"_BETA2W_SUM"] += to_use_sumstats[beta]**2 * weights
        results_df.loc[sumstats_index,"_BETAW_SUM"]  += to_use_sumstats[beta] * weights
        results_df.loc[sumstats_index,"_W_SUM"]      += weights
        # _W2_SUM should be sum of squared individual weights, not square of cumulative sum
        # Correct: W2 = sum(w_i^2) where w_i = 1/SE_i^2
        results_df.loc[sumstats_index,"_W2_SUM"]     += weights ** 2  
        
        # EAF
        results_df.loc[sumstats_index,"_EA_N"] += to_use_sumstats[n]*to_use_sumstats[eaf]
        results_df.loc[sumstats_index,"_NEA_N"]  += to_use_sumstats[n]*(1 - to_use_sumstats[eaf])  

        # DIRECTION
        beta_index = to_use_sumstats[to_use_sumstats[beta]>0].index
        results_df.loc[beta_index, "DIRECTION"] += "+"
        beta_index = to_use_sumstats[to_use_sumstats[beta]==0].index
        results_df.loc[beta_index, "DIRECTION"] += "0"
        beta_index = to_use_sumstats[to_use_sumstats[beta]<0].index
        results_df.loc[beta_index, "DIRECTION"] += "-"
        results_df.loc[results_df_not_in_sumstat_index, "DIRECTION"] += "?"
        
        del to_use_sumstats
        gc.collect()

    ############################################################################## 
    # fixed - effect statistics
    results_df["BETA"] = results_df["_BETAW_SUM"] / results_df["_W_SUM"]
    results_df["EAF"] = results_df["_EA_N"] / (results_df["_EA_N"] + results_df["_NEA_N"])
    results_df["SE"] = np.sqrt(1/results_df["_W_SUM"])
    results_df["Z"] = results_df["BETA"] / results_df["SE"]
    results_df["P"] = norm.sf(abs(results_df["Z"]))*2
    results_df["Q_HET"] = results_df["_BETA2W_SUM"] - (results_df["_BETAW_SUM"]**2 / results_df["_W_SUM"])
    
    for dof in results_df["DOF"].unique():
        results_df_dof_index = results_df["DOF"] == dof
        results_df.loc[results_df_dof_index,"P_HET"] = chi2.sf(results_df.loc[results_df_dof_index, "Q_HET"].values,dof)
        gc.collect()
    
    # I2_HET: I-squared statistic for heterogeneity
    # I2 = max(0, (Q - df) / Q) when Q > 0, else 0
    # Guard against division by zero when Q == 0
    results_df["I2_HET"] = np.where(
        results_df["Q_HET"] <= 0,
        0.0,
        (results_df["Q_HET"] - results_df["DOF"]) / results_df["Q_HET"]
    )
    results_df.loc[results_df["I2_HET"]<0, "I2_HET"] = 0
    
    results_df=results_df.drop(columns=["_EA_N","_NEA_N"])
    gc.collect()

    ###########################################################################
    if random_effects==True:        
        log.write(" -Iterating through {} datasets to compute statistics for random-effects model...".format(nstudy))
        # Calculate tau^2 (between-study variance) using DerSimonian-Laird estimator
        # tau^2 = max(0, (Q - df) / C) where C = W - W2/W
        # Guard against division by zero or negative denominator
        C = results_df["_W_SUM"] - (results_df["_W2_SUM"] / results_df["_W_SUM"])
        results_df["_R2"] = np.where(
            (C <= 0) | (results_df["Q_HET"] <= results_df["DOF"]),
            0.0,
            (results_df["Q_HET"] - results_df["DOF"]) / C
        )
        results_df.loc[results_df["_R2"]<0, "_R2"] = 0
        variant_index_random = results_df[results_df["_R2"]>0].index

        results_df["_BETAW_SUM_R"] = 0.0  
        results_df["_W_SUM_R"] = 0.0
        results_df["BETA_RANDOM"] = results_df["BETA"]
        results_df["SE_RANDOM"] = results_df["SE"]

        for i in range(nstudy):
            n="N_{}".format(i+1)
            beta="BETA_{}".format(i+1)
            se="SE_{}".format(i+1)
            eaf="EAF_{}".format(i+1)
            single_study_cols=[n,beta,se,eaf,"SNPID","_INDEX"]
            # Filter for valid studies: BETA not null, SE not null and > 0
            valid_mask = (
                ~sumstats_multi["BETA_{}".format(i+1)].isna() &
                ~sumstats_multi[se].isna() &
                (sumstats_multi[se] > 0)
            )
            to_use_sumstats = sumstats_multi.loc[valid_mask, single_study_cols].drop_duplicates(subset="_INDEX").set_index("_INDEX")
            sumstats_index = to_use_sumstats.index
            
            # BEAT and SE
            # Calculate random effects weights: 1 / (SE^2 + tau^2)
            # SE is already validated to be > 0
            weights_r = 1 / (to_use_sumstats[se]**2 + results_df.loc[sumstats_index,"_R2"])
            results_df.loc[sumstats_index,"_BETAW_SUM_R"]  += to_use_sumstats[beta] * weights_r
            results_df.loc[sumstats_index,"_W_SUM_R"]      += weights_r
            
            del to_use_sumstats
            del sumstats_index
            gc.collect()
            
        results_df.loc[variant_index_random,"BETA_RANDOM"] = results_df.loc[variant_index_random,"_BETAW_SUM_R"] / results_df.loc[variant_index_random,"_W_SUM_R"]
        results_df.loc[variant_index_random,"SE_RANDOM"] = np.sqrt(1/results_df.loc[variant_index_random,"_W_SUM_R"])
        results_df["Z_RANDOM"] = results_df["BETA_RANDOM"] / results_df["SE_RANDOM"]
        results_df["P_RANDOM"] = norm.sf(abs(results_df["Z_RANDOM"]))*2
        results_df = results_df.drop(columns=["_BETAW_SUM_R","_W_SUM_R"])

        gc.collect()
    ###########################################################################
    results_df = results_df.drop(columns=["_BETAW_SUM","_BETA2W_SUM","_W_SUM","_R2","_W2_SUM"]).sort_values(by=["CHR","POS"]).reset_index()
    gc.collect()

    return results_df.drop(columns=["_INDEX"])

def _init_result_df(sumstats: pd.DataFrame) -> pd.DataFrame:

    results_df = sumstats[["_INDEX","SNPID","CHR","POS","EA","NEA"]]
    # First deduplicate by _INDEX to handle any duplicate _INDEX values
    results_df = results_df.drop_duplicates(subset="_INDEX")
    
    # Then deduplicate by variant identity (CHR:POS:EA:NEA) to prevent
    # the same variant with different _INDEX from being counted multiple times
    # Always use CHR:POS:EA:NEA (more reliable than SNPID)
    variant_cols = ["CHR", "POS", "EA", "NEA"]
    if all(col in results_df.columns for col in variant_cols):
        results_df = results_df.drop_duplicates(subset=variant_cols, keep="first")
    
    results_df = results_df.set_index("_INDEX")

    results_df["N"] = 0 
    results_df["_BETAW_SUM"] = 0.0  
    results_df["_BETA2W_SUM"] = 0.0  
    results_df["_W_SUM"] = 0.0 
    results_df["_W2_SUM"] = 0.0
    results_df["_EA_N"] = 0.0
    results_df["_NEA_N"] = 0.0 
    results_df["N"] = 0 
    results_df["DIRECTION"] = ""
    results_df["BETA"] = 0.0 
    results_df["SE"] = 0.0 
    results_df["DOF"] = -1
    results_df["_R2"] = 0

    dtype_dict ={
        "_BETAW_SUM":"float64",
        "_EA_N":"float64",
        "_NEA_N":"float64",
        "_BETA2W_SUM":"float64",
        "_W_SUM":"float64",
        "BETA":"float64",
        "SE":"float64",
        "N":"Int64",
        "DOF":"Int64"
    }
    results_df=results_df.astype(dtype_dict)
    return results_df
