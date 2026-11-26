"""L2 ops: inverse-variance fixed- and random-effects meta-analysis of a wide multi-study table."""

from __future__ import annotations

from typing import TYPE_CHECKING

import pandas as pd

from gwaslab_agent.common.frames import to_polars
from gwaslab_agent.common.log import Log

if TYPE_CHECKING:
    import numpy as np
    import polars as pl

_META_BATCH_ROWS = 200_000

#: Columns added by the random-effects model.
RANDOM_EFFECTS_COLUMNS = ["BETA_RANDOM", "SE_RANDOM", "Z_RANDOM", "P_RANDOM"]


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
    Wide table with CHR, POS, EA, NEA and BETA_i, SE_i, N_i, EAF_i per study.
    Keeps SNPID when present, or rsID when that is the only identifier.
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
    ``random_effects``, the random-effects columns. N is ``Int64``, or float64 if an input N is fractional.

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
All estimates for a variant use the same studies with finite BETA and SE,
positive SE, and available N and EAF.

#### Heterogeneity

$$
\begin{aligned}
Q &= \sum_i w_i(b_i-b_F)^2 \\
I^2 &= \max\!\left(0,\frac{Q-(m-1)}{Q}\right)
\end{aligned}
$$

When $m\ge2$, `DOF` is $m-1$, and `P_HET` is $\Pr(\chi^2_{m-1}\ge Q)$.
The $I^2$ expression applies when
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
    import numpy as np
    import polars as pl

    identifier = next((column for column in ("SNPID", "rsID") if column in sumstats_multi), None)
    identity = ([identifier] if identifier is not None else []) + ["CHR", "POS", "EA", "NEA"]
    rows = _meta_row_order(sumstats_multi)
    count = len(sumstats_multi) if rows is None else len(rows)
    if count < len(sumstats_multi):
        log.write(f" -Removed {len(sumstats_multi) - count} duplicate variants before meta-analysis", verbose=True)

    statistic_names = ("BETA", "SE", "N", "EAF")
    study_columns = [[f"{name}_{i + 1}" for name in statistic_names] for i in range(nstudy)]
    data = sumstats_multi.loc[:, [c for cols in study_columns for c in cols]]
    log.write(f" -Iterating through {nstudy} datasets to compute statistics for fixed-effect model...")
    if random_effects:
        log.write(f" -Iterating through {nstudy} datasets to compute statistics for random-effects model...")

    # Write each batch into the final columns so the complete output only has to
    # be allocated once, even for a large wide table.
    output = {}
    for start in range(0, max(count, 1), _META_BATCH_ROWS):
        stop = min(start + _META_BATCH_ROWS, count)
        batch = data.iloc[start:stop] if rows is None else data.iloc[rows[start:stop].to_numpy()]
        # A row index also supplies the height for calls with zero studies.
        frame = _as_float64(to_polars(batch)) if study_columns else pl.DataFrame({"_ROW": np.arange(len(batch))})
        for series in _fit_meta(frame, study_columns, random_effects):
            values = series.to_numpy()
            if start == 0:
                output[series.name] = np.empty(count, dtype=values.dtype)
            output[series.name][start:stop] = values
    output["DOF"] = pd.array(output["DOF"], dtype="Int64", copy=False)
    output["N"] = _sample_size(output["N"])
    stats = pd.DataFrame(output, copy=False)
    identifiers = sumstats_multi.loc[:, identity]
    if rows is not None:
        identifiers = identifiers.iloc[rows.to_numpy()]
    return pd.concat([identifiers.reset_index(drop=True), stats], axis=1)


def _sample_size(n_sum: np.ndarray) -> pd.api.extensions.ExtensionArray | np.ndarray:
    """N as a count (Int64), or float64 when an input N is fractional (e.g. an effective N)."""
    import numpy as np

    with np.errstate(invalid="ignore"):
        whole = bool(np.all(np.isnan(n_sum) | (n_sum == np.round(n_sum))))
    return pd.array(n_sum, dtype="Int64", copy=False) if whole else n_sum


def _as_float64(frame: pl.DataFrame) -> pl.DataFrame:
    """Float columns as Float64: from Float32 inputs, weights, SE and P would stay float32 and
    tail probabilities below ~1e-38 would become 0."""
    import polars as pl

    return frame.with_columns(pl.col(pl.Float32).cast(pl.Float64))


def _meta_row_order(frame: pd.DataFrame) -> pl.Series | None:
    """Row order after retaining the first copy of each variant, or None for an ordered table."""
    import polars as pl

    positions = to_polars(frame.loc[:, ["CHR", "POS"]])
    chrom, pos = pl.col("CHR"), pl.col("POS")
    if positions.schema["CHR"].is_integer() and positions.schema["POS"].is_integer() and positions.select(
        (chrom.null_count() == 0) & (pos.null_count() == 0)
        & ((chrom > chrom.shift()) | ((chrom == chrom.shift()) & (pos > pos.shift()))).all()
    ).item():
        return None
    key_columns = ["CHR", "POS", "EA", "NEA"]
    return (
        positions.hstack(to_polars(frame.loc[:, ["EA", "NEA"]]))
        .with_row_index("_ROW")
        # Merge keeps incomplete variants separate because they cannot be matched.
        .with_columns(
            pl.when(pl.any_horizontal(pl.col(*key_columns).is_null())).then(pl.col("_ROW")).alias("_INCOMPLETE")
        )
        .unique(subset=[*key_columns, "_INCOMPLETE"], keep="first", maintain_order=True)
        .sort(["CHR", "POS"], nulls_last=True, maintain_order=True)
        .get_column("_ROW")
    )


def _fit_meta(frame: pl.DataFrame, study_columns: list[list[str]], random_effects: bool) -> pl.DataFrame:
    """Aggregate the eligible studies and evaluate tail probabilities for one batch."""
    import polars as pl
    from scipy.special import chdtrc, ndtr

    studies = [tuple(pl.col(c) for c in cols) for cols in study_columns]
    weights = [pl.col(f"_W_{i}") for i in range(len(studies))]
    eligibility = [
        beta.is_finite() & se.is_finite() & (se > 0) & n.is_not_null() & eaf.is_not_null()
        for beta, se, n, eaf in studies
    ]

    query = frame.lazy().with_columns(
        pl.when(valid).then(1 / se.pow(2)).alias(f"_W_{i}")
        for i, (valid, (_, se, _, _)) in enumerate(zip(eligibility, studies))
    )

    def total(expressions):
        return pl.sum_horizontal(pl.lit(0.0), *expressions)

    def eligible_total(expressions):
        return total(pl.when(w.is_not_null()).then(value) for w, value in zip(weights, expressions))

    direction = [
        pl.when(w.is_null()).then(pl.lit("?"))
        .when(beta > 0).then(pl.lit("+"))
        .when(beta < 0).then(pl.lit("-"))
        .otherwise(pl.lit("0"))
        for w, (beta, _, _, _) in zip(weights, studies)
    ]
    ea_n = eligible_total(n * eaf for _, _, n, eaf in studies)
    nea_n = eligible_total(n * (1 - eaf) for _, _, n, eaf in studies)
    query = query.with_columns(
        total(weights).alias("_W_SUM"),
        total(beta * w for w, (beta, _, _, _) in zip(weights, studies)).alias("_BETAW_SUM"),
        pl.sum_horizontal(pl.lit(0, dtype=pl.Int64), *[
            pl.when(w.is_not_null()).then(n) for w, (_, _, n, _) in zip(weights, studies)
        ]).alias("N"),
        (pl.sum_horizontal(pl.lit(-1, dtype=pl.Int64), *[w.is_not_null() for w in weights])).alias("DOF"),
        (pl.concat_str(direction) if direction else pl.lit("")).alias("DIRECTION"),
        (ea_n / (ea_n + nea_n)).alias("EAF"),
    )
    weight_sum = pl.col("_W_SUM")
    query = query.with_columns(
        (pl.col("_BETAW_SUM") / weight_sum).alias("BETA"),
        pl.when(weight_sum > 0).then((1 / weight_sum).sqrt()).alias("SE"),
    )

    beta, se, dof = pl.col("BETA"), pl.col("SE"), pl.col("DOF")
    q = pl.col("Q_HET")
    # Center the effects before squaring to avoid subtracting nearly equal sums.
    centered_q = eligible_total(((b - beta) / s).pow(2) for b, s, _, _ in studies)
    query = query.with_columns(
        (beta / se).alias("Z"),
        pl.when(dof == 0).then(0.0).when(dof > 0).then(centered_q).alias("Q_HET"),
    ).with_columns(
        pl.when(q == 0).then(0.0).otherwise(((q - dof) / q).clip(lower_bound=0.0)).alias("I2_HET"),
    )

    if random_effects:
        c = (weight_sum - total(w.pow(2) for w in weights) / weight_sum).fill_nan(None)
        query = query.with_columns(
            pl.when((c > 0) & (q.fill_nan(None) > dof)).then((q - dof) / c).otherwise(0.0).alias("_TAU2")
        )
        tau2 = pl.col("_TAU2")
        random_weights = [
            pl.when(w.is_not_null()).then(1 / (s.pow(2) + tau2))
            for w, (_, s, _, _) in zip(weights, studies)
        ]
        random_sum = total(random_weights)
        random_beta = total(b * w for (b, _, _, _), w in zip(studies, random_weights)) / random_sum
        query = query.with_columns(
            pl.when(tau2 > 0).then(random_beta).otherwise(beta).alias("BETA_RANDOM"),
            pl.when(tau2 > 0).then((1 / random_sum).sqrt()).otherwise(se).alias("SE_RANDOM"),
        ).with_columns((pl.col("BETA_RANDOM") / pl.col("SE_RANDOM")).alias("Z_RANDOM"))

    result_cols = ["N", "DIRECTION", "BETA", "SE", "DOF", "EAF", "Z", "Q_HET", "I2_HET"]
    if random_effects:
        result_cols += RANDOM_EFFECTS_COLUMNS[:-1]
    result = query.select(*result_cols).collect()

    def p_value(col):
        return 2 * ndtr(-result[col].abs().to_numpy())

    # chdtrc returns NaN for nonpositive degrees of freedom. Send a null in
    # those rows to also match the handling of a single contributing study.
    het_dof = result.select(pl.when(dof > 0).then(dof).cast(pl.Float64)).to_series().to_numpy()
    result.insert_column(result.get_column_index("Z") + 1, pl.Series("P", p_value("Z")))
    result.insert_column(result.get_column_index("Q_HET") + 1, pl.Series(
        "P_HET", chdtrc(het_dof, result["Q_HET"].to_numpy())
    ))
    if random_effects:
        result = result.with_columns(pl.Series("P_RANDOM", p_value("Z_RANDOM")))
    return result
