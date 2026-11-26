"""Low-memory conditional and joint analysis using a PLINK reference panel."""

from __future__ import annotations

import numpy as np
import pandas as pd

from gwaslab_agent.algorithm.conditional.cojo import (
    CojoStatistics,
    conditional_cojo,
    fit_cojo,
    phenotype_variance,
    wald_p,
)
from gwaslab_agent.algorithm.core.genotypes import center_hardcalls, genotype_moments
from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.io.genotypes import open_genotypes
from gwaslab_agent.schema.chromosomes import Chromosomes

_EFFECTS = ["BETA", "SE", "EAF", "N"]


def _batches(indices, size):
    for start in range(0, len(indices), size):
        yield indices[start:start + size]


def _match_panel(sumstats, panel, species, log):
    ids = [col for col in ("SNPID", "rsID") if col in sumstats]
    if not ids:
        raise InputError("COJO needs SNPID or rsID to match the PLINK reference")
    effects = sumstats[_EFFECTS].apply(pd.to_numeric, errors="coerce").astype("float64")
    eligible = (np.isfinite(effects).all(axis=1) & effects["SE"].gt(0)
                & effects["EAF"].between(0, 1, inclusive="neither") & effects["N"].ge(10))
    effects = effects.loc[eligible]
    if effects.empty:
        raise InputError("COJO has no valid summary rows for estimating phenotypic variance")
    vp = phenotype_variance(*(effects[col].to_numpy(dtype=float) for col in _EFFECTS))
    if not np.isfinite(vp) or vp <= 0:
        raise InputError("COJO could not estimate a positive phenotypic variance")

    ref = panel.loc[panel["CHR"].isin(int(c) for c in Chromosomes(species).autosomes)
                    & panel["POS"].gt(0)
                    & panel["ID"].notna() & panel["ID"].ne("")
                    & panel["COUNTED_ALLELE"].notna() & panel["OTHER_ALLELE"].notna()
                    & panel["COUNTED_ALLELE"].ne(panel["OTHER_ALLELE"]), [
                        "ID", "CHR", "POS", "COUNTED_ALLELE", "OTHER_ALLELE",
                    ]].copy()
    ref["REFERENCE_ROW"] = ref.index.to_numpy()
    summary = sumstats.loc[eligible, ["EA", "NEA", *ids]].copy()
    for coord in ("CHR", "POS"):
        if coord in sumstats:
            summary[f"STUDY_{coord}"] = pd.to_numeric(sumstats.loc[eligible, coord], errors="coerce")
    id_set = pd.Index(ref["ID"])
    selected_id = summary[ids[0]].astype("string")
    if len(ids) == 2:
        alternate_id = summary[ids[1]].astype("string")
        primary_match = selected_id.isin(id_set)
        if (primary_match & alternate_id.isin(id_set) & selected_id.ne(alternate_id)).any():
            raise InputError("SNPID and rsID identify different variants in the COJO reference")
        selected_id = selected_id.where(primary_match, alternate_id)
    summary["ID"] = selected_id
    summary[_EFFECTS] = effects
    matches = ref.merge(summary, on="ID", sort=False, how="inner")
    direct = (matches["EA"].eq(matches["COUNTED_ALLELE"]) & matches["NEA"].eq(matches["OTHER_ALLELE"]))
    flipped = (matches["NEA"].eq(matches["COUNTED_ALLELE"]) & matches["EA"].eq(matches["OTHER_ALLELE"]))
    keep = direct | flipped
    for coord in ("CHR", "POS"):
        declared = f"STUDY_{coord}"
        if declared in matches:
            keep &= matches[declared].isna() | matches[declared].eq(matches[coord])
    matches["FLIP"] = flipped
    matches = matches.loc[keep].sort_values("REFERENCE_ROW", kind="stable").reset_index(drop=True)
    if matches["ID"].duplicated().any():
        raise InputError("COJO reference matches contain duplicate SNP IDs")
    if matches.empty:
        raise InputError("No COJO variants match the PLINK reference by ID and allele pair")
    log.write(f" -COJO: {len(effects):,} valid GWAS rows, {len(matches):,} matched autosomal variants.")
    return matches, vp


class _ReferenceCovariance:
    """Read centered batches and compute covariance inside the COJO distance window."""

    def __init__(self, read, variants, means, usable, window_bp, batch_size, sample_count):
        self.read = read
        self.ref_rows = variants["REFERENCE_ROW"].to_numpy(dtype=np.int64)
        self.flip = variants["FLIP"].to_numpy(dtype=bool)
        self.chr = variants["CHR"].to_numpy(dtype=np.int64)
        self.pos = variants["POS"].to_numpy(dtype=np.int64)
        self.means = means
        self.window = window_bp
        self.batch_size = batch_size
        self.sample_count = sample_count
        self.by_chromosome = {}
        for chrom in np.unique(self.chr):
            indices = np.flatnonzero((self.chr == chrom) & usable)
            indices = indices[np.argsort(self.pos[indices], kind="stable")]
            self.by_chromosome[chrom] = indices, self.pos[indices]

    def _centered(self, indices):
        calls = self.read(self.ref_rows[indices])
        values = center_hardcalls(calls, self.means[indices])
        values[self.flip[indices]] *= -1
        return values

    def _near(self, rows, cols):
        return ((self.chr[rows, None] == self.chr[cols])
                & (np.abs(self.pos[rows, None] - self.pos[cols]) < self.window))

    def cross(self, rows, cols):
        result = np.zeros((len(rows), len(cols)))
        for start in range(0, len(rows), self.batch_size):
            row_slice = slice(start, start + self.batch_size)
            left = rows[row_slice]
            mask = self._near(left, cols)
            used_rows = np.flatnonzero(mask.any(axis=1))
            used_cols = np.flatnonzero(mask.any(axis=0))
            if used_rows.size == 0:
                continue
            x = self._centered(left[used_rows])
            for batch in _batches(used_cols, self.batch_size):
                y = self._centered(cols[batch])
                covariance = (x @ y.T) / self.sample_count
                result[row_slice][np.ix_(used_rows, batch)] = covariance * mask[np.ix_(used_rows, batch)]
        return result

    def column(self, snp):
        indices, positions = self.by_chromosome[self.chr[snp]]
        lower = positions.searchsorted(self.pos[snp] - self.window, side="right")
        upper = positions.searchsorted(self.pos[snp] + self.window, side="left")
        rows = np.sort(indices[lower:upper])
        values = np.empty(len(rows))
        x = self._centered(np.array([snp]))[0]
        for start in range(0, len(rows), self.batch_size):
            stop = start + self.batch_size
            values[start:stop] = (self._centered(rows[start:stop]) @ x) / self.sample_count
        return rows, values


def _scan_fixed(stats, ld, fixed, collinear):
    if (stats.ref_variance[fixed] == 0).any():
        raise InputError("COJO conditioning SNPs must vary in the LD reference")
    covariance = ld.cross(fixed, fixed)
    np.fill_diagonal(covariance, stats.ref_variance[fixed])
    model = fit_cojo(stats, fixed, covariance, collinear)
    if model is None:
        raise InputError("COJO conditioning SNPs are singular or exceed the collinearity threshold")
    candidates = np.setdiff1d(np.arange(len(stats.beta)), fixed, assume_unique=True)
    result = np.full((len(candidates), 3), np.nan)
    for start in range(0, len(candidates), ld.batch_size):
        batch = candidates[start:start + ld.batch_size]
        valid = np.flatnonzero(stats.ref_variance[batch] > 0)
        if valid.size:
            tested = batch[valid]
            result[start + valid] = conditional_cojo(stats, model, tested, ld.cross(tested, fixed), collinear)
    return candidates, result


def _column_at(column, indices):
    rows, values = column
    positions = np.searchsorted(rows, indices)
    bounded = np.minimum(positions, len(rows) - 1)
    return np.where(rows[bounded] == indices, values[bounded], 0)


def _stepwise(stats, ld, score, sig_level, collinear, log):
    active = stats.ref_variance > 0
    selected = np.empty(0, dtype=np.int64)
    covariance = np.empty((0, 0))
    columns = {}
    model = None

    while active.any():
        if model is None:
            lead = int(np.argmax(np.where(active, score, -np.inf)))
            if stats.marginal_p[lead] >= sig_level:
                break
            selected = np.array([lead])
            covariance = np.array([[stats.ref_variance[lead]]])
            model = fit_cojo(stats, selected, covariance, collinear)
            active[lead] = False
            if model is None:
                raise InputError("COJO could not fit the initial SNP")
            columns[lead] = ld.column(lead)
            continue

        correction = np.zeros(len(score))
        for snp, effect in zip(selected, model.beta_joint, strict=True):
            rows, values = columns[snp]
            scaled = stats.weighted_covariance(values[:, None], rows, np.array([snp]))[:, 0]
            correction[rows] += scaled * effect
        candidates = np.flatnonzero(active)
        diag = stats.diagonal(candidates)
        se = np.sqrt(stats.phenotype_variance / diag)
        p = wald_p(stats.beta[candidates] - correction[candidates] / diag, se)
        significant = (p < sig_level) & (se**2 > 1e-10 * stats.phenotype_variance)
        candidates = candidates[significant][np.argsort(p[significant], kind="stable")]
        for candidate in candidates:
            new = np.array([candidate])
            cross = np.concatenate([_column_at(columns[snp], new) for snp in selected])
            variance = stats.ref_variance[new]
            if model.multiple_r2(cross[None, :], variance)[0] >= collinear:
                continue
            active[candidate] = False
            proposed = np.append(selected, candidate)
            order = np.argsort(proposed, kind="stable")
            augmented = np.empty((len(proposed), len(proposed)))
            augmented[:-1, :-1] = covariance
            augmented[-1, :-1] = augmented[:-1, -1] = cross
            augmented[-1, -1] = variance[0]
            proposed, augmented = proposed[order], augmented[np.ix_(order, order)]
            next_model = fit_cojo(stats, proposed, augmented, collinear)
            if next_model is not None:
                selected, covariance, model = proposed, augmented, next_model
                columns[candidate] = ld.column(candidate)
                if sig_level <= 1e-3:
                    selected, covariance, model = _eliminate(
                        stats, selected, covariance, model, columns, sig_level, collinear)
                break
        else:
            break

    if sig_level > 1e-3:
        selected, _, model = _eliminate(stats, selected, covariance, model, columns, sig_level, collinear)
    log.write(f" -COJO stepwise selection retained {len(selected):,} SNPs.")
    if model is None:
        return selected, np.empty((0, 3))
    return selected, np.column_stack((model.beta_joint, model.se_joint, model.p_joint))


def _eliminate(stats, selected, covariance, model, columns, sig_level, collinear):
    while model is not None:
        p = model.p_joint
        worst = int(np.argmax(p))
        if p[worst] <= sig_level:
            break
        del columns[selected[worst]]
        keep = np.arange(len(selected)) != worst
        selected, covariance = selected[keep], covariance[np.ix_(keep, keep)]
        model = fit_cojo(stats, selected, covariance, collinear, check_pivots=False) if selected.size else None
    return selected, covariance, model


def run_cojo(sumstats, *, bfile, pfile, condition_on, cojo_slct, sig_level, window_kb, collinear,
             diff_freq, batch_size, species, build, log):
    """Match and analyze one GWAS using bounded batches of PLINK hardcalls."""
    if (bfile is None) == (pfile is None):
        raise UsageError("COJO requires exactly one of bfile or pfile")
    if bool(condition_on) == cojo_slct:
        raise UsageError("Specify exactly one of condition_on or cojo_slct")
    if not (0 < sig_level < 1 and 0 < collinear < 1 and 0 < diff_freq <= 1
            and window_kb > 0 and batch_size > 0):
        raise UsageError("COJO thresholds, LD window or batch size are outside their valid range")
    dataset = open_genotypes(bfile if bfile is not None else pfile, format="bed" if bfile is not None else "pgen",
                             species=species, build=None if build == "99" else build)
    matched, vp = _match_panel(sumstats, dataset.variant_table.data, species, log)
    ref_rows = matched["REFERENCE_ROW"].to_numpy(dtype=np.int64)
    with dataset.open_genotype_reader() as reader:
        means = np.empty(len(matched))
        variances = np.empty(len(matched))
        sample_count = reader.sample_count
        if sample_count < 2:
            raise InputError("COJO requires at least two reference samples")
        for start in range(0, len(matched), batch_size):
            stop = start + batch_size
            counts = reader.count(ref_rows[start:stop])
            means[start:stop], variances[start:stop] = genotype_moments(counts, sample_count)
        ref_eaf = np.where(matched["FLIP"], 2 - means, means) / 2
        stats = CojoStatistics.from_effects(
            matched["BETA"].to_numpy(dtype=float), matched["SE"].to_numpy(dtype=float),
            matched["EAF"].to_numpy(dtype=float), variances, vp,
        )
        keep = ((np.abs(ref_eaf - matched["EAF"].to_numpy(dtype=float)) < diff_freq)
                & np.isfinite(stats.effective_n) & (stats.effective_n > 0))
        log.write(f" -COJO: {np.count_nonzero(~keep):,} matched variants excluded by frequency or effective N.")
        if not keep.any():
            raise InputError("No COJO variants remain after frequency and effective N checks")
        matched = matched.loc[keep].reset_index(drop=True)
        stats = CojoStatistics(stats.beta[keep], stats.marginal_p[keep], stats.effective_n[keep],
                               stats.study_variance[keep], stats.ref_variance[keep], vp)
        ld = _ReferenceCovariance(reader.read, matched, means[keep], stats.ref_variance > 0,
                                  window_kb * 1_000, batch_size, sample_count)
        if cojo_slct:
            score = np.abs(stats.beta / matched["SE"].to_numpy(dtype=float))
            indices, estimates = _stepwise(stats, ld, score, sig_level, collinear, log)
            suffix = "JOINT"
        else:
            fixed = pd.Index(matched["ID"]).get_indexer(pd.Index(condition_on).unique())
            if (fixed < 0).any():
                missing = pd.Index(condition_on).unique()[fixed < 0].tolist()
                raise InputError(f"COJO conditioning SNPs missing from the eligible reference matches: {missing}")
            indices, estimates = _scan_fixed(stats, ld, np.sort(fixed), collinear)
            suffix = "COND"

    result = matched.iloc[indices][["ID", "CHR", "POS", "EA", "NEA", "EAF", "BETA", "SE", "N"]]
    result = result.rename(columns={"ID": "SNPID"}).reset_index(drop=True)
    result["P"] = stats.marginal_p[indices]
    result["EAF_REF"] = ref_eaf[keep][indices]
    result["N_COJO"] = stats.effective_n[indices]
    result[[f"BETA_{suffix}", f"SE_{suffix}", f"P_{suffix}"]] = estimates
    return result
