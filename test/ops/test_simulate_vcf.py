"""Panel matching, missing calls and the LD model of the sumstats simulator on a small written VCF.

Expected values are computed here from the genotype arrays written to the VCF, without
GWASLab code: EA dosage of the matched ALT, mean imputation of missing calls, per-variant
standardization, ``R = X^T X / n`` per chromosome and ``E[Z] = sqrt(N) R beta``.
"""

import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm

from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.ops.simulate import simulate_sumstats_region
from gwaslab_agent.ops.simulate_vcf import _get_standardized_genotypes_for_block, _read_vcf_variants

N_SAMPLES = 300
N_GWAS = 10_000


def _haplotype_blocks(rng, n_variants, p=0.3, switch=0.15):
    """Correlated haplotypes along a chromosome: (n_samples, 2) allele arrays per variant."""
    hap = rng.random((N_SAMPLES, 2)) < p
    out = []
    for _ in range(n_variants):
        hap = np.where(rng.random((N_SAMPLES, 2)) < switch, rng.random((N_SAMPLES, 2)) < p, hap)
        out.append(hap.astype(int))
    return out


def _build_records(seed=7):
    """Records (chrom, pos, ref, alts, gt) with gt (n_samples, 2) allele indices, -1 = missing."""
    rng = np.random.default_rng(seed)
    records = []
    for chrom in ("1", "2"):
        for j, gt in enumerate(_haplotype_blocks(rng, 12)):
            records.append((chrom, 1000 * (j + 1), "A", ["G"], gt))
    # chr1:5000 has half of its calls missing
    gt = records[4][4].copy()
    gt[::2] = -1
    records[4] = records[4][:4] + (gt,)
    # chr1:20000 is a split multi-allelic site: two records with their own genotypes
    records.append(("1", 20000, "A", ["G"], (rng.random((N_SAMPLES, 2)) < 0.3).astype(int)))
    records.append(("1", 20000, "A", ["T"], (rng.random((N_SAMPLES, 2)) < 0.4).astype(int)))
    # chr1:21000 is an unsplit multi-allelic record A>G,C
    records.append(("1", 21000, "A", ["G", "C"], rng.choice([0, 1, 2], size=(N_SAMPLES, 2), p=[0.5, 0.3, 0.2])))
    # chr2:30000 is monomorphic in the panel although INFO/AF says otherwise
    records.append(("2", 30000, "C", ["T"], np.zeros((N_SAMPLES, 2), dtype=int)))
    return records


def _write_vcf(path, records):
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=1,length=1000000>", "##contig=<ID=2,length=1000000>",
             '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">',
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
             + "\t".join(f"s{i}" for i in range(N_SAMPLES))]
    for chrom, pos, ref, alts, gt in records:
        called = gt[gt >= 0]
        af = [max(float(np.mean(called == k)), 0.2) for k in range(1, len(alts) + 1)]
        calls = ["|".join("." if a < 0 else str(a) for a in row) for row in gt]
        lines.append(f"{chrom}\t{pos}\t{chrom}_{pos}_{'_'.join(alts)}\t{ref}\t{','.join(alts)}\t.\tPASS\t"
                     f"AF={','.join(f'{x:.4f}' for x in af)}\tGT\t" + "\t".join(calls))
    path.write_text("\n".join(lines) + "\n")
    return str(path)


@pytest.fixture(scope="module")
def panel(tmp_path_factory):
    records = _build_records()
    path = _write_vcf(tmp_path_factory.mktemp("panel") / "panel.vcf", records)
    lookup = {(c, p, ref, alt): (gt, k) for c, p, ref, alts, gt in records for k, alt in enumerate(alts, 1)}
    return path, lookup


def _expected_x(lookup, rows):
    """Standardized dosages (n_samples, n_rows) of the given (CHR, POS, NEA, EA) rows."""
    cols = []
    for chrom, pos, nea, ea in rows:
        gt, k = lookup[(str(chrom), int(pos), nea, ea)]
        dose = np.where((gt < 0).any(axis=1), np.nan, (gt == k).sum(axis=1)).astype(float)
        dose = np.where(np.isnan(dose), np.nanmean(dose), dose)
        cols.append((dose - dose.mean()) / dose.std())
    return np.column_stack(cols)


def _rows(table):
    return list(table[["CHR", "POS", "NEA", "EA"]].itertuples(index=False, name=None))


def _simulate(path, **kwargs):
    args = dict(region=None, n_samples=N_GWAS, use_info=False, info_mean=1.0, info_sd=0.0, maf_min=0.0,
                seed=1, log=Log(verbose=False))
    args.update(kwargs)
    return simulate_sumstats_region(path, **args)


def _causal_rows(table, keys):
    return [int(np.flatnonzero((table["CHR"] == c) & (table["POS"] == p) & (table["EA"] == ea))[0])
            for c, p, ea in keys]


def _expected_mean_z(table, lookup, beta):
    """sqrt(N_eff) R_c beta_c per chromosome, from the written genotypes."""
    expected = np.zeros(len(table))
    for chrom in table["CHR"].unique():
        rows = np.flatnonzero((table["CHR"] == chrom).to_numpy() & (table["POS"] != 30000).to_numpy())
        X = _expected_x(lookup, [_rows(table)[i] for i in rows])
        R = X.T @ X / N_SAMPLES
        expected[rows] = np.sqrt(table["N_EFF"].to_numpy()[rows]) * (R @ beta[rows])
    return expected


CAUSALS = [("1", 20000, "T"), ("1", 21000, "G"), ("1", 21000, "C"), ("1", 5000, "G"), ("2", 3000, "G")]


def test_region_none_matches_alleles_per_chromosome(panel):
    """No noise: Z equals sqrt(N) R beta with R per chromosome from (POS, REF, ALT)-matched dosages."""
    path, lookup = panel
    table, _ = _simulate(path, n_causal=0)
    assert table.groupby("CHR").size().to_dict() == {"1": 16, "2": 13}
    idx = _causal_rows(table, CAUSALS)
    beta = np.zeros(len(table))
    beta[idx] = [0.03, -0.02, 0.035, 0.025, 0.04]
    out, causal_ids = _simulate(path, causal_idx=idx, causal_beta=beta[idx], lambda_gc=0.0)
    assert sorted(causal_ids) == sorted(["1_20000_T", "1_21000_G_C", "1_21000_G_C", "1_5000_G", "2_3000_G"])
    np.testing.assert_allclose(out["Z"].to_numpy(), _expected_mean_z(out, lookup, beta), rtol=1e-9, atol=1e-12)
    # chromosome 2 shares positions with chromosome 1 but gets its own genotypes
    z1 = out.loc[out["CHR"] == "1"].set_index("POS")["Z"]
    z2 = out.loc[out["CHR"] == "2"].set_index("POS")["Z"]
    shared = z2.index.intersection(z1.index)
    assert len(shared) == 12 and not np.allclose(z1[shared], z2[shared])


def test_unmatched_or_monomorphic_variant_gets_null_statistics(panel):
    path, _ = panel
    out, _ = _simulate(path, n_causal=0)
    mono = out.loc[(out["CHR"] == "2") & (out["POS"] == 30000)].iloc[0]
    assert (mono["Z"], mono["BETA"], mono["P"]) == (0.0, 0.0, 1.0)
    assert (out.drop(mono.name)["Z"] != 0).all()


def test_split_and_unsplit_multiallelic_dosages(panel):
    """Each split record keeps its own genotypes; an unsplit record gives one row per ALT."""
    path, lookup = panel
    log = Log(verbose=False)
    df = _read_vcf_variants(path, region=("1", 19000, 21000), log=log)
    X, _, idx = _get_standardized_genotypes_for_block(path, df, 0, df.height, log=log)
    rows = _rows(df.to_pandas())
    np.testing.assert_allclose(X, _expected_x(lookup, [rows[i] for i in idx]), atol=1e-12)
    assert sorted(rows[i][3] for i in idx) == ["C", "G", "G", "T"]


def test_missing_calls_are_mean_imputed(panel):
    """A missing call is not REF/REF: it is imputed with the observed mean, so diag(R) = 1."""
    path, lookup = panel
    log = Log(verbose=False)
    df = _read_vcf_variants(path, region=("1", 4000, 6000), log=log)
    X, _, idx = _get_standardized_genotypes_for_block(path, df, 0, df.height, log=log)
    np.testing.assert_allclose(X, _expected_x(lookup, _rows(df.to_pandas())), atol=1e-12)
    np.testing.assert_allclose(np.diag(X.T @ X) / N_SAMPLES, 1.0, atol=1e-12)
    gt = lookup[("1", 5000, "A", "G")][0]
    missing = (gt < 0).any(axis=1)
    np.testing.assert_allclose(X[missing, list(idx).index(1)], 0.0, atol=1e-12)


def test_binary_liability_mean_uses_prevalence(panel):
    """trait_model='liability': causal mean is sqrt(N_eff) R beta phi(t_K)/(2K(1-K))."""
    path, lookup = panel
    base, _ = _simulate(path, n_causal=0)
    idx = _causal_rows(base, [("2", 3000, "G")])
    beta = np.zeros(len(base))
    beta[idx] = 0.03
    out, _ = _simulate(path, trait="binary", n_case=2000, n_ctrl=8000, trait_model="liability",
                       prevalence=0.01, causal_idx=idx, causal_beta=[0.03], lambda_gc=0.0)
    np.testing.assert_allclose(out["N_EFF"], 4 / (1 / 2000 + 1 / 8000))
    factor = norm.pdf(norm.isf(0.01)) / (2 * 0.01 * 0.99)
    assert factor == pytest.approx(1.346, abs=1e-3)
    np.testing.assert_allclose(out["Z"].to_numpy(), factor * _expected_mean_z(out, lookup, beta),
                               rtol=1e-9, atol=1e-12)
    np.testing.assert_allclose(out["SE"], 1 / np.sqrt(out["N_EFF"]))


def test_binary_n_drop_keeps_counts_consistent(panel):
    path, _ = panel
    out, _ = _simulate(path, trait="binary", n_case=3000, n_ctrl=7000, n_drop_rate=0.5, seed=3)
    dropped = out["N"] < 10_000
    assert dropped.any()
    assert (out["N"] == out["N_CASE"] + out["N_CONTROL"]).all()
    # N is rounded to whole samples; N_EFF keeps the unrounded multiplier
    np.testing.assert_allclose(out["N_EFF"] / out["N"], 4 / (1 / 3000 + 1 / 7000) / 10_000, rtol=2e-4)


def test_argument_errors(panel):
    path, _ = panel
    with pytest.raises(UsageError):
        _simulate(path, thin=1.5)
    with pytest.raises(UsageError):
        _simulate(path, trait="binary")
    with pytest.raises(UsageError):
        _simulate(path, trait="binary", n_case=10, n_ctrl=10, trait_model="liability", prevalence=1.5)
    with pytest.raises(UsageError):
        _simulate(path, causal_idx=[0, 1], causal_beta=[0.1])
    with pytest.raises(InputError):
        _simulate(path, maf_min=0.49, maf_max=0.5)


@pytest.mark.slow
def test_z_moments_match_ld_model(panel):
    """Over seeds, mean(Z) = sqrt(N) R beta and Cov(Z) = (lambda^2 + sigma^2) R (4 SE)."""
    path, lookup = panel
    base, _ = _simulate(path, n_causal=0)
    keep = ((base["CHR"] == "2") & (base["POS"] != 30000)).to_numpy()
    idx = _causal_rows(base, [("2", 3000, "G"), ("2", 9000, "G")])
    beta = np.zeros(len(base))
    beta[idx] = [0.03, -0.02]
    reps = 150
    Z = np.array([_simulate(path, causal_idx=idx, causal_beta=beta[idx], lambda_gc=1.2, sigma_strat=0.5,
                            seed=s)[0]["Z"].to_numpy()[keep] for s in range(reps)])
    X = _expected_x(lookup, [r for r, k in zip(_rows(base), keep) if k])
    R = X.T @ X / N_SAMPLES
    mean_se = Z.std(axis=0, ddof=1) / np.sqrt(reps)
    assert np.all(np.abs(Z.mean(axis=0) - np.sqrt(N_GWAS) * R @ beta[keep]) < 4 * mean_se)
    target = (1.2 ** 2 + 0.5 ** 2) * R
    cov_se = np.sqrt((np.outer(np.diag(target), np.diag(target)) + target ** 2) / reps)
    assert np.all(np.abs(np.cov(Z.T) - target) < 4 * cov_se)


def test_public_entry_region_none(panel):
    import gwaslab_agent as gl

    path, _ = panel
    obj = gl.simulate_sumstats_region(path, n_samples=N_GWAS, n_causal=1, maf_min=0.0, seed=2, verbose=False)
    assert obj.data.groupby("CHR").size().to_dict() == {1: 16, 2: 13}


def test_unsplit_multiallelic_record_gives_one_row_per_alt(tmp_path):
    """REF C, ALT A,T: one row per ALT with its own AF; dosage counts that ALT only."""
    gt = np.array([[0, 1], [1, 2], [2, 2], [0, 0], [1, 1], [0, 2], [1, 0], [2, 0]])
    records = [("1", 100, "G", ["A"], np.array([[0, 1], [1, 1], [0, 0], [0, 1], [1, 0], [0, 0], [1, 1], [0, 1]])),
               ("1", 200, "C", ["A", "T"], gt)]
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=1,length=1000000>",
             '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">',
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(f"s{i}" for i in range(8))]
    afs = {100: "0.5", 200: "0.3125,0.3125"}
    for chrom, pos, ref, alts, calls in records:
        lines.append(f"{chrom}\t{pos}\tv{pos}\t{ref}\t{','.join(alts)}\t.\tPASS\tAF={afs[pos]}\tGT\t"
                     + "\t".join(f"{a}|{b}" for a, b in calls))
    path = tmp_path / "multi.vcf"
    path.write_text("\n".join(lines) + "\n")
    log = Log(verbose=False)
    df = _read_vcf_variants(str(path), log=log).to_pandas()
    assert _rows(df) == [("1", 100, "G", "A"), ("1", 200, "C", "A"), ("1", 200, "C", "T")]
    # Per-ALT AF from INFO; written so that it equals the allele count / 16 haplotypes
    np.testing.assert_allclose(df["EAF"], [0.5, 5 / 16, 5 / 16])
    assert df["SNPID"].tolist() == ["v100", "v200", "v200"]
    dosage = np.array([[1, 2, 0, 1, 1, 0, 2, 1],    # copies of A at 100
                       [1, 1, 0, 0, 2, 0, 1, 0],    # copies of A (allele 1) at 200
                       [0, 1, 2, 0, 0, 1, 0, 1]],   # copies of T (allele 2) at 200
                      dtype=float).T
    expected = (dosage - dosage.mean(axis=0)) / dosage.std(axis=0)
    X, p, idx = _get_standardized_genotypes_for_block(str(path), df, 0, len(df), log=log)
    assert idx.tolist() == [0, 1, 2]
    np.testing.assert_allclose(X, expected, atol=1e-12)
    np.testing.assert_allclose(p, [0.5, 5 / 16, 5 / 16])
    # Noiseless Z with one causal ALT T: sqrt(N) R beta, R from the hand-written dosages
    out, causal = simulate_sumstats_region(str(path), region=None, n_samples=N_GWAS, use_info=False,
                                           info_mean=1.0, info_sd=0.0, maf_min=0.0, seed=1, causal_idx=[2],
                                           causal_beta=[0.05], lambda_gc=0.0, log=log)
    assert causal == ["v200"] and _rows(out) == _rows(df)
    R = expected.T @ expected / 8
    np.testing.assert_allclose(out["Z"], np.sqrt(out["N_EFF"]) * (R @ [0, 0, 0.05]), rtol=1e-9)
