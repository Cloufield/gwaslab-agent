"""Reproduce the additional calculations documentation with local fixtures."""

from __future__ import annotations

from importlib.util import find_spec
from io import StringIO
from math import erfc, exp, log, pi, sqrt
from pathlib import Path
from statistics import NormalDist
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
import pysam

import gwaslab as gl
from gwaslab.algorithm.core.power import or_to_rr
from gwaslab.algorithm.finemapping.winners_curse import winners_curse_correct
from gwaslab.algorithm.population.fst import fst_from_allele_frequencies
from gwaslab.analysis.prs import _combine_all_chr_prs
from gwaslab.common.log import Log, log_to
from gwaslab.ops.abf_finemapping import make_credible_set
from gwaslab.ops.simulate_ld import _simulate_z_from_panel
from gwaslab.ops.simulate_variants import _convert_z_to_sumstats
from gwaslab.schema.ancestry import SUB_POPS, SUPER_POPS


def assert_close(actual, expected, *, atol=1e-12, rtol=1e-11):
    np.testing.assert_allclose(actual, expected, atol=atol, rtol=rtol)


def study(**columns):
    return gl.Sumstats(pd.DataFrame(columns), fmt="gwaslab", build="19", verbose=False)


def winner_correction():
    observed, se, alpha = .3, .05, 5e-8
    normal = NormalDist()
    cutoff = -normal.inv_cdf(alpha / 2)

    def conditional_mean(beta):
        z = beta / se
        density_difference = (exp(-.5 * (z-cutoff)**2) - exp(-.5 * (z+cutoff)**2)) / sqrt(2*pi)
        tail = .5 * (erfc((cutoff-z)/sqrt(2)) + erfc((cutoff+z)/sqrt(2)))
        return beta + se * density_difference / tail

    lo, hi = 0., observed
    for _ in range(60):
        middle = (lo + hi) / 2
        if conditional_mean(middle) < observed:
            lo = middle
        else:
            hi = middle
    expected = (lo + hi) / 2
    assert_close(winners_curse_correct(np.array([observed, -observed]), np.array([se, se])),
                 [expected, -expected], rtol=1e-9)
    ss = study(SNPID=["v1"], CHR=[1], POS=[1000], EA=["G"], NEA=["A"],
               BETA=[observed], SE=[se], P=[erfc(6/sqrt(2))])
    result = ss.get_lead(wc_correction=True, verbose=False)
    assert_close(result.BETA_WC, [expected], rtol=1e-9)
    print(f"Winner's curse: ±{expected:.12f}")
    with np.errstate(invalid="ignore"):
        try:
            winners_curse_correct(observed, se, sig_level=1e-20)
        except ValueError as exc:
            print(f"Winner's curse at alpha=1e-20: {exc}")


def write_panel(path):
    rows = [(1000, "A", "G", ".25", [0, 0, 0, 0, 1, 2]),
            (2000, "A", "C", ".5", [0, 0, 1, 1, 2, 2]),
            (3000, "C", "T", ".5", [2, 2, 1, 1, 0, 0])]
    source = path / "panel.vcf"
    with source.open("w", encoding="utf-8") as stream:
        stream.write('##fileformat=VCFv4.2\n##contig=<ID=1,length=100000>\n'
                     '##INFO=<ID=AF,Number=A,Type=Float,Description="ALT frequency">\n'
                     '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                     '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'
                     's1\ts2\ts3\ts4\ts5\ts6\n')
        for pos, ref, alt, af, dosage in rows:
            genotypes = "\t".join(["0/0", "0/1", "1/1"][count] for count in dosage)
            stream.write(f"1\t{pos}\tv{pos}\t{ref}\t{alt}\t.\tPASS\tAF={af}\tGT\t{genotypes}\n")
    panel = path / "panel.vcf.gz"
    pysam.tabix_compress(str(source), str(panel))
    pysam.tabix_index(str(panel), preset="vcf")
    return panel


def frequency_and_ess(panel):
    ss = study(EAF=[.8, .2, np.nan])
    assert_close(ss.fill_data(cols=["MAF"], verbose=False).data.MAF, [.2, .2, np.nan])
    ss = study(CHR=[1, 1, 1], POS=[1000, 1000, 1100], EA=["A", "G", "A"],
               NEA=["G", "A", "G"], MAF=[.2, .2, .2])
    ss.fix_chr(verbose=False).fix_pos(verbose=False)
    out = ss.fill_data(cols=["EAF"], ref_path=panel, verbose=False).data
    assert_close(out.EAF, [.8, .2, np.nan])
    ss = study(N_CASE=[4000, 1000, 5000], N_CONTROL=[6000, 9000, 5000])
    assert_close(ss.get_ess(verbose=False).data.N_EFF, [9600, 3600, 10000])
    ss = study(N_CASE=[0], N_CONTROL=[1000])
    with np.errstate(divide="ignore"):
        assert_close(ss.get_ess(verbose=False).data.N_EFF, [0])
    print("Allele frequency: MAF 0.2, oriented EAF [0.8, 0.2, NaN]; N_EFF [9600, 3600, 10000]")


def heritability_and_power():
    assert_close(gl.h2_obs_to_liab(.2, p_sample=.5, k_pop=.5, se_obs=.05), [.1*pi, .025*pi])
    assert_close(or_to_rr(2., .1), 2/1.1)
    expected_p = .5 * erfc(4/sqrt(2))
    for effect in (-.2, .2):
        assert_close(gl.h2_se_to_p(effect, h2_se=.05), expected_p)
    normal = NormalDist()
    cutoff = -normal.inv_cdf(.05/2)
    mu = sqrt(100*2*.5*.5*.2**2)
    expected_q = normal.cdf(-cutoff-mu) + 1-normal.cdf(cutoff-mu)
    observed_q = gl.get_power(mode="q", effect_size=.2, allele_freq=.5, n_samples=100,
                              sig_level=.05, verbose=False)
    assert_close(observed_q, expected_q)

    # Independent Bayes calculation via weighted genotype doses.
    freq = np.array([.3**2, 2*.3*.7, .7**2])
    risks = np.array([1.4, 1.2, 1.])
    disease = risks * .1 / np.dot(freq, risks)
    case_freq = np.dot(freq * disease, [1., .5, 0.]) / .1
    control_freq = np.dot(freq * (1-disease), [1., .5, 0.]) / .9
    variance = (case_freq*(1-case_freq) + control_freq*(1-control_freq)) / 2000
    mu = (case_freq-control_freq) / sqrt(variance)
    expected_b = normal.cdf(-cutoff-mu) + 1-normal.cdf(cutoff-mu)
    observed_b = gl.get_power(mode="b", genotype_rr=1.2, daf=.3, n_case=1000, n_control=1000,
                              prevalence=.1, sig_level=.05, verbose=False)
    assert_close(observed_b, expected_b)
    grid = gl.get_beta(mode="q", n_samples=100, sig_level=.05, target_power=.8,
                       eaf_range=[.45, .5], beta_range=[.25, .7], n_matrix=500, verbose=False)
    assert not grid.empty
    offsets = [sqrt(200*p*(1-p))*beta for p, beta in grid.itertuples(index=False, name=None)]
    powers = [normal.cdf(-cutoff-offset) + 1-normal.cdf(cutoff-offset) for offset in offsets]
    assert max(abs(power-.8) for power in powers) < .003
    print(f"Liability h² {pi*.1:.9f}; h² P {expected_p:.9g}; power {expected_q:.9f}, {expected_b:.9f}")


def abf_and_loci():
    ss = study(SNPID=["a", "b"], CHR=[1, 1], POS=[1000, 2000],
               EA=["G", "C"], NEA=["A", "A"], BETA=[.2, 0.], SE=[.1, .1])
    result = ss.run_abf_finemapping(region="1:900-2200", w=.2, coverage=.8, verbose=False)
    expected = [log(.2)/2 + 1.6, log(.2)/2]
    weights = np.exp(expected)
    assert_close(result.log_ABF, expected)
    assert_close(result.PIP, weights / weights.sum())
    assert result.CREDIBLE_SET.tolist() == [True, False]
    assert len(make_credible_set(pd.DataFrame({"PIP": [.75, .25]}), coverage=.75, log=Log())) == 2

    ss = study(SNPID=["a", "b", "c"], CHR=[1, 1, 1], POS=[1000, 2000, 3000],
               P=[1e-9, 1e-8, 1e-10])
    assert ss.get_lead(window_kb=1, verbose=False).POS.tolist() == [3000]
    assert ss.get_density(window_kb=1, verbose=False).data.DENSITY.tolist() == [1, 2, 1]
    print("ABF PIP:", (weights / weights.sum()).tolist(), "; lead 3000 and density [1,2,1]")


def ancestry(path):
    assert_close(fst_from_allele_frequencies(.2, .8), .36)
    assert_close(fst_from_allele_frequencies(.8, .2), .36)
    assert np.isnan(fst_from_allele_frequencies(0., 0.))
    table = pd.DataFrame({
        "CHR": [1, 1], "POS": [1000, 2000], "REF": ["A", "A"], "ALT": ["G", "C"],
        **{population: [.8, .7] if population == "EUR" else [.2, .3]
           for population in SUB_POPS + SUPER_POPS},
    })
    reference = path / "ancestry.tsv"
    table.to_csv(reference, sep="\t", index=False)
    ss = study(CHR=[1, 1], POS=[1000, 2000], EA=["G", "A"], NEA=["A", "C"], EAF=[.2, .7])
    assert ss.infer_ancestry(ref_path=reference, verbose=False) == "EUR"
    print("FST .36; ancestry EUR on two REF-oriented loci")
    mismatched = study(CHR=[1, 1], POS=[1000, 2000], EA=["T", "T"], NEA=["C", "G"],
                       EAF=[.8, .7])
    label = mismatched.infer_ancestry(ref_path=reference, verbose=False)
    print("Ancestry with two incompatible allele pairs at matching positions:", label)


def simulation(panel):
    first = np.array([-1., -1., 1., 1.])
    orthogonal = np.array([-1., 1., -1., 1.])
    x = np.column_stack([first, .5*first + sqrt(.75)*orthogonal])
    effects = np.array([.1, 0.])
    n_eff = np.array([100., 100.])
    kw = {"log": Log(), "sigma_strat": 0.}
    mean = _simulate_z_from_panel(x, effects, n_eff, lambda_gc=0., rng=np.random.default_rng(1), **kw)
    assert_close(mean, [1., .5])
    unit = _simulate_z_from_panel(x, effects, n_eff, lambda_gc=1., rng=np.random.default_rng(1), **kw)
    twice = _simulate_z_from_panel(x, effects, n_eff, lambda_gc=2., rng=np.random.default_rng(1), **kw)
    assert_close(twice-mean, 2*(unit-mean))
    se, beta, p, mlog = _convert_z_to_sumstats(np.array([1., .5]), n_eff, log=Log())
    assert_close(se, [.1, .1])
    assert_close(beta, [.1, .05])
    assert_close(p, [erfc(1/sqrt(2)), erfc(.5/sqrt(2))])
    assert_close(mlog, -np.log10(p))
    ss = gl.simulate_sumstats_region(panel, region="1:900-3100", n_samples=100,
                                    n_causal=1, seed=1, verbose=False)
    assert len(ss.data) >= 2
    assert_close(ss.data.BETA / ss.data.SE, ss.data.Z)
    print("Simulation: fixed seed verifies x2 centered noise, hence x4 variance, and BETA / SE = Z")


def mr_mega_and_multisusie(path):
    studies = [study(
        SNPID=["a", "b", "c"], CHR=[1]*3, POS=[1000, 2000, 3000],
        EA=["G", "T", "C"], NEA=["A"]*3,
        BETA=[beta, .4 + n*.01, -.3 + n*.01], SE=[.1, .1, .1], N=[1000]*3,
        EAF=[.2 + n*.04, .3 + n*.04, .4 + n*.04],
    ) for n, beta in enumerate([.10, .18, .21, .31])]
    multi = gl.SumstatsMulti(studies, verbose=False)
    fit = multi.run_meta_regression(num_pcs=1, use_genomic_control=False, use_gco=False, verbose=False)
    by_pos = fit.set_index("POS")
    assert_close(by_pos.loc[1000, "BETA"], .2)
    assert np.isfinite(by_pos.loc[1000, "P"])
    print("Python MR-MEGA: intercept", by_pos.loc[1000, "BETA"])

    missing = [package for package in ("numba", "tqdm") if find_spec(package) is None]
    if missing:
        print("MultiSuSiE integration pending; install " + ", ".join(missing))
        return

    rows = []
    ld_path = path / "ld.tsv"
    np.savetxt(ld_path, np.eye(3), delimiter="\t")
    for study_index, effects in enumerate(([.7, 0., 0.], [.6, 0., 0.]), 1):
        locus = path / f"locus{study_index}.tsv"
        pd.DataFrame({"SNPID": ["a", "b", "c"], "BETA": effects, "SE": [.1]*3,
                      "N": [1000]*3}).to_csv(locus, sep="\t", index=False)
        rows.append({"LOCUS": "a", "SUBSTUDY": study_index, "LD_R_MATRIX": str(ld_path),
                     "LOCUS_SUMSTATS": str(locus)})
    filelist = path / "filelist.tsv"
    pd.DataFrame(rows).to_csv(filelist, sep="\t", index=False)
    fine_map = gl.SumstatsMulti(studies[:2], verbose=False)
    result = fine_map.run_multisusie_rss(filelist=filelist, L=1, sample_sizes=[1000, 1000],
                                        single_population_mac_thresh=0, verbose=False)
    assert len(result) == 3 and result.loc[result.PIP.idxmax(), "SNPID"] == "a"
    assert result.PIP.between(0, 1).all()
    print("Python MultiSuSiE: PIPs", result.PIP.tolist())


def prs_aggregation(path):
    files = []
    for chrom, score, dosage in [(1, .4, 2), (2, -.1, 1)]:
        fname = path / f"{chrom}.sscore"
        pd.DataFrame({"#FID": [0], "IID": [1], "ALLELE_CT": [2], "DENOM": [2],
                      "NAMED_ALLELE_DOSAGE_SUM": [dosage], "SCORE1_SUM": [score]}).to_csv(
            fname, sep="\t", index=False)
        files.append(fname)
    combined = _combine_all_chr_prs(files)
    assert_close(combined.SCORE1_SUM, [.3])
    assert_close(combined.SCORE1_AVG_recal, [.075])
    print("PRS aggregation: sum .30, average .075")


if __name__ == "__main__":
    with TemporaryDirectory(prefix="gwaslab-additional-calculations-") as folder, log_to(StringIO()):
        temp = Path(folder)
        reference_panel = write_panel(temp)
        winner_correction()
        frequency_and_ess(reference_panel)
        heritability_and_power()
        abf_and_loci()
        ancestry(temp)
        simulation(reference_panel)
        mr_mega_and_multisusie(temp)
        prs_aggregation(temp)
