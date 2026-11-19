"""Reproduce the first calculations audit with local, synthetic inputs."""

from __future__ import annotations

import argparse
from fractions import Fraction
from io import StringIO
from math import comb, erfc, exp, fsum, log, log10, sqrt
from pathlib import Path
from statistics import NormalDist
from tempfile import TemporaryDirectory

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pysam

import gwaslab as gl
from gwaslab.algorithm.core import conversions, genomic_control, h2
from gwaslab.algorithm.heterogeneity.meta import cochran_q_from_studies, fixed_effect_meta
from gwaslab.common.log import Log, log_to
from gwaslab.io.formats.regional import read_vcf_region
from gwaslab.ops.meta import meta_analyze_multi
from gwaslab.viz.prepare.region import ld_r2, region_panel


def close(actual, expected, *, rtol=1e-12, atol=0):
    np.testing.assert_allclose(actual, expected, rtol=rtol, atol=atol)


def pearson(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    dx, dy = x - x.mean(), y - y.mean()
    return fsum(dx * dy) / sqrt(fsum(dx * dx) * fsum(dy * dy))


def study(**columns):
    return gl.Sumstats(pd.DataFrame(columns), fmt="gwaslab", build="19", verbose=False)


def conversions_audit():
    normal_p = erfc(sqrt(2))
    # Mills-ratio expansion supplies an independent log-tail calculation at z=40.
    z = 40
    term = 1.0
    terms = [term]
    for i in range(1, 13):
        term *= -(2 * i - 1) / z**2
        terms.append(term)
    tail_log10 = (z**2 / 2 + log(z) + 0.5 * log(2 * np.pi)
                  - log(2) - log(fsum(terms))) / log(10)

    close(conversions.z_to_p(np.array([-2., 0, 2.])), [normal_p, 1, normal_p])
    close(conversions.z_to_mlog10p(np.array([40.])), [tail_log10])
    close(conversions.p_to_chisq(np.array([normal_p, 1., 0.])), [4, 0, np.inf])
    close(conversions.betap_to_se(np.array([-0.2]), np.array([normal_p])), [0.1])

    ss = study(SNPID=["a", "b", "c"], BETA=[-.2, 4., np.nan], SE=[.1, .1, .1])
    ss.fill_data(cols=["Z", "CHISQ", "MLOG10P", "P"], verbose=False)
    close(ss.data.Z, [-2, 40, np.nan])
    close(ss.data.CHISQ, [4, 1600, np.nan])
    close(ss.data.MLOG10P, [-log10(normal_p), tail_log10, np.nan])
    close(ss.data.P, [normal_p, 0, np.nan])
    with np.errstate(divide="ignore", invalid="ignore"):
        ss.check_data_consistency(verbose=False)
    print("Z ordinary and extreme:", normal_p, tail_log10)
    print("Z consistency with a matched zero tail:",
          [line.strip() for line in ss.log.log_text.splitlines() if "inconsistent" in line][-3:])

    ss = study(BETA=[.2, .2], SE=[0., -.1])
    ss.fill_data(cols=["Z"], verbose=False)
    print("Z for SE=0 and SE=-0.1:", ss.data.Z.tolist())
    for name, fields in [
        ("CHISQ with one degree of freedom", {"CHISQ": [4., 1600.]}),
        ("CHISQ with DOF=2", {"CHISQ": [4., 1600.], "DOF": [2, 2]}),
    ]:
        with np.errstate(divide="ignore", invalid="ignore"):
            ss = study(**fields).fill_data(cols=["MLOG10P"], verbose=False)
        print(name, ss.data.MLOG10P.tolist())
    ss = study(P=[exp(-2)], DOF=[2]).fill_data(cols=["CHISQ"], verbose=False)
    print("P-to-CHISQ with DOF=2:", ss.data.CHISQ.tolist(), "expected 4 if DOF applied")

    aligned = study(EA=["A"], NEA=["G"], BETA=[.2], SE=[.1])
    swapped = study(EA=["G"], NEA=["A"], BETA=[-.2], SE=[.1])
    aligned.fill_data(cols=["Z", "P", "CHISQ"], verbose=False)
    swapped.fill_data(cols=["Z", "P", "CHISQ"], verbose=False)
    close(aligned.data.Z, -swapped.data.Z)
    close(aligned.data[["P", "CHISQ"]], swapped.data[["P", "CHISQ"]])


def gc_audit():
    normal = NormalDist()
    null = normal.inv_cdf(.75)**2
    z = [1., 3.]
    p = [erfc(value / sqrt(2)) for value in z]
    ss = study(CHR=[1, 1], POS=[100, 200], Z=z, CHISQ=[1., 9.], P=p, MLOG10P=[-log10(v) for v in p])
    modes = ("P", "MLOG10P", "Z", "CHISQ")
    got = {mode: ss.get_gc(mode=mode, verbose=False) for mode in modes}
    close([got["Z"], got["CHISQ"]], [5 / null, 5 / null])
    close(got["P"], normal.inv_cdf(1 - fsum(p) / 4)**2 / null)
    close(ss.get_gc(verbose=False), got["P"])
    close(genomic_control.lambda_gc_from_z(np.array(z)), 5 / null)
    close(ss.get_gc(mode="Z", level=.9, verbose=False), 5 / normal.inv_cdf(.95)**2)
    close(study(CHR=[1, 23, 24, 25], Z=[1., 2., 3., 4.]).get_gc(include_xymt=False), 1 / null)
    fig = ss.plot_qq(verbose=False)
    labels = [text.get_text() for ax in fig.axes for text in ax.texts]
    plt.close(fig)
    qq_expected = normal.inv_cdf(1 - sqrt(p[0] * p[1]) / 2)**2 / null
    assert any(f"{qq_expected:.3f}" in label for label in labels)
    print("GC modes:", got, "QQ:", qq_expected, labels)
    print("GC denominator-only level 0.9:", ss.get_gc(mode="Z", level=.9, verbose=False))
    print("GC MLOG10P=400:", study(MLOG10P=[400.]).get_gc(mode="MLOG10P", verbose=False))


def hwe_exact(aa, ab, bb):
    """Enumerate conditional genotype tables with exact rational weights."""
    n = aa + ab + bb
    copies = 2 * bb + ab
    weights = {}
    for h in range(copies % 2, min(copies, 2 * n - copies) + 1, 2):
        hom_b = (copies - h) // 2
        weights[h] = Fraction(comb(n, h) * comb(n - h, hom_b) * 2**h, 1)
    observed = weights[ab]
    total = sum(weights.values())
    exact = sum(w for w in weights.values() if w <= observed) / total
    return exact, exact - observed / (2 * total)


def hwe_audit(path):
    exact, mid = hwe_exact(3, 0, 3)
    assert (exact, mid) == (Fraction(5, 231), Fraction(5, 462))
    assert hwe_exact(5, 1, 0) == hwe_exact(0, 1, 5)
    assert hwe_exact(6, 0, 0) == (1, Fraction(1, 2))
    original = path / "hwe.tsv"
    original.write_text(f"CHR\tPOS\tEA\tNEA\tHWE_P\n1\t100\tG\tA\t{float(exact)}\n"
                        "1\t200\tG\tA\tNA\n1\t300\tG\tA\t1.1\n", encoding="utf-8")
    ss = gl.load(original, fmt="gwaslab", other=["HWE_P"], verbose=False)
    ss.check_sanity(verbose=False)
    ss.save(fmt="gsf", out=path / "hwe.gsf", write_log=False, verbose=False)
    reloaded = gl.load(path / "hwe.gsf", verbose=False)
    close(reloaded.data.HWE_P.astype(float), [float(exact), np.nan, 1.1])
    assert reloaded.data.HWE_P.dtype == "float64"
    values = reloaded.data.HWE_P.tolist()
    reloaded.filter_value(expr="HWE_P < 0.05", verbose=False)
    assert reloaded.data.POS.tolist() == [100]
    without_other = gl.load(original, fmt="gwaslab", verbose=False)
    print("HWE exact and mid-p:", float(exact), float(mid),
          "GSF:", values, reloaded.data.HWE_P.dtype,
          "present without other:", "HWE_P" in without_other.data)


def write_vcf(path):
    variants = [
        (100, "A", "G", [0, 0, 1, 1, 2, 2]),
        (200, "C", "T", [2, 2, 1, 1, 0, 0]),
        (300, "G", "A", [0, -1, 1, 2, -1, 1]),
        (400, "A", "T", [0, 0, 0, 0, 0, 0]),
        (500, "A", "G", [0, 0, 0, 2, 2, 2]),
        (600, "A", "G", [0, 0, 0, 2, 2, 2]),
    ]
    calls = ["0/0", "0/1", "1/1", "./."]
    plain = path / "audit.vcf"
    with plain.open("w", encoding="utf-8") as stream:
        stream.write('##fileformat=VCFv4.2\n##contig=<ID=1,length=10000>\n'
                     '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                     '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'
                     + "\t".join(f"s{i}" for i in range(6)) + "\n")
        for pos, ref, alt, genotypes in variants:
            stream.write(f"1\t{pos + 1000}\tv{pos}\t{ref}\t{alt}\t.\tPASS\t.\tGT\t"
                         + "\t".join(calls[count] for count in genotypes) + "\n")
    indexed = path / "audit.vcf.gz"
    pysam.tabix_compress(str(plain), str(indexed), force=True)
    pysam.tabix_index(str(indexed), preset="vcf", force=True)
    return indexed


def ld_audit(vcf):
    dosage = np.array([[0, 0, 1, 1, 2, 2], [2, 2, 1, 1, 0, 0],
                       [0, np.nan, 1, 2, np.nan, 1], [0, 0, 0, 0, 0, 0]])
    close(pearson(dosage[0], dosage[1]), -1)
    expected = pearson([0, 1, 1, 2], [0, 1, 2, 1])**2
    zero_filled = pearson(dosage[0], [0, 0, 1, 2, 0, 1])**2
    close(ld_r2(dosage, 0), [1, 1, expected, np.nan])
    ss = study(SNPID=["v300", "v100", "v400", "v200"], CHR=[1] * 4,
               POS=[1300, 1100, 1400, 1200], EA=["A", "G", "T", "T"], NEA=["G", "A", "A", "C"],
               P=[.01, .001, .03, .02])
    ss.save(fmt="gsf", out=vcf.parent / "ld.gsf", write_log=False, verbose=False)
    region = "1:1000-1450"
    matched, matrix = ss.get_ld_matrix_from_vcf(vcf_path=vcf, region=region, verbose=False)
    order = matched.POS.tolist()
    lead_index = order.index(1100)
    target = {1100: 1, 1200: 1, 1300: zero_filled, 1400: np.nan}
    close(matrix[lead_index], [target[pos] for pos in order], rtol=1e-6, atol=1e-14)
    close(matrix, matrix.T, rtol=1e-6)
    proxies = ss.get_proxy(snplist=["v100"], ref_path=vcf, window_kb=1, ld_threshold=.8, verbose=False)
    close(proxies.loc[proxies.SNPID.eq("v200"), "RSQ"], [1], rtol=1e-6)
    low_threshold = ss.get_proxy(snplist=["v100"], ref_path=vcf, window_kb=1,
                                 ld_threshold=.01, verbose=False)
    close(low_threshold.loc[low_threshold.SNPID.eq("v300"), "RSQ"], [zero_filled], rtol=1e-6)
    panel = region_panel(ss.data, (1, 1000, 1450), lead=["v100"],
                         genotypes=read_vcf_region(vcf, (1, 1000, 1450)))
    close(panel.loc[panel.SNPID.eq("v300"), "R2"], [expected])
    fig = ss.plot_region(region=region, lead=["v100"], ld_vcf=vcf, show_genes=False,
                         show_recombination=False, verbose=False)
    plt.close(fig)
    print("LD matrix order and lead correlations:", order, matrix[lead_index].tolist(),
          "proxy positions:", proxies.POS.tolist(), "regional pairwise r²:", expected)
    try:
        ss.get_proxy(snplist=["v100"], ref_path=vcf, verbose=False)
    except ValueError as exc:
        print("LD proxy default window exception:", str(exc))
    singleton = study(SNPID=["v100"], CHR=[1], POS=[1100], EA=["G"], NEA=["A"])
    try:
        _, matrix = singleton.get_ld_matrix_from_vcf(vcf_path=vcf, region="1:1000-1150", verbose=False)
        print("LD singleton shape:", matrix.shape)
    except (TypeError, IndexError) as exc:
        print("LD singleton exception:", type(exc).__name__, str(exc))
    mismatch = study(SNPID=["v100", "wrong"], CHR=[1, 1], POS=[1100, 1200],
                     EA=["G", "A"], NEA=["A", "G"])
    matched, _ = mismatch.get_ld_matrix_from_vcf(vcf_path=vcf, region="1:1000-1250", verbose=False)
    print("LD incompatible allele at unique position:", matched.SNPID.tolist())


def snpr2_audit():
    x = np.array([0., 0, 1, 1, 1, 1, 2, 2])
    y = x + [-1, 1] * 4
    slope, _ = np.linalg.lstsq(np.column_stack([x, np.ones(x.size)]), y, rcond=None)[0]
    ss = study(BETA=[slope], EAF=[x.mean()/2], N=[x.size])
    ss.get_per_snp_r2(var_y=y.var(), verbose=False)
    sample_r2 = pearson(x, y)**2
    close(ss.data.SNPR2, [sample_r2])
    close(ss.data.F, [3])
    ss.get_per_snp_r2(var_y=y.var(), adjusted=True, verbose=False)
    close(ss.data.ADJUSTED_SNPR2, [2/9])
    close(ss.data.F, [12/7])
    close(h2.per_snp_r2_from_se(np.array([.2]), np.array([.05]), np.array([100]), np.array([.25])),
          [.2**2 / (.2**2 + 100 * .05**2)])
    estimated = study(BETA=[.2], SE=[.05], EAF=[.25], N=[100])
    estimated.get_per_snp_r2(estimate_var_y=True, verbose=False)
    close(estimated.data.SNPR2, [.2**2 / (.2**2 + 100 * .05**2)])
    beta = log(8/3)
    ss = study(BETA=[beta, 0.], EAF=[.3, .3], N_CASE=[50, 50], N_CONTROL=[50, 50])
    with np.errstate(divide="ignore", invalid="ignore"):
        ss.get_per_snp_r2(mode="b", prevalence=.1, verbose=False)
    pop_af = .1 * .4 + .9 * .2
    vg = beta**2 * pop_af * (1-pop_af)
    close(ss.data.SNPR2.iloc[0], vg / (vg + np.pi**2 / 3))
    print("SNPR2 quantitative and binary:", sample_r2, ss.data.SNPR2.tolist())
    edge = study(BETA=[1., 1., .2], EAF=[.5, .5, 0.], N=[10, 2, 100])
    edge.get_per_snp_r2(var_y=.5, adjusted=True, verbose=False)
    print("SNPR2 boundary:", edge.data[["SNPR2", "ADJUSTED_SNPR2", "F"]].to_numpy().tolist())


def meta_audit():
    first = study(SNPID=["v1"], CHR=[1], POS=[100], EA=["G"], NEA=["A"],
                  BETA=[.1], SE=[.05], EAF=[.2], N=[1000])
    second = study(SNPID=["v1"], CHR=[1], POS=[100], EA=["A"], NEA=["G"],
                   BETA=[-.3], SE=[.05], EAF=[.6], N=[2000])
    multi = gl.SumstatsMulti([first, second], verbose=False)
    result = multi.run_meta_analysis(random_effects=True, verbose=False).data.iloc[0]
    q = fsum(((effect - .2) / .05)**2 for effect in [.1, .3])
    close(result.BETA, .2)
    close(result.SE, sqrt(1 / 800))
    close(result.Z, .2 * sqrt(800))
    close(result.P, erfc(.2 * sqrt(400)))
    close(result.Q_HET, q)
    close(result.P_HET, erfc(sqrt(q/2)))
    close(result.I2_HET, (q-1)/q)
    close(result.EAF, 1/3)
    close(result.N, 3000)
    assert result.DOF == 1 and result.DIRECTION == "++"
    close([result.BETA_RANDOM, result.SE_RANDOM], [.2, .1])
    close(fixed_effect_meta(np.array([.1, .3]), np.array([.05, .05])),
          [result.BETA, result.SE, result.Z, result.P])
    close([value[0] for value in cochran_q_from_studies(*map(np.array, [[.1], [.05], [.3], [.05]]))],
          [result.Q_HET, result.P_HET, result.I2_HET])
    print("Meta aligned:", result[["BETA", "SE", "Z", "P", "Q_HET", "P_HET", "I2_HET",
                                   "EAF", "N", "DOF", "DIRECTION", "BETA_RANDOM", "SE_RANDOM"]].to_dict())
    wide = multi.data.copy()
    wide["BETA_3"], wide["SE_3"], wide["N_3"], wide["EAF_3"] = 1., .05, np.nan, .3
    boundary = wide.assign(SE_1=0., SE_2=0.)
    logbook = Log()
    with logbook.muted():
        missing = meta_analyze_multi(wide, nstudy=3, random_effects=True, log=logbook).iloc[0]
        zero = meta_analyze_multi(boundary, nstudy=2, log=logbook).iloc[0]
        try:
            meta_analyze_multi(boundary, nstudy=2, random_effects=True, log=logbook)
        except (TypeError, ValueError) as exc:
            print("Meta zero-study random-effects exception:", type(exc).__name__, str(exc))
        one = meta_analyze_multi(wide.assign(SE_2=0.), nstudy=2, random_effects=True, log=logbook).iloc[0]
        equal = meta_analyze_multi(wide.assign(BETA_2=.1), nstudy=2, random_effects=True, log=logbook).iloc[0]
        duplicate = meta_analyze_multi(pd.concat([wide, wide.assign(BETA_1=.9)]),
                                       nstudy=2, log=logbook)
        precise = meta_analyze_multi(wide.assign(BETA_1=1., BETA_2=1.+1e-12, SE_1=1e-8, SE_2=1e-8),
                                     nstudy=2, log=logbook).iloc[0]
    close([equal.BETA_RANDOM, equal.SE_RANDOM], [equal.BETA, equal.SE])
    assert len(duplicate) == 1
    close(duplicate.BETA, [.2])
    print("Meta missing N with positive tau squared:", missing[["BETA", "DOF", "DIRECTION", "BETA_RANDOM"]].to_dict())
    for name, row in [("zero", zero), ("one", one)]:
        columns = ["BETA", "SE", "Z", "P", "N", "DOF", "Q_HET", "P_HET", "I2_HET"]
        print("Meta", name, "study:", row[columns].to_dict())
    precise_q = ((1.+1e-12)-1.)**2 / (2*1e-16)
    print("Meta Q with close effects and precise SE:", precise.Q_HET, "expected", precise_q)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixtures", type=Path, help="Keep generated VCF and GSF fixtures in this directory.")
    args = parser.parse_args()
    with log_to(StringIO()):
        conversions_audit()
        gc_audit()
        with TemporaryDirectory(prefix="gwaslab-statistics-") as temporary:
            path = args.fixtures or Path(temporary)
            path.mkdir(parents=True, exist_ok=True)
            hwe_audit(path)
            ld_audit(write_vcf(path))
        snpr2_audit()
        meta_audit()


if __name__ == "__main__":
    main()
