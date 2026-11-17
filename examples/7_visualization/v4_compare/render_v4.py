"""Render the v4 counterparts of the v5 documentation figures (visual regression baseline).

Run with an environment where ``import gwaslab`` is v4 (for example ``pip install
"gwaslab<5"``), from outside the repository so the v5 sources are not imported::

    cd /tmp && python /path/to/gwaslab/examples/7_visualization/v4_compare/render_v4.py OUT_DIR single
    cd /tmp && python /path/to/gwaslab/examples/7_visualization/v4_compare/render_v4.py OUT_DIR two

``single`` uses the T2D test data; ``two`` needs the BBJ BMI/height sample data. Names
match the v5 figures written by ``render_all.py``; ``compare.py`` pairs them. v4 bugs
make a few figures fail (power_x, stacked); those are reported and skipped.
"""
import os, sys, traceback
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import pandas as pd
import gwaslab as gl

REPO = str(Path(__file__).resolve().parents[3])
OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
T2D = f"{REPO}/test/ref/bbj_t2d_hm3_chr7_variants.txt.gz"
VCF = f"{REPO}/test/ref/1kg_eas_hg19.chr7_126253550_128253550.vcf.gz"
BMI = f"{REPO}/examples/0_sample_data/bbj_bmi.txt.gz"
HEIGHT = f"{REPO}/examples/0_sample_data/bbj_height.txt.gz"
RG = f"{REPO}/examples/0_sample_data/toy_data/input_rg.txt"
GTF = os.path.expanduser("~/.gwaslab/Homo_sapiens.GRCh37.87.chr.protein_coding.gtf.gz")
REG = (7, 126753550, 127753550)

def o(n):
    return os.path.join(OUT, n)

def run(name, fn):
    try:
        fn()
        print("OK", name, flush=True)
    except Exception:
        print("FAIL", name, flush=True)
        traceback.print_exc()

which = sys.argv[2] if len(sys.argv) > 2 else "single"

if which == "single":
    s = gl.Sumstats(T2D, fmt="gwaslab", build="19", verbose=False)
    s.basic_check(verbose=False)
    s.fill_data(to_fill=["MLOG10P"], verbose=False)
    run("mqq", lambda: s.plot_mqq(save=o("mqq.png"), verbose=False))
    run("manhattan", lambda: s.plot_mqq(mode="m", save=o("manhattan.png"), verbose=False))
    run("qq", lambda: s.plot_mqq(mode="qq", save=o("qq.png"), verbose=False))
    run("manhattan_anno", lambda: s.plot_mqq(mode="m", anno="GENENAME", save=o("manhattan_anno.png"), verbose=False))
    run("manhattan_highlight", lambda: s.plot_mqq(mode="m", highlight=["7:127253550_C_T", "10:114758349_C_T"], save=o("manhattan_highlight.png"), verbose=False))
    run("qq_stratified", lambda: s.plot_mqq(mode="qq", stratified=True, save=o("qq_stratified.png"), verbose=False))
    run("region", lambda: s.plot_mqq(mode="r", region=REG, save=o("region.png"), verbose=False))
    run("region_ld", lambda: s.plot_mqq(mode="r", region=REG, vcf_path=VCF, save=o("region_ld.png"), verbose=False))
    run("region_lead", lambda: s.plot_mqq(mode="r", region=REG, vcf_path=VCF, region_ref="7:127253550_C_T",
                                          region_recombination=False, save=o("region_lead.png"), verbose=False))
    run("phenogram", lambda: s.plot_phenogram(sig_level=5e-8, save=o("phenogram.png"), verbose=False))
    run("phenogram_anno", lambda: s.plot_phenogram(sig_level=1e-15, anno="rsID", save=o("phenogram_anno.png"), verbose=False))
    run("trumpet", lambda: s.plot_trumpet(mode="b", ncase=36614, ncontrol=155150, prevalence=0.1,
                                          power_ts=[0.2, 0.5, 0.8], save=o("trumpet.png"), verbose=False))
    leads = s.get_lead(sig_level=5e-8, verbose=False)
    top = leads.sort_values("P").head(12)
    run("effect", lambda: s.plot_effect(variant_ids=list(top["SNPID"]), save=o("effect.png"), verbose=False))
    run("power", lambda: gl.plot_power(mode="b", ncase=36614, ncontrol=155150, prevalence=0.1, save=o("power.png"), verbose=False))
    run("power_x", lambda: gl.plot_power_x(x="n", mode="q", mafs=[0.01,0.05,0.2], betas=0.05, n_range=(10000,500000), save=o("power_x.png"), verbose=False))
    studies = pd.DataFrame({
        "STUDY": ["Cohort A", "Cohort B", "Cohort C", "Cohort D", "Cohort E"],
        "GROUP": ["EAS", "EAS", "EUR", "EUR", "EUR"],
        "BETA": [0.21, 0.17, 0.12, 0.15, 0.09],
        "SE": [0.04, 0.06, 0.03, 0.05, 0.04],
    })
    run("forest", lambda: gl.plot_forest(studies, study_col="STUDY", group_col="GROUP", beta_col="BETA", se_col="SE", save=o("forest.png"), verbose=False))
    traits = ["Height", "BMI", "T2D", "HbA1c", "TG", "HDL-C", "LDL-C", "SBP", "DBP", "UA", "eGFR", "CRP"]
    rg = pd.read_table(RG)
    run("rg", lambda: gl.plot_rg(rg, p1order=traits, p2order=traits, save=o("rg.png"), verbose=False))
    run("rg_values", lambda: gl.plot_rg(rg, p1order=traits, p2order=traits, full_cell=("rg", 0.05), save=o("rg_values.png"), verbose=False))
    run("sankey", lambda: s.plot_sankey(columns=["MAF", "P"], save=o("sankey.png"), verbose=False))
    run("sankey_three", lambda: s.plot_sankey(columns=["MAF", "BETA", "P"], save=o("sankey_three.png"), verbose=False))
    run("ld_block", lambda: s.plot_ld_block(region=(7, 127203550, 127303550), vcf_path=VCF, save=o("ld_block.png"), verbose=False))
    def _track():
        import matplotlib.pyplot as plt
        ax, _ = gl.plot_track(GTF, region=(7, 127053550, 127453550), highlight_positions=[127253550])
        ax.figure.savefig(o("track.png"), dpi=300, bbox_inches="tight")
    run("track", _track)
    run("snp_density_t2d", lambda: s.plot_snp_density(save=o("snp_density_t2d.png"), verbose=False))
else:
    objs = []
    for p, n in ((BMI, "BMI"), (HEIGHT, "Height")):
        x = gl.Sumstats(p, fmt="ssf", build="19", verbose=False)
        x.basic_check(verbose=False)
        x.fix_id(fixid=True, forcefixid=True, verbose=False)
        x.filter_value(expr="EAF > 0.01 and EAF < 0.99", inplace=True, verbose=False)
        x.fill_data(to_fill=["MLOG10P"], verbose=False)
        objs.append(x)
    bmi, height = objs
    run("snp_density", lambda: bmi.plot_snp_density(windowsizekb=500, sig_level=5e-8, save=o("snp_density.png"), verbose=False))
    run("miami", lambda: gl.plot_miami2(path1=bmi, path2=height, titles=["BMI", "Height"], save=o("miami.png"), verbose=False))
    run("miami_anno", lambda: gl.plot_miami2(path1=bmi, path2=height, titles=["BMI", "Height"], anno="GENENAME", save=o("miami_anno.png"), verbose=False))
    run("stacked_region", lambda: gl.plot_stacked_mqq([bmi, height], mode="r", region=(18, 57600000, 58100000),
                                                     titles=["BMI", "Height"], save=o("stacked_region.png"), verbose=False))
    run("stacked_genome", lambda: gl.plot_stacked_mqq([bmi, height], mode="m", titles=["BMI", "Height"], save=o("stacked_genome.png"), verbose=False))
    run("compare_effect", lambda: gl.compare_effect(bmi, height, label=["BMI", "Height", "Both", "None"], sig_level=5e-8, save=o("compare_effect.png"), verbose=False))
    run("compare_effect_het", lambda: gl.compare_effect(bmi, height, label=["BMI", "Height", "Both", "None"], sig_level=5e-8, is_q=True, save=o("compare_effect_het.png"), verbose=False))
