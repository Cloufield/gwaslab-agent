"""Composite figures for docs/ComplexFigures.md: several panel kinds, legends and colour
bars, user titles, in one figure each.

Association data are real (BBJ T2D, BMI, height; 1000 Genomes EAS LD). Fine-mapping PIPs,
chromatin states, ATAC signal, chromatin loops and AlphaGenome-style predictions are
illustrative: made here from fixed seeds (``illustrative_*``), not from experiments.
"""

import os
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from _common import BMI, HEIGHT, VCF, require, t2d, to_fig_dir

GTF = os.path.expanduser("~/.gwaslab/Homo_sapiens.GRCh37.87.chr.protein_coding.gtf.gz")
T2D_REGION = "7:127100000-127650000"
T2D_LEAD = "7:127253550_C_T"
# MC4R (GRCh37): significant for BMI and height
MC4R_REGION = "18:57600000-58100000"
TMP = Path(tempfile.mkdtemp(prefix="gwaslab_complex_"))


# --------------------------------------------------------------------------- illustrative data


def illustrative_pipcs(sumstats, leads, flank=40_000, seed=1) -> pd.DataFrame:
    """PIPs around each lead from its -log10(P) (softmax within the locus), and the 95%
    credible set of each locus; one row per variant in the flanks."""
    rng = np.random.default_rng(seed)
    data = sumstats.data
    rows = []
    for cs, lead in enumerate(leads, 1):
        pos = int(data.loc[data["SNPID"] == lead, "POS"].iloc[0]) if isinstance(lead, str) else int(lead)
        chrom = data.loc[(data["POS"] - pos).abs().idxmin(), "CHR"]
        win = data.loc[(data["CHR"] == chrom) & ((data["POS"] - pos).abs() <= flank)].copy()
        z = win["MLOG10P"].to_numpy(dtype=float) * np.log(10) + rng.normal(0, 0.3, len(win))
        pip = np.exp(z - z.max())
        pip /= pip.sum()
        order = np.argsort(-pip)
        in_cs = np.zeros(len(win), dtype=bool)
        in_cs[order[: int(np.searchsorted(np.cumsum(pip[order]), 0.95)) + 1]] = True
        rows.append(pd.DataFrame({"CHR": win["CHR"].to_numpy(), "POS": win["POS"].to_numpy(), "PIP": pip,
                                  "CREDIBLE_SET_INDEX": np.where(in_cs, cs, 0)}))
    return pd.concat(rows, ignore_index=True)


def illustrative_chromatin(region, samples=("E062", "E066", "E087"), seed=2):
    """Roadmap-style 15-state BED files (chrN start end N_State) over ``region``."""
    rng = np.random.default_rng(seed)
    chrom, start, end = region
    paths = []
    for name in samples:
        edges = np.sort(rng.integers(start, end, 60))
        edges = np.concatenate([[start - 50_000], edges, [end + 50_000]])
        states = rng.choice([1, 2, 5, 7, 9, 13, 14, 15], size=len(edges) - 1,
                            p=[.08, .06, .12, .08, .06, .1, .1, .4])
        path = TMP / f"{name}_15_coreMarks_mnemonics.bed"
        pd.DataFrame({"c": f"chr{chrom}", "s": edges[:-1], "e": edges[1:],
                      "st": [f"{s}_State" for s in states]}).to_csv(path, sep="\t", header=False, index=False)
        paths.append(str(path))
    return paths


def illustrative_atac(region, peaks, seed=3) -> pd.DataFrame:
    """A coverage signal (``x``, ``value``) with Gaussian peaks at ``peaks`` (bp)."""
    rng = np.random.default_rng(seed)
    x = np.arange(region[1], region[2], 500, dtype=float)
    y = rng.gamma(1.0, 0.3, len(x))
    for p in peaks:
        y += rng.uniform(4, 10) * np.exp(-0.5 * ((x - p) / 2_000) ** 2)
    return pd.DataFrame({"x": x, "value": y})


def illustrative_loops(region, anchors, seed=4) -> pd.DataFrame:
    """BEDPE contacts between ``anchors`` (bp) with a numeric ``score``."""
    rng = np.random.default_rng(seed)
    chrom = f"chr{region[0]}"
    pairs = [(a, b) for i, a in enumerate(anchors) for b in anchors[i + 1:]]
    return pd.DataFrame({"chrom1": chrom, "chromStart1": [a - 2_000 for a, _ in pairs],
                         "chromEnd1": [a + 2_000 for a, _ in pairs], "chrom2": chrom,
                         "chromStart2": [b - 2_000 for _, b in pairs], "chromEnd2": [b + 2_000 for _, b in pairs],
                         "score": rng.uniform(2, 30, len(pairs)).round(1)})


def illustrative_alphagenome(region, variant_pos, seed=5):
    """AlphaGenome-style bundles: REF/ALT RNA-seq (variant effect), DNase and a contact map."""
    from gwaslab.viz.prepare.bundles import ContactBundle, OverlayBundle, TrackBundle

    rng = np.random.default_rng(seed)
    res = 128
    n = (region[2] - region[1]) // res
    x = region[1] + np.arange(n) * res
    meta = pd.DataFrame({"name": ["UBERON:0002107 total RNA-seq", "CL:0000182 total RNA-seq"],
                         "strand": ["+", "+"], "biosample_name": ["liver", "hepatocyte"],
                         "ontology_curie": ["UBERON:0002107", "CL:0000182"], "Assay title": ["total RNA-seq"] * 2})
    exons = [variant_pos - 30_000, variant_pos - 8_000, variant_pos + 2_000, variant_pos + 25_000]
    ref = np.stack([sum(rng.uniform(3, 8) * np.exp(-0.5 * ((x - e) / 1_500) ** 2) for e in exons)
                    + rng.gamma(1, .1, n) for _ in range(2)], axis=1)
    alt = ref.copy()
    near = np.abs(x - variant_pos) < 12_000
    alt[near] *= 0.45  # the ALT allele lowers expression of the nearby exons
    overlay = OverlayBundle({"REF": TrackBundle(ref, meta, res, region), "ALT": TrackBundle(alt, meta, res, region)},
                            region, variant_pos=variant_pos)
    dmeta = pd.DataFrame({"name": ["liver DNase-seq"], "strand": ["."], "biosample_name": ["liver"],
                          "ontology_curie": ["UBERON:0002107"], "Assay title": ["DNase-seq"]})
    dnase = TrackBundle(sum(rng.uniform(2, 6) * np.exp(-0.5 * ((x - e) / 800) ** 2) for e in exons)
                        + rng.gamma(1, .05, n), dmeta, res, region)
    cres = 2048
    m = (region[2] - region[1]) // cres
    d = np.abs(np.subtract.outer(np.arange(m), np.arange(m)))
    contact = 1.0 / (1 + d) + rng.gamma(1, .01, (m, m))
    contact = (contact + contact.T) / 2
    hic = ContactBundle(np.log1p(contact * 50), pd.DataFrame({"name": ["HepG2 Hi-C"], "biosample_name": ["HepG2"],
                                                               "Assay title": ["in situ Hi-C"]}), cres, region)
    return overlay, dnase, hic


# --------------------------------------------------------------------------- figures


def second_lead(s, region, lead, min_kb=150):
    """The top variant of ``region`` at least ``min_kb`` from ``lead`` (an independent signal)."""
    chrom, se = region.split(":")
    start, end = map(int, se.split("-"))
    d = s.data
    lead_pos = int(d.loc[d["SNPID"] == lead, "POS"].iloc[0])
    win = d.loc[(d["CHR"] == int(chrom)) & d["POS"].between(start, end) & ((d["POS"] - lead_pos).abs() > min_kb * 1000)]
    return str(win.loc[win["MLOG10P"].idxmax(), "SNPID"])


def finemap(s):
    import gwaslab as gl

    leads = [T2D_LEAD, second_lead(s, T2D_REGION, T2D_LEAD)]
    pipcs = illustrative_pipcs(s, leads)
    # --8<-- [start:finemap]
    layout = {
        "region": T2D_REGION,
        "figure": {"width": "double"},
        "panels": [
            {"kind": "regional", "data": "t2d", "ld_vcf": VCF, "lead": leads, "title": "T2D"},
            {"kind": "pip", "pipcs": "pipcs"},
            {"kind": "genes", "gtf": GTF},
        ],
    }
    gl.plot_panels(layout, data={"t2d": s, "pipcs": pipcs},
                   title="T2D at PAX4: two signals, fine-mapped", out="complex_finemap.png")
    # --8<-- [end:finemap]


def chromatin():
    import gwaslab as gl

    region = (7, 127_050_000, 127_450_000)
    tss = [127_133_000, 127_226_000, 127_255_000, 127_292_000, 127_360_000]
    states = illustrative_chromatin(region)
    atac = illustrative_atac(region, tss)
    loops = illustrative_loops(region, tss)
    # --8<-- [start:chromatin]
    layout = {
        "region": "7:127050000-127450000",
        "figure": {"width": "double"},
        "variants": [127253550],
        "panels": [
            {"kind": "genes", "gtf": GTF},
            {"title": "ATAC", "layers": [{"layer": "signal_track", "data": "atac"}]},
            {"layers": [{"layer": "chromatin", "files": states, "labels": ["Islet", "Liver", "Muscle"]}]},
            {"title": "Loops", "layers": [{"layer": "arcs", "data": "loops"}]},
        ],
    }
    gl.plot_panels(layout, data={"atac": atac, "loops": loops},
                   title="Regulatory context of 7:127253550", out="complex_chromatin.png")
    # --8<-- [end:chromatin]


def alphagenome():
    import gwaslab as gl

    region = (7, 127_150_000, 127_350_000)
    effect, dnase, hic = illustrative_alphagenome(region, 127_253_550)
    # --8<-- [start:alphagenome]
    layout = {
        "region": "7:127150000-127350000",
        "figure": {"width": "double"},
        "panels": [
            {"kind": "genes", "gtf": GTF},
            {"kind": "alphagenome", "data": "effect", "tracks": [0]},
            {"kind": "alphagenome", "data": "dnase"},
            {"kind": "alphagenome", "data": "hic"},
        ],
    }
    gl.plot_panels(layout, data={"effect": effect, "dnase": dnase, "hic": hic},
                   title="Predicted effect of 7:127253550 C>T", out="complex_alphagenome.png")
    # --8<-- [end:alphagenome]


def publication(s):
    leads = [T2D_LEAD, second_lead(s, T2D_REGION, T2D_LEAD)]
    # --8<-- [start:publication]
    s.plot_region(region=T2D_REGION, ld_vcf=VCF, lead=leads,
                  title="Type 2 diabetes, PAX4 locus (BBJ)",
                  ylabel="Association, $-\\log_{10}(P)$", xlabel="Position on chromosome 7 (Mb, GRCh37)",
                  style="presentation",
                  style_overrides={"figure.width": 200, "ld.lead_line": True, "labels.fontsize": 11},
                  out="complex_publication.png")
    # --8<-- [end:publication]


def two_studies():
    import gwaslab as gl

    require(BMI, HEIGHT)
    bmi = gl.Sumstats(BMI, fmt="ssf", build="19", study="BMI")
    height = gl.Sumstats(HEIGHT, fmt="ssf", build="19", study="Height")
    for s in (bmi, height):
        s.basic_check()
        s.fix_id(fixid=True, forcefixid=True)
        s.filter_value(expr="EAF > 0.01 AND EAF < 0.99")
        s.fill_data(cols=["MLOG10P"])
    multi = gl.SumstatsMulti([bmi, height], names=["BMI", "Height"])
    d = bmi.data
    win = d.loc[(d["CHR"] == 18) & d["POS"].between(57_600_000, 58_100_000)]
    pip_path = TMP / "mc4r_pipcs.tsv"
    illustrative_pipcs(bmi, [str(win.loc[win["MLOG10P"].idxmax(), "SNPID"])], flank=60_000).to_csv(
        pip_path, sep="\t", index=False)

    # --8<-- [start:stacked_finemap]
    multi.plot_stacked(region=MC4R_REGION, pipcs=pip_path, title="MC4R: BMI and height",
                       style_overrides={"figure.width": "double"}, out="complex_stacked_region.png")
    # --8<-- [end:stacked_finemap]

    # --8<-- [start:stacked_qq]
    multi.plot_stacked(per_study={"Height": {"qq": True}, "BMI": {"anno": "GENENAME"}},
                       title="BMI and height in BBJ", ylabel="$-\\log_{10}(P)$",
                       style_overrides={"figure.width": "double", "axes.skip": 3, "axes.cut": 60, "axes.cut_share": 0.25},
                       out="complex_stacked_genome.png")
    # --8<-- [end:stacked_qq]


def main():
    to_fig_dir()
    s = t2d()
    finemap(s)
    chromatin()
    alphagenome()
    publication(s)
    two_studies()


if __name__ == "__main__":
    main()
