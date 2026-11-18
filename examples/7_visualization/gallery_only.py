"""Figures shown in the Gallery (docs/Gallery.md) that no guide page draws yet.

Association data are real (BBJ T2D; 1000 Genomes EAS genotypes for LD and allele
frequencies). The eQTL table, GWAS Catalog lookup, fine-mapping PIPs and chromatin
loops are illustrative: made here from fixed seeds (``illustrative_*``), not from
experiments or the Catalog.
"""

import numpy as np
import pandas as pd

from _common import VCF, t2d, to_fig_dir
from complex import T2D_LEAD, T2D_REGION, TMP, illustrative_loops, illustrative_pipcs, second_lead

def illustrative_eqtl(n=400, seed=7) -> pd.DataFrame:
    """eQTL-like associations: 70% near their target gene (cis), the rest anywhere (trans)."""
    rng = np.random.default_rng(seed)
    chrom = rng.integers(1, 23, n)
    pos = rng.integers(1_000_000, 150_000_000, n)
    cis = rng.random(n) < 0.7
    gene_chr = np.where(cis, chrom, rng.integers(1, 23, n))
    gene_start = np.where(cis, np.clip(pos + rng.integers(-400_000, 400_000, n), 1, None),
                          rng.integers(1_000_000, 150_000_000, n))
    return pd.DataFrame({"CHR": chrom, "POS": pos, "EA": "A", "NEA": "G",
                         "P": 10.0 ** -rng.uniform(8, 60, n),
                         "REF_CHR": gene_chr, "REF_START": gene_start,
                         "CIS/TRANS": np.where(cis, "Cis", "Trans")})


def illustrative_catalog(rsids, seed=8) -> pd.DataFrame:
    """GWAS Catalog-style associations (GCV2 columns) of ``rsids`` with a few traits."""
    rng = np.random.default_rng(seed)
    traits = ["Type 2 diabetes", "HbA1c levels", "Fasting glucose", "Body mass index", "Insulin resistance"]
    rows = []
    for rs in rsids:
        for trait in rng.choice(traits, size=rng.integers(1, 4), replace=False):
            rows.append({"rsID": rs, "reported_trait_GCV2": trait,
                         "BETA_GCV2": round(float(rng.normal(0, 0.08)), 3),
                         "P_GCV2": float(10.0 ** -rng.uniform(6, 30))})
    return pd.DataFrame(rows)


def daf(s):
    from gwaslab.io.formats.regional import read_vcf_region

    # reference frequency of each effect allele: 1000 Genomes EAS, from the genotypes
    g = read_vcf_region(VCF, (7, 126_253_550, 128_253_550))
    ref = pd.DataFrame({"POS": g.pos, "REF": g.ref, "ALT": g.alt, "AF": np.nanmean(g.dosage, axis=1) / 2})
    d = s.data.loc[s.data["CHR"] == 7].merge(ref, on="POS")
    same, flip = (d["EA"] == d["ALT"]) & (d["NEA"] == d["REF"]), (d["EA"] == d["REF"]) & (d["NEA"] == d["ALT"])
    d = d.assign(RAF=np.where(same, d["AF"], 1 - d["AF"])).loc[same | flip]
    import gwaslab as gl

    region = gl.Sumstats(d.drop(columns=["REF", "ALT", "AF"]), fmt="gwaslab", build="19", verbose=False)
    # --8<-- [start:daf]
    # RAF: frequency of the effect allele in a reference panel (or run check_af first)
    region.plot_daf(out="daf.png")
    # --8<-- [end:daf]


def gwheatmap():
    import gwaslab as gl

    eqtl = illustrative_eqtl()
    # --8<-- [start:gwheatmap]
    s = gl.Sumstats(eqtl, fmt="gwaslab", build="19", verbose=False)
    s.fill_data(cols=["MLOG10P"], verbose=False)
    s.plot_gwheatmap(style_overrides={"figure.width": "double"}, out="gwheatmap.png")
    # --8<-- [end:gwheatmap]


def associations(s):
    leads = s.get_lead(sig_level=5e-8, verbose=False).dropna(subset=["rsID"]).sort_values("P").head(8)
    catalog = illustrative_catalog(list(leads["rsID"]))
    # --8<-- [start:associations]
    s.plot_associations(associations=catalog, value="BETA_GCV2", out="associations.png")
    # --8<-- [end:associations]


def pipcs(s):
    leads = [T2D_LEAD, second_lead(s, T2D_REGION, T2D_LEAD)]
    pipcs = illustrative_pipcs(s, leads)
    # --8<-- [start:pipcs]
    s.plot_pipcs(pipcs=pipcs, region=T2D_REGION, out="pipcs.png")
    # --8<-- [end:pipcs]


def arc():
    import gwaslab as gl

    loops = illustrative_loops((7, 127_100_000, 127_650_000), [127_150_000, 127_253_550, 127_400_000, 127_560_000])
    bedpe = TMP / "loops.bedpe"
    loops.to_csv(bedpe, sep="\t", index=False, header=False)
    # --8<-- [start:arc]
    gl.plot_arc(bedpe, region="7:127100000-127650000", highlight=[127253550], out="arc.png")
    # --8<-- [end:arc]


def ld_links(s):
    import gwaslab as gl
    from gwaslab.io.formats.regional import read_vcf_region
    from gwaslab.viz.prepare.region import region_panel

    region = (7, 127_100_000, 127_650_000)
    window = region_panel(s.data, region, lead=[T2D_LEAD], genotypes=read_vcf_region(VCF, region))
    lead = window.loc[window["LEAD"]].iloc[0]
    linked = window.loc[~window["LEAD"] & (window["R2"] >= 0.2)]
    # --8<-- [start:ld_links]
    # one line from the lead (top) to each variant in LD with it (bottom), coloured by r2
    links = pd.DataFrame({"x1": lead["POS"], "y1": 1.0, "x2": linked["POS"], "y2": 0.0, "r2": linked["R2"]})
    layout = {"region": "7:127100000-127650000",
              "panels": [{"kind": "regional", "data": "t2d", "ld_vcf": VCF, "lead": [T2D_LEAD]},
                         {"title": "LD with lead", "height_ratio": 0.6,
                          "layers": [{"layer": "ld_links", "data": "links"}]}]}
    gl.plot_panels(layout, data={"t2d": s, "links": links}, out="ld_links.png")
    # --8<-- [end:ld_links]


def main():
    to_fig_dir()
    s = t2d()
    daf(s)
    gwheatmap()
    associations(s)
    pipcs(s)
    arc()
    ld_links(s)


if __name__ == "__main__":
    main()
