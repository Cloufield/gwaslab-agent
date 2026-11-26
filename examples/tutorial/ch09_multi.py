"""Chapter 9: compare BioBank Japan BMI and height summary statistics."""

from _common import REPO, collect_figures, enter_work

SAMPLE = REPO / "examples" / "0_sample_data"

def main():
    bmi_path = SAMPLE / "bbj_bmi.txt.gz"
    height_path = SAMPLE / "bbj_height.txt.gz"
    paths = (bmi_path, height_path)
    if not all(path.is_file() for path in paths):
        print("Chapter 9 skipped: run bash examples/0_sample_data/download_sample_data.sh")
        return

    enter_work()
    import gwaslab_agent as gl
    from matplotlib import pyplot as plt

    # --8<-- [start:load]
    def prepare(path, name, sample_size):
        s = gl.load(path, fmt="ssf", build="19", trait=name)
        # Keep HapMap3 SNPs, attach their rsIDs, and supply the reported N.
        saved = s.save(fmt="gwaslab", out=name.lower(), tab_fmt="parquet",
                       hapmap3=True, sample_size=sample_size, write_log=False)
        del s
        s = gl.load(saved["sumstats"], fmt="gwaslab", tab_fmt="parquet",
                    build="19", trait=name)
        s.basic_check(remove=True, remove_dup=True)
        s.fix_id(fixid=True, forcefixid=True)
        return s

    bmi = prepare(bmi_path, "BMI", 163_835)
    height = prepare(height_path, "Height", 165_056)
    multi = gl.SumstatsMulti([bmi, height])
    leads = multi.get_lead_multi(out="bmi_height_leads.tsv")
    # --8<-- [end:load]
    assert len(leads) > 0

    # --8<-- [start:plots]
    miami = multi.plot_miami(
        style_overrides={"figure.width": "double", "axes.skip": 3},
        out="bmi_height_miami.png")
    stacked = multi.plot_stacked(region="18:57600000-58100000",
                                 show_genes=False, show_recombination=False,
                                 out="bmi_height_stacked.png")
    # --8<-- [end:plots]
    plt.close(miami)
    plt.close(stacked)

    # --8<-- [start:effects]
    effects = multi.plot_compare_effect(out="bmi_height_effects.png")
    variants = leads.dropna(subset=["BETA_1", "BETA_2"])
    top = variants.nsmallest(5, "P_MIN")["rsID"].tolist()
    forest = multi.plot_effect_multi(variant_ids=top, label="rsID",
                                    out="bmi_height_forest.png")
    # --8<-- [end:effects]
    plt.close(effects)
    plt.close(forest)

    # --8<-- [start:rg]
    rg = bmi.estimate_rg_by_ldsc(
        other_traits=[height], ref_ld_chr="eas_ldscores/@",
        w_ld_chr="eas_ldscores/@", out="bmi_height_rg.tsv")
    print(rg[["p1", "p2", "rg", "se", "p"]].to_string(index=False))
    # --8<-- [end:rg]
    assert len(rg) == 1 and rg["rg"].between(-1, 1).all()
    assert (rg["se"] > 0).all()

    collect_figures("bmi_height_miami.png", "bmi_height_stacked.png",
                    "bmi_height_effects.png", "bmi_height_forest.png")


if __name__ == "__main__":
    main()
