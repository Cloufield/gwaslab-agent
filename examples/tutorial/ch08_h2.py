"""Chapter 8 (docs/tutorial/08-heritability.md): SNP heritability with LDSC, trumpet plot, power."""

from _common import collect_figures, enter_work

N_CASE, N_CONTROL = 36614, 155150   # BBJ T2D (Suzuki et al. 2019)


def main():
    enter_work()
    import gwaslab_agent as gl

    # --8<-- [start:ldsc]
    s = gl.load("t2d_hm.gsf")
    h2 = s.estimate_h2_by_ldsc(ref_ld_chr="eas_ldscores/@",
                               w_ld_chr="eas_ldscores/@",
                               samp_prev=36614 / 191764,   # cases / all
                               pop_prev=0.1)               # T2D in Japan
    h2.T
    # --8<-- [end:ldsc]
    print(h2.T.to_string())
    assert 0.12 < float(h2["h2_liab"].iloc[0]) < 0.25
    assert 1.0 < float(h2["Intercept"].iloc[0]) < 1.2

    # --8<-- [start:ldsc_obs]
    obs = s.estimate_h2_by_ldsc(ref_ld_chr="eas_ldscores/@", w_ld_chr="eas_ldscores/@")
    obs[["h2_obs", "h2_se"]]
    # --8<-- [end:ldsc_obs]
    print(obs[["h2_obs", "h2_se"]].to_string())

    # --8<-- [start:trumpet]
    loci = gl.load("t2d_loci.tsv", fmt="gwaslab", build="19",
                   other=["GENE", "CLASS"])
    loci.plot_trumpet(trait="binary", n_case=36614, n_control=155150,
                      prevalence=0.1,
                      hue="CLASS",                 # known / novel (chapter 5)
                      anno="GENE", anno_min_effect=0.15,
                      anno_alias={"9:22134094_T_C": "CDKN2A/B"},
                      out="trumpet.png")
    # --8<-- [end:trumpet]

    # --8<-- [start:power]
    gl.get_power(mode="b", genotype_or=1.318, daf=0.0919,
                 n_case=5000, n_control=5000, prevalence=0.1)
    # --8<-- [end:power]
    for nc, nn in [(N_CASE, N_CONTROL), (5000, 5000)]:
        p = gl.get_power(mode="b", genotype_or=1.318, daf=0.0919, n_case=nc, n_control=nn,
                         prevalence=0.1, verbose=False)
        print(f"power n_case={nc} n_control={nn}: {p:.3f}")

    # --8<-- [start:power_curves]
    gl.plot_power(trait="binary", power=[0.8],
                  n_case=[2000, 10000, 36614], n_control=[155150],
                  prevalence=[0.1],
                  out="power_by_cases.png")
    # --8<-- [end:power_curves]

    collect_figures("trumpet.png", "power_by_cases.png")


if __name__ == "__main__":
    main()
