"""Code shown in docs/guides/analysis/genomic-sem.md (included between the snippet markers).

Allergic disease in BioBank Japan (Sakaue et al. 2021, GWAS Catalog): asthma, atopic
dermatitis (AD) and allergic rhinitis (AR). Downloads three GWAS-SSF files (about 530 MB
each) into examples/0_sample_data/ when they are not there, and uses the EAS LD scores and
the HapMap3 rsID table in test/ref/. Writes files into the current directory. About 15
minutes, most of it the downloads and the genome-wide SEM GWAS.
"""

from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SAMPLE = REPO / "examples" / "0_sample_data"
REF = REPO / "test" / "ref"


def main():
    import gwaslab_agent as gl

    # --8<-- [start:download]
    gcst = {"ASTHMA": "GCST90018575", "AD": "GCST90018564",
            "AR": "GCST90018572"}
    paths = {}
    for name, acc in gcst.items():
        paths[name] = gl.download_sumstats(acc, harmonised=False,
                                           output_dir=str(SAMPLE))
    # --8<-- [end:download]

    hm3_rsid = str(REF / "1kg_dbsnp151_hg19_auto_hm3_chr7_variants.txt.gz")
    # --8<-- [start:qc]
    studies = []
    for name in gcst:
        s = gl.load(paths[name], fmt="ssf", build="19", trait=name)
        s.basic_check(remove=True, remove_dup=True)
        s.filter_variants(kind="hapmap3")
        s.assign_rsid(ref_path=hm3_rsid)   # LDSC matches by rsID
        studies.append(s)
    m = gl.SumstatsMulti(studies)          # names: ASTHMA, AD, AR
    # --8<-- [end:qc]
    assert m.names == ["ASTHMA", "AD", "AR"]

    ld = str(REF / "eas_ldscores") + "/"
    # --8<-- [start:gcov]
    # cases + controls; cases / (cases + controls)
    gcov = m.estimate_gcov_by_ldsc(
        ref_ld_chr=ld, get_hm3=False,
        sample_sizes=[175948, 168103, 161563],
        sample_prevalences=[0.074, 0.0256, 0.0489],
        population_prevalences=[0.07, 0.1, 0.3],
        save_gcov="allergy_gcov.json")
    # --8<-- [end:gcov]
    rg = gcov.set_index(["TRAIT_1", "TRAIT_2"])["RG"]
    assert 0.4 < rg[("ASTHMA", "AR")] < 0.6

    # --8<-- [start:fit]
    fit = m.fit_sem()        # one common factor of all studies
    # --8<-- [end:fit]
    loadings = fit[fit["OP"] == "=~"].set_index("RHS")["STD_GENOTYPE"]
    assert (loadings > 0.3).all()

    # --8<-- [start:gwas]
    factor = m.run_sem_gwas(gcov="allergy_gcov.json",
                            trait_types=["binary"] * 3)
    factor.plot_manhattan(anno="GENENAME",
                          out="allergy_factor_manhattan.png")
    # --8<-- [end:gwas]
    hits = factor.data[factor.data["P"] < 5e-8]
    assert len(hits) > 150 and "rs2300825" in set(hits["rsID"])

    # --8<-- [start:analytic]
    factor_analytic = m.run_sem_gwas(
        gcov="allergy_gcov.json", trait_types=["binary"] * 3,
        analytic=True)
    # --8<-- [end:analytic]
    assert len(factor_analytic.data) == len(factor.data)

    # --8<-- [start:qsnp]
    het = factor.data.nsmallest(3, "P_Q_SNP")
    print(het[["rsID", "CHR", "POS", "BETA", "Q_SNP", "P_Q_SNP"]])
    # --8<-- [end:qsnp]
    assert (het["CHR"] == 2).all()

    # --8<-- [start:user]
    model = """F1 =~ NA*ASTHMA + AD + AR
F1 ~~ 1*F1
F1 ~ SNP"""
    user = m.run_sem_gwas(model, gcov="allergy_gcov.json",
                          trait_types=["binary"] * 3)
    # --8<-- [end:user]
    assert user.data["CONVERGED"].mean() > 0.999
    # inputs of genomic_sem_vs_genomicsem.py (the comparison with R)
    m.to_gsf("allergy")
    factor.save(fmt="gsf", out="allergy_factor")
    user.save(fmt="gsf", out="allergy_user")


if __name__ == "__main__":
    main()
