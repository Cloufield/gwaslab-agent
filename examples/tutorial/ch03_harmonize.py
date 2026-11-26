"""Chapter 3 (docs/tutorial/03-harmonize.md): build, rsIDs, alignment with the reference."""

from _common import collect_figures, enter_work


def main():
    enter_work()
    import gwaslab_agent as gl

    # --8<-- [start:build]
    s = gl.load("t2d_qc.gsf")
    s.infer_build()
    # --8<-- [end:build]

    # --8<-- [start:rsid]
    s.assign_rsid(ref_path="hm3_rsid.txt.gz")
    # --8<-- [end:rsid]
    assert s.data["rsID"].notna().sum() == 1_099_690

    # --8<-- [start:harmonize]
    s.harmonize(basic_check=False,
                ref_seq="chr7.fa.gz",               # reference genome
                ref_infer="1kg_eas_chr7.vcf.gz")    # allele frequencies
    # --8<-- [end:harmonize]

    # --8<-- [start:align]
    st = s.lookup_status()
    st.groupby("align", observed=True)["Count"].sum()
    # --8<-- [end:align]
    print(st.groupby("align", observed=True)["Count"].sum().to_string())
    print(st.groupby(["align", "fixed"], observed=True)["Count"].sum().to_string())
    print(st.groupby("strand", observed=True)["Count"].sum().to_string())

    # --8<-- [start:af]
    s.check_af(ref_path="1kg_eas_chr7.vcf.gz")
    s.plot_daf(out="daf.png")
    # --8<-- [end:af]
    print(s.data["DAF"].describe().to_string())

    # --8<-- [start:save]
    s.save(fmt="gsf", out="t2d_hm")
    # --8<-- [end:save]

    collect_figures("daf.png")


if __name__ == "__main__":
    main()
