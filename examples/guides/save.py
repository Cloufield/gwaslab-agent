"""Code shown in docs/guides/load-save/save.md (included between the snippet markers).

Runs on repository data: BBJ type 2 diabetes sumstats (GRCh37) in ``test/ref``. Writes its
files into the current directory.
"""

from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
T2D = str(REPO / "test" / "ref" / "bbj_t2d_hm3_chr7_variants.txt.gz")


def main():
    import gwaslab as gl

    s = gl.load(T2D, fmt="gwaslab", build="19", verbose=False)
    s.basic_check(verbose=False)

    # --8<-- [start:quick]
    s.save(fmt="ldsc", out="t2d")          # t2d.ldsc.tsv.gz and t2d.ldsc.log
    # --8<-- [end:quick]
    assert Path("t2d.ldsc.tsv.gz").exists() and Path("t2d.ldsc.log").exists()

    # --8<-- [start:formats]
    s.save(fmt="gwaslab", out="t2d")       # t2d.gwaslab.tsv.gz: all reserved columns
    s.save(fmt="ssf", out="t2d")           # GWAS Catalog summary statistics format
    s.save(fmt="metal", out="t2d")         # METAL input
    # --8<-- [end:formats]
    for name in ("t2d.gwaslab.tsv.gz", "t2d.ssf.tsv.gz", "t2d.metal.tsv.gz"):
        assert Path(name).exists(), name

    # --8<-- [start:ldsc]
    s.save(fmt="ldsc", out="t2d", hapmap3=True, exclude_hla=True)   # t2d.hapmap3.noMHC.ldsc.tsv.gz
    # --8<-- [end:ldsc]
    assert Path("t2d.hapmap3.noMHC.ldsc.tsv.gz").exists()

    # --8<-- [start:vcf]
    s.save(fmt="vcf", out="t2d", bgzip=True, tabix=True)   # t2d.vcf.gz and t2d.vcf.gz.tbi
    # --8<-- [end:vcf]
    assert Path("t2d.vcf.gz.tbi").exists()

    Path("keep.txt").write_text("rs3094315\nrs3131972\n")
    # --8<-- [start:subset]
    s.save(fmt="gwaslab", out="two", extract="keep.txt")             # IDs in keep.txt (rsID)
    s.save(fmt="gwaslab", out="t2d", exclude_hla=True)              # t2d.noMHC.gwaslab.tsv.gz
    # --8<-- [end:subset]
    import pandas as pd
    assert len(pd.read_csv("two.gwaslab.tsv.gz", sep="\t")) == 2
    assert Path("t2d.noMHC.gwaslab.tsv.gz").exists()

    # --8<-- [start:layout]
    s.save(fmt="gwaslab", out="t2d_csv", tab_fmt="csv", gzip=False)  # t2d_csv.gwaslab.csv
    s.save(fmt="gwaslab", out="t2d_chr", chr_prefix="chr",           # chr1, chr2, ...
           float_formats={"BETA": "{:.3f}"}, include_status=False)
    # --8<-- [end:layout]
    head = pd.read_csv("t2d_chr.gwaslab.tsv.gz", sep="\t", nrows=1)
    assert head["CHR"][0] == "chr1" and "STATUS" not in head.columns

    # --8<-- [start:gsf]
    s.save(fmt="gsf", out="t2d")           # t2d.gsf
    # --8<-- [end:gsf]
    assert Path("t2d.gsf").exists()


if __name__ == "__main__":
    main()
