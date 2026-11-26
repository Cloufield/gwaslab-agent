"""Code shown in docs/guides/load-save/load.md (included between the snippet markers).

Runs on repository data in ``test/``: BBJ type 2 diabetes sumstats in gwaslab format and a
small file with non-standard headers. Writes its files into the current directory.
"""

from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
T2D = str(REPO / "test" / "ref" / "bbj_t2d_hm3_chr7_variants.txt.gz")
CUSTOM = str(REPO / "test" / "raw" / "duplicate.tsv")
PLAIN = str(REPO / "test" / "raw" / "to_harmonize.tsv")


def main():
    import gwaslab_agent as gl

    path = T2D
    # --8<-- [start:quick]
    s = gl.load(path, fmt="gwaslab", build="19")
    # --8<-- [end:quick]
    assert len(s.data) == 1_103_020

    path = PLAIN  # header: SNPID CHR POS EA NEA EAF BETA SE P N DIRECTION NOTE
    # --8<-- [start:auto]
    # log lists the closest formatbook formats
    s = gl.load(path, fmt="auto", build="19")
    # --8<-- [end:auto]

    path = CUSTOM  # header: rsID SNP CHR POS REF ALT Frq BETA SE P
    # --8<-- [start:columns]
    s = gl.load(path, snpid="SNP", rsid="rsID", chrom="CHR", pos="POS",
                ea="ALT", nea="REF", eaf="Frq", beta="BETA", se="SE",
                p="P", build="19")
    # --8<-- [end:columns]
    assert list(s.data.columns[:6]) == ["SNPID", "rsID", "CHR", "POS", "EA", "NEA"]

    path = T2D
    # --8<-- [start:subset]
    # first 1000 rows
    s = gl.load(path, fmt="gwaslab", nrows=1000)
    # these columns only
    s = gl.load(path, fmt="gwaslab",
                include=["SNPID", "CHR", "POS", "EA", "NEA",
                         "BETA", "SE", "P"])
    # chromosome 7 only
    s = gl.load(path, fmt="gwaslab", chrom_pat="^7$")
    # --8<-- [end:subset]
    assert set(s.data["CHR"].astype(str)) == {"7"}

    table = pd.read_csv(T2D, sep="\t")
    Path("by_chr").mkdir(exist_ok=True)
    for chrom in (1, 2):
        table[table["CHR"] == chrom].to_csv(f"by_chr/t2d_chr{chrom}.tsv.gz", sep="\t", index=False)
    # --8<-- [start:split]
    # t2d_chr1, t2d_chr2, ...
    s = gl.load("by_chr/t2d_chr@.tsv.gz", fmt="gwaslab", build="19")
    # --8<-- [end:split]
    assert set(s.data["CHR"].astype(str)) == {"1", "2"}

    # --8<-- [start:meta]
    s = gl.load(T2D, fmt="gwaslab", build="19", study="BBJ_T2D",
                trait="Type 2 diabetes", ancestry="EAS")
    # --8<-- [end:meta]

    # --8<-- [start:gsf]
    # t2d.gsf: data, meta and step history
    s.save(fmt="gsf", out="t2d")
    # fmt is read from the extension
    s = gl.load("t2d.gsf")
    # --8<-- [end:gsf]
    assert s.meta["gwaslab"]["ancestry"] == "EAS"


if __name__ == "__main__":
    main()
