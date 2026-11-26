"""Code shown in docs/guides/load-save/multiple-studies.md (included between the snippet markers).

Needs the BBJ BMI and height sample data (GWAS-SSF, GRCh37):
``bash examples/0_sample_data/download_sample_data.sh``. Writes files into the current
directory.
"""

from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SAMPLE = REPO / "examples" / "0_sample_data"


def main():
    import gwaslab_agent as gl

    bmi_path, height_path = SAMPLE / "bbj_bmi.txt.gz", SAMPLE / "bbj_height.txt.gz"
    for p in (bmi_path, height_path):
        if not p.exists():
            raise SystemExit(f"missing {p}; run bash examples/0_sample_data/download_sample_data.sh")
    paths = [str(bmi_path), str(height_path)]

    # --8<-- [start:quick]
    m = gl.load_multi(paths, fmt="ssf", names=["BMI", "HEIGHT"],
                      build="19")
    # --8<-- [end:quick]
    assert len(m.data) == 13_479_295
    del m

    # --8<-- [start:checked]
    # chr16 and chr18 only, to keep the example small
    bmi = gl.load(str(bmi_path), fmt="ssf", build="19", trait="BMI",
                  chrom_pat="^(16|18)$")
    height = gl.load(str(height_path), fmt="ssf", build="19",
                     trait="Height", chrom_pat="^(16|18)$")
    bmi.basic_check()
    height.basic_check()
    # names from the traits: BMI, Height
    m = gl.SumstatsMulti([bmi, height])
    # --8<-- [end:checked]
    assert list(m.data.columns[:6]) == ["CHR", "POS", "EA", "NEA", "STATUS_1", "EAF_1"]

    # --8<-- [start:shared]
    # in every study
    shared = gl.SumstatsMulti([bmi, height], keep_all_variants=False)
    # --8<-- [end:shared]
    assert len(shared.data) <= len(m.data)

    # --8<-- [start:long]
    # MC4R; SNPID, rsID or CHR:POS
    long = m.to_long(variant_ids=["18:57851097"])
    # --8<-- [end:long]
    assert list(long["STUDY"]) == ["BMI", "Height"]

    # --8<-- [start:gsf]
    # bmi_height.gsf: one file, all studies
    m.to_gsf("bmi_height")
    m = gl.load_multi(["bmi_height.gsf"])
    # --8<-- [end:gsf]
    assert len(m.studies) == 2


if __name__ == "__main__":
    main()
