"""Chapter 7 (docs/tutorial/07-finemap.md): fine-mapping the PAX4 locus with ABF and SuSiE.

SuSiE (built in) needs plink 1.9 and plink2 on PATH to compute the LD matrix; without
them the ABF part runs and the SuSiE part is skipped (set GWASLAB_AGENT_TUTORIAL_SKIP_SUSIE=1 to
skip it on purpose). The comparison with susieR also needs Rscript and susieR on PATH and
is skipped without them.
"""

import os
import shutil
import subprocess
import time
from pathlib import Path

from _common import collect_figures, enter_work

LEAD = "7:127253550_C_T"   # rs2233580, PAX4


def susie_available():
    if os.environ.get("GWASLAB_AGENT_TUTORIAL_SKIP_SUSIE"):
        return False
    return all(shutil.which(t) for t in ("plink", "plink2"))


def susier_available():
    if not shutil.which("Rscript"):
        return False
    ok = subprocess.run(["Rscript", "-e", "library(susieR)"], capture_output=True)
    return ok.returncode == 0


def main():
    enter_work()
    import gwaslab_agent as gl
    import pandas as pd

    # --8<-- [start:abf]
    s = gl.load("t2d_hm.gsf")
    abf = s.run_abf_finemapping(variant_ids=["7:127253550_C_T"], window_kb=500,
                                out="abf_pax4.tsv")
    abf.sort_values("PIP", ascending=False).head(4)[["rsID", "P", "PIP", "CREDIBLE_SET"]]
    # --8<-- [end:abf]
    print(abf.sort_values("PIP", ascending=False).head(4)[["rsID", "P", "PIP", "CREDIBLE_SET"]].to_string())
    assert set(abf.loc[abf["CREDIBLE_SET"], "rsID"]) == {"rs2233580", "rs3757787"}

    if not susie_available():
        print("SuSiE skipped: needs plink and plink2")
        return

    # --8<-- [start:ref]
    import subprocess
    subprocess.run(["plink2", "--vcf", "1kg_eas_chr7.vcf.gz",
                    "--set-all-var-ids", "@:#_$r_$a",
                    "--new-id-max-allele-len", "100", "missing",
                    "--mac", "1",
                    "--make-bed", "--out", "1kg_eas_chr7_ids"], check=True)
    # --8<-- [end:ref]

    # --8<-- [start:ld]
    files = s.calculate_ld_matrix(bfile="1kg_eas_chr7_ids",
                                  loci=["7:127253550_C_T"], window_kb=500,
                                  out="finemap")
    # --8<-- [end:ld]

    # --8<-- [start:susie1]
    one = s.run_susie_rss(L=1, show_diagnostic=False, out="susie_L1.tsv")
    one[one["CREDIBLE_SET_INDEX"] > 0]
    # --8<-- [end:susie1]
    print(one[one["CREDIBLE_SET_INDEX"] > 0].to_string())

    t0 = time.perf_counter()
    # --8<-- [start:susie]
    pipcs = s.run_susie_rss(L=10, out="susie_L10.tsv")
    s.get_cs_lead()
    # --8<-- [end:susie]
    t_py = time.perf_counter() - t0
    print(s.get_cs_lead().to_string())
    # the LD export writes into a new finemap/locus-ld-*/ directory on every run
    ld_dir = Path(pd.read_csv(files["filelist"], sep="\t")["LD_R_MATRIX"].iloc[0]).parent
    shutil.copy(ld_dir / "BBJ_T2D_7_127253550_C_T_500_susie.png", "susie_diagnostic.png")

    ann = pipcs.merge(s.data[["SNPID", "rsID", "EAF", "P"]], on="SNPID")
    cs = ann[ann["CREDIBLE_SET_INDEX"] > 0].sort_values(["CREDIBLE_SET_INDEX", "PIP"],
                                                       ascending=[True, False])
    print(cs[["CREDIBLE_SET_INDEX", "rsID", "POS", "EAF", "P", "PIP"]].to_string())
    print(ann[ann["SNPID"] == LEAD][["rsID", "P", "PIP", "CREDIBLE_SET_INDEX"]].to_string())

    # --8<-- [start:panels]
    gl.plot_panels(
        {"panels": [
            {"kind": "regional", "data": "t2d", "ld_vcf": "1kg_eas_chr7.vcf.gz",
             "lead": ["7:127253550_C_T"], "title": "T2D"},
            {"kind": "pip", "pipcs": "susie"},
            {"kind": "genes"},
        ]},
        region="7:127003550-127753550",
        data={"t2d": s, "susie": pipcs},
        style_overrides={"figure.width": "double"},
        out="finemap_panels.png")
    # --8<-- [end:panels]

    collect_figures("susie_diagnostic.png", "finemap_panels.png")

    if not susier_available():
        print("susieR comparison skipped: needs Rscript and susieR")
        return

    t0 = time.perf_counter()
    # --8<-- [start:compare]
    r_pipcs = s.run_susie_rss(L=10, backend="R", out="susie_L10_R.tsv")
    both = pipcs.merge(r_pipcs, on="SNPID", suffixes=("_py", "_R"))
    print("largest PIP difference:", (both["PIP_py"] - both["PIP_R"]).abs().max())
    print("same credible sets:", (both["CREDIBLE_SET_INDEX_py"] == both["CREDIBLE_SET_INDEX_R"]).all())
    # --8<-- [end:compare]
    t_r = time.perf_counter() - t0
    top = both.sort_values("PIP_py", ascending=False).head(5)
    print(top[["SNPID", "PIP_py", "PIP_R", "CREDIBLE_SET_INDEX_py", "CREDIBLE_SET_INDEX_R"]].to_string(index=False))
    print(f"time: python {t_py:.1f} s, R {t_r:.1f} s")
    s.pipcs = pipcs


if __name__ == "__main__":
    main()
