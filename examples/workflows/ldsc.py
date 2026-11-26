from argparse import ArgumentParser
from pathlib import Path

import gwaslab_agent as gl


def main():
    here = Path(__file__).resolve().parent
    repo = here.parents[1]
    parser = ArgumentParser(description="Run LDSC on BBJ sumstats.")
    parser.add_argument(
        "--out-dir", type=Path, default=here / "output/ldsc"
    )
    parser.add_argument("--bmi", type=Path, help="BBJ BMI GWAS-SSF")
    args = parser.parse_args()
    if args.bmi is not None and not args.bmi.is_file():
        parser.error(f"BMI file not found: {args.bmi}")
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)

    ref = repo / "test/ref"
    ld = str(ref / "eas_ldscores" / "@")
    path = ref / "bbj_t2d_hm3_chr7_variants.txt.gz"
    t2d = gl.load(path, fmt="gwaslab", build="19")
    t2d.basic_check(remove=True, remove_dup=True)
    h2 = t2d.estimate_h2_by_ldsc(
        ref_ld_chr=ld, w_ld_chr=ld, munge=True, out=out / "h2.tsv"
    )
    h2_columns = ["h2_obs", "h2_se", "Intercept"]
    print(h2[h2_columns].to_string(index=False))

    if args.bmi is not None:
        bmi = gl.load(args.bmi, fmt="ssf", build="19")
        # Add HapMap3 rsIDs and the reported sample size.
        files = bmi.save(
            fmt="gwaslab", out=out / "bmi", tab_fmt="parquet",
            hapmap3=True, sample_size=163_835, write_log=False,
        )
        del bmi
        bmi = gl.load(
            files["sumstats"], fmt="gwaslab", tab_fmt="parquet",
            build="19",
        )
        bmi.basic_check(remove=True, remove_dup=True)
        bmi_gsf = out / "bmi.gsf"
        bmi.save(fmt="gsf", out=bmi_gsf)
        del bmi
        rg = t2d.estimate_rg_by_ldsc(
            other_traits=[str(bmi_gsf)], trait_names=["T2D", "BMI"],
            ref_ld_chr=ld, w_ld_chr=ld, out=out / "rg.tsv",
        )
        rg_columns = ["p1", "p2", "rg", "se", "p"]
        print(rg[rg_columns].to_string(index=False))


if __name__ == "__main__":
    main()
