from argparse import ArgumentParser
from pathlib import Path

import gwaslab_agent as gl


def main():
    here = Path(__file__).resolve().parent
    parser = ArgumentParser(description="Meta-analyze two cohorts.")
    parser.add_argument(
        "--out-dir", type=Path, default=here / "output/meta-analysis",
    )
    out = parser.parse_args().out_dir
    out.mkdir(parents=True, exist_ok=True)

    cohort_a = gl.load(
        here / "data/cohort-a.tsv", fmt="gwaslab", build="19",
        study="cohort_a",
    )
    cohort_b = gl.load(
        here / "data/cohort-b.tsv", fmt="gwaslab", build="19",
        study="cohort_b",
    )
    for study in (cohort_a, cohort_b):
        study.basic_check(remove=True, remove_dup=True)

    multi = gl.SumstatsMulti(
        [cohort_a, cohort_b], keep_all_variants=True
    )
    result = multi.run_meta_analysis(random_effects=True)
    result.save(fmt="gsf", out=out / "meta.gsf")
    table = result.view_sumstats(out=out / "meta.tsv")
    columns = [
        "SNPID", "EA", "BETA", "N", "DIRECTION", "I2_HET", "P_HET"
    ]
    print(table[columns].to_string(index=False))


if __name__ == "__main__":
    main()
