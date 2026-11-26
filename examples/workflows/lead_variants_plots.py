from argparse import ArgumentParser
from pathlib import Path

import gwaslab_agent as gl


def main():
    here = Path(__file__).resolve().parent
    repo = here.parents[1]
    parser = ArgumentParser(description="Find and plot GWAS leads.")
    parser.add_argument(
        "--out-dir", type=Path,
        default=here / "output/lead-variants-plots",
    )
    out = parser.parse_args().out_dir
    out.mkdir(parents=True, exist_ok=True)

    path = repo / "test/ref/bbj_t2d_hm3_chr7_variants.txt.gz"
    study = gl.load(path, fmt="gwaslab", build="19")
    study.basic_check(remove=True, remove_dup=True)
    leads = study.get_lead(out=out / "leads.tsv")
    study.plot_mqq(out=out / "mqq.png")

    # Center the local plot on the most significant lead on chr7.
    lead = leads.loc[leads["CHR"] == 7].nsmallest(1, "P").iloc[0]
    pos = int(lead["POS"])
    study.plot_region(
        region=f"7:{pos - 500_000}-{pos + 500_000}",
        lead=[lead["SNPID"]],
        show_genes=False,
        show_recombination=False,
        out=out / "regional.png",
    )
    print(f"{len(leads)} lead variants. Chr7 lead {lead['SNPID']}")


if __name__ == "__main__":
    main()
