"""Run the chicken EN2 and Arabidopsis FT10 workflows with bundled data."""

import json
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path

import gwaslab_agent as gl

HERE = Path(__file__).resolve().parent
DATA = HERE / "non_human_data"
CHICKEN_PAPER = "https://doi.org/10.1186/s40104-022-00744-w"
CHICKEN_TABLE = "https://pmc.ncbi.nlm.nih.gov/articles/PMC9361671/#Tab4"
CHICKEN_GTF = (
    "https://ftp.ensembl.org/pub/release-104/gtf/gallus_gallus/Gallus_gallus.GRCg6a.104.gtf.gz"
)
FT10_PAPER = "https://doi.org/10.3389/fpls.2022.932512"
FT10_SOURCE = (
    "https://raw.githubusercontent.com/grimmlab/phenotype_prediction/"
    "c046e09fd767c99f21c8569c6cc29ff769b29d88/GWAS_results/ld_pruned_gwas_results_FT10.csv"
)
CHICKEN_REGION = "Z:10000000-13200000"
CHICKEN_THRESHOLD = 6.43e-6


def input_record(path, source):
    return {"file": path.name, "source": source, "sha256": sha256(path.read_bytes()).hexdigest()}


def load_and_check(path, out, *, species, build, trait, paper, source, **columns):
    out.mkdir(parents=True, exist_ok=True)
    study = gl.load(path, fmt="gwaslab", species=species, build=build, trait=trait, verbose=False, **columns)
    before = len(study.data)
    study.basic_check(remove=True, verbose=False)
    study.save(fmt="gsf", out=out / "qc.gsf", write_log=False, verbose=False)
    return study, {
        "species": study.species,
        "build": build,
        "build_code": study.build,
        "trait": trait,
        "paper": paper,
        "inputs": [input_record(path, source)],
        "before_qc": before,
        "after_qc": len(study.data),
    }


def run_chicken(out):
    from matplotlib import pyplot as plt

    # --8<-- [start:chicken]
    study, report = load_and_check(
        DATA / "chicken-en2.tsv", out, species="gallus gallus", build="GRCg6a", trait="EN2",
        paper=CHICKEN_PAPER, source=CHICKEN_TABLE,
    )
    study.filter_region(region=CHICKEN_REGION, verbose=False)
    gl.io.write_table(study.data, out / "region.tsv")
    leads = study.get_lead(sig_level=CHICKEN_THRESHOLD, use_p=True, out=out / "leads.tsv", verbose=False)

    gtf = DATA / "chicken-GRCg6a-ensembl104-Z.gtf"
    fig = study.plot_region(
        region=CHICKEN_REGION, sig_level=CHICKEN_THRESHOLD, gtf=gtf, show_recombination=False,
        title="Chicken egg number (EN2) · Reported associations",
        style_overrides={"figure.width": "double", "save.dpi": 180},
        out=out / "region.png", verbose=False,
    )
    plt.close(fig)
    # --8<-- [end:chicken]
    report["inputs"].append(input_record(gtf, CHICKEN_GTF))
    report.update(region=CHICKEN_REGION, region_variants=len(study.data), sig_level=CHICKEN_THRESHOLD,
                  lead_count=len(leads))
    return report


def run_arabidopsis(out):
    from matplotlib import pyplot as plt

    # --8<-- [start:arabidopsis]
    study, report = load_and_check(
        DATA / "arabidopsis-ft10.csv.gz", out, species="arabidopsis thaliana", build="TAIR10", trait="FT10",
        paper=FT10_PAPER, source=FT10_SOURCE, sep=",", snpid="snp_id", p="p_value", other=["GWAS_hit"],
    )
    top = study.data.nsmallest(10, "P")[["SNPID", "CHR", "POS", "P", "GWAS_hit"]]
    gl.io.write_table(top, out / "top-variants.tsv")
    fig = study.plot_mqq(
        sig_level=None, title="Arabidopsis flowering time at 10 °C (FT10)",
        style_overrides={"scatter.significant_scale": 1, "save.dpi": 180},
        out=out / "manhattan-qq.png", verbose=False,
    )
    plt.close(fig)
    # --8<-- [end:arabidopsis]
    report.update(chromosomes=sorted(int(chrom) for chrom in study.data["CHR"].unique()),
                  reported_hits=int(study.data["GWAS_hit"].eq(1).sum()),
                  top_variant=top.iloc[0].to_dict())
    return report


def main(argv=None):
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, default=HERE / "output" / "non-human")
    args = parser.parse_args(argv)

    import matplotlib

    matplotlib.use("Agg")
    for name, run in (("chicken", run_chicken), ("arabidopsis", run_arabidopsis)):
        out = args.out_dir / name
        report = run(out)
        report_path = out / "run.json"
        report_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print(f"Results: {report_path}")


if __name__ == "__main__":
    main()
