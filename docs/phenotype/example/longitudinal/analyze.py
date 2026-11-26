"""Run the worked phenotype analysis and regenerate its three figures."""

import argparse
from pathlib import Path

import gwaslab_agent as gl
from gwaslab_agent.viz.layout.save import save_figure


def analyze(config, out):
    out.mkdir(parents=True, exist_ok=True)
    study = gl.PhenotypeStudy.from_config(config)
    print(study.report.to_string(index=False))
    fields = ["SBP_adj", "DBP_adj"]
    for name, definition in study.derivations.items():
        values = study.to_phenotype(**definition).data[fields]
        print(
            name,
            "SBP:",
            values.SBP_adj.count(),
            "DBP:",
            values.DBP_adj.count(),
            "both:",
            len(values.dropna()),
        )

    mean = study.to_phenotype(**study.derivations["mean"])
    covars = ["age", "PC1", "PC2"]
    sample = mean.select_samples(trait="SBP_adj", covariates=covars)
    # Keep the GWAS adjustment columns available for the joint association model.
    sample.export_gwas(out / "gwas", trait="SBP_adj", covariates=covars, include_history=True)
    print("GWAS N:", len(sample.data))
    fit = mean.pca(fields)
    print("PCA N:", len(fit.scores))
    print(fit.variance.to_string(index=False))
    figures = {}
    # --8<-- [start:ancestry]
    figures["ancestry"] = mean.plot_ancestry_pcs(group="population", analysis=sample)
    # --8<-- [end:ancestry]
    # --8<-- [start:pcs]
    figures["blood_pressure_pcs"] = mean.plot_pcs(fit, group="population")
    # --8<-- [end:pcs]
    # --8<-- [start:age]
    figures["age"] = sample.plot_covariates(["age"], group="population")
    # --8<-- [end:age]
    for name, fig in figures.items():
        save_figure(fig, out / f"{name}.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path("study.yaml"))
    parser.add_argument("--out", type=Path, default=Path("results"))
    args = parser.parse_args()
    analyze(args.config, args.out)
