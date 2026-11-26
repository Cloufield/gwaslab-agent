"""Clumping, MR, and participant-level scoring for the BBJ showcase."""

import subprocess

import _end_to_end_bbj as bbj
import numpy as np
import pandas as pd
import pysam
from _end_to_end_data import SEED
from _end_to_end_full import (
    AUTOSOMES,
    BBJ_COUNTS,
    EXPOSURE_COLUMNS,
    SIGNIFICANT,
    autosomal_contigs,
    read_input,
    shared_studies,
)
from scipy.special import expit

import gwaslab_agent as gl
from gwaslab_agent.common.errors import InputError

SCORE_REGION = "7:126253550-128253550"
SCORE_NAME = "T2D_PRS"
CASE = "T2D_simulated"
COVARIATES = {"age_simulated": "quantitative", "PC1": "quantitative", "PC2": "quantitative"}
CASE_FORMULA = "logit(p) = -1.25 + 0.65 * z(T2D_PRS) + 0.035 * (age_simulated - 55)"


def significant_rows(study):
    rows = study.data.loc[study.data["CHR"].isin(AUTOSOMES) & study.data["P"].lt(SIGNIFICANT), EXPOSURE_COLUMNS]
    return rows.dropna(subset=EXPOSURE_COLUMNS)


def make_panel(vcf, candidates, prefix):
    """Extract allele-matched indexed reference sites and prepare a small PLINK fileset."""
    positions = {}
    for row in candidates[["CHR", "POS", "EA", "NEA", "SNPID"]].itertuples(index=False):
        alleles = tuple(sorted((row.EA, row.NEA)))
        positions.setdefault(int(row.CHR), {}).setdefault(int(row.POS), {}).setdefault(alleles, set()).add(row.SNPID)

    subset = prefix.with_suffix(".vcf.gz")
    matched = set()
    with (read_input("--ld-vcf", vcf), pysam.VariantFile(str(vcf)) as source,
          pysam.VariantFile(str(subset), "wz", header=source.header) as output):
        contigs = autosomal_contigs(source)
        for chrom, sites in sorted(positions.items()):
            if chrom not in contigs:
                continue
            for pos, wanted in sorted(sites.items()):
                for record in source.fetch(contigs[chrom], pos - 1, pos):
                    if record.pos != pos or not record.alts or len(record.alts) != 1:
                        continue
                    ids = wanted.pop(tuple(sorted((record.ref, record.alts[0]))), None)
                    if ids:
                        record.id = f"{chrom}:{pos}:{record.ref}:{record.alts[0]}"
                        matched.update(ids)
                        output.write(record)
    if not matched:
        raise InputError(f"No matched variants in {vcf.name} for {prefix.name}. Check the reference build and alleles.")
    cmd = ["plink2", "--vcf", str(subset), "--make-pgen", "--threads", "1", "--out", str(prefix)]
    completed = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if completed.returncode:
        raise InputError(f"PLINK 2 could not import {subset.name}: {completed.stderr.strip() or completed.stdout[-1000:]}")
    return matched


def freq_check(locus, results, figures):
    from matplotlib import pyplot as plt

    # --8<-- [start:bbj_daf]
    block = gl.io.open_genotypes(bbj.VCF, build=bbj.BUILD).read(region=bbj.REGION)
    panel = block.variants.data.rename(columns={"COUNTED_ALLELE": "EA", "REF": "NEA"})
    panel = panel.assign(RAF=np.nanmean(block.values, axis=1) / 2)
    panel = panel.loc[panel["ALTS"].str.len().eq(1), ["CHR", "POS", "EA", "NEA", "RAF"]]
    reversed_panel = panel.assign(EA=panel["NEA"], NEA=panel["EA"], RAF=1 - panel["RAF"])
    keys = ["CHR", "POS", "EA", "NEA"]
    panel = pd.concat([panel, reversed_panel]).drop_duplicates(keys, keep=False)
    aligned = locus.data.merge(panel, how="left", on=keys, validate="many_to_one")
    aligned["DAF"] = aligned["EAF"] - aligned["RAF"]
    gl.io.write_table(aligned[["SNPID", *keys, "EAF", "RAF", "DAF"]], results / "pax4-daf.tsv")
    view = locus.copy()
    view.data = aligned
    plt.close(view.plot_daf(title="BBJ T2D vs 1000 Genomes EAS at PAX4", out=figures / "pax4-daf.png"))
    # --8<-- [end:bbj_daf]
    return {"matched_frequencies": int(aligned["DAF"].notna().sum())}


def mr_analysis(study, bmi, vcf, inputs, results, figures):
    candidates = significant_rows(bmi)
    prefix = inputs / "mr-reference"
    matched = make_panel(vcf, candidates, prefix)
    # --8<-- [start:koges_mr]
    clumped = bmi.clump(pfile=str(prefix), clump_p1=SIGNIFICANT, clump_p2=SIGNIFICANT,
                        clump_r2=0.01, clump_kb=10_000, out=results / "mr-clumps.tsv", verbose=False)
    audit = candidates[["SNPID", "CHR", "POS", "EA", "NEA", "P"]].copy()
    audit["LD_REFERENCE_MATCH"] = audit["SNPID"].isin(matched)
    audit["CLUMP_INDEX"] = audit["SNPID"].isin(clumped.get("SNPID", []))
    index_study = bmi.copy()
    index_study.data = clumped.reindex(columns=bmi.data.columns)
    pair = shared_studies(index_study, study) if len(clumped) else None
    aligned = pair.data if pair is not None else pd.DataFrame(columns=EXPOSURE_COLUMNS)
    audit["OUTCOME_MATCH"] = audit["SNPID"].isin(aligned["SNPID"])

    # Exclude strand-ambiguous SNPs from the instrument set.
    alleles = aligned["EA"].astype("string") + aligned["NEA"].astype("string")
    palindromic = alleles.isin(["AT", "TA", "CG", "GC"])
    instruments = aligned.loc[~palindromic, ["SNPID"]]
    audit["NONPALINDROMIC_INSTRUMENT"] = audit["SNPID"].isin(instruments["SNPID"])
    candidate_path = gl.io.write_table(instruments, results / "mr-candidates.tsv")
    files = {}
    if len(instruments) >= 3:
        files = pair.run_two_sample_mr(instruments=candidate_path, f_check=10, binary_outcome=True,
                                       ncase_outcome=BBJ_COUNTS["cases"], ncontrol_outcome=BBJ_COUNTS["controls"],
                                       methods=["mr_ivw", "mr_weighted_median", "mr_egger_regression"],
                                       seed=SEED, strobe_mr=True, out=results / "mr", verbose=False)
    # --8<-- [end:koges_mr]
    fitted = pd.read_csv(files["strobe_mr_instruments"], sep="\t") if files else pd.DataFrame(columns=["SNPID", "F"])
    audit["RETAINED"] = audit["SNPID"].str.lower().isin(fitted["SNPID"].str.lower())
    flags = audit.columns[6:]
    audit["F_RETAINED"] = audit["SNPID"].str.lower().map(fitted.set_index(fitted["SNPID"].str.lower())["F"])
    gl.io.write_table(audit, results / "mr-instrument-audit.tsv")
    counts = {column.lower(): int(audit[column].sum()) for column in flags}
    counts["significant"] = len(candidates)
    if counts["retained"] < 3:
        return {**counts, "status": "insufficient_instruments", "reason": "Fewer than three instruments after alignment and F > 10"}

    plot_mr(fitted, files, figures)
    return {**counts, "status": "ok", "seed": SEED,
            "files": {name: str(path.relative_to(results.parent)) for name, path in files.items()}}


def plot_mr(fitted, files, figures):
    from matplotlib import pyplot as plt

    # --8<-- [start:koges_mr_figures]
    methods = pd.read_csv(files["mr"])
    singles = pd.read_csv(files["singlesnp"])
    individual = singles.loc[~singles["SNP"].str.startswith("All - ")]
    ivw = singles.loc[singles["SNP"].eq("All - Inverse variance weighted")].assign(SNP="IVW (all instruments)")
    omitted = pd.read_csv(files["leaveoneout"])
    omitted["SNP"] = omitted["SNP"].replace({"All": "All instruments"})
    forest_options = {"beta_col": "b", "se_col": "se", "meta": False, "ratio": False,
                      "xlabel": "Effect on BBJ T2D (log odds, 95% CI)", "style_overrides": {"figure.width": "onehalf"}}
    for table, label, title, name in (
        (methods, "method", "KoGES BMI → BBJ T2D", "mr-estimates"),
        (pd.concat([individual, ivw]), "SNP", "Single-variant Wald ratios and IVW", "mr-single-snp"),
        (omitted, "SNP", "Leave-one-out IVW", "mr-leave-one-out"),
    ):
        plt.close(gl.plot_forest(table, study_col=label, title=title, out=figures / f"{name}.png", **forest_options))

    # Orient both effects to the BMI-increasing allele used by MR-Egger.
    x = fitted["BETA_1"].abs()
    y = fitted["BETA_2"] * np.sign(fitted["BETA_1"])
    fig, (ax, funnel) = plt.subplots(1, 2, figsize=(8.2, 3.55), layout="constrained")
    point_color = "#566574"
    ax.errorbar(x, y, xerr=fitted["SE_1"], yerr=fitted["SE_2"], fmt="o", color=point_color, ms=4)
    funnel.scatter(individual["b"], 1 / individual["se"], color=point_color, s=18)
    fits = methods.set_index("method")["b"]
    intercept = pd.read_csv(files["pleiotropy"])["egger_intercept"].iloc[0]
    guide = np.array([0, (x + fitted["SE_1"]).max()])
    for method, label, offset, color, line in (
        ("Inverse variance weighted", "IVW", 0, "#197697", "-"),
        ("MR Egger", "MR-Egger", intercept, "#C46B31", "--"),
    ):
        slope = fits.get(method, np.nan)
        if np.isfinite(slope) and np.isfinite(offset):
            ax.plot(guide, guide * slope + offset, color=color, linestyle=line, label=label)
            funnel.axvline(slope, color=color, linestyle=line)
    ax.set(title="MR scatter", xlabel="KoGES BMI effect (β)", ylabel="BBJ T2D effect (log odds)")
    funnel.set(title="Funnel plot", xlabel="Single-variant Wald ratio", ylabel="Precision (1 / SE)")
    ax.legend(frameon=False)
    fig.savefig(figures / "mr-scatter-funnel.png", dpi=180)
    plt.close(fig)
    # --8<-- [end:koges_mr_figures]


def regional_prs(study, inputs, results, figures):
    from matplotlib import pyplot as plt

    # --8<-- [start:bbj_prs]
    region = study.copy()
    region.filter_region(region=SCORE_REGION, verbose=False)
    region.harmonize(basic_check=False, ref_seq=bbj.REF / "chr7.fasta.gz", verbose=False)
    candidates = significant_rows(region)
    prefix = inputs / "prs-reference"
    matched = make_panel(bbj.VCF, candidates, prefix)
    weights = region.clump(pfile=str(prefix), clump_p1=SIGNIFICANT, clump_p2=SIGNIFICANT,
                           clump_r2=0.01, clump_kb=250, verbose=False)
    if weights.empty:
        raise InputError("No BBJ T2D clumps are available for regional PRS")
    gl.io.write_table(weights[EXPOSURE_COLUMNS], results / "prs-weights.tsv")

    model = region.copy()
    model.data = weights
    scores = model.calculate_prs(pfile=str(prefix), verbose=False)
    scores = scores.rename(columns={"#IID": "IID", "SCORE1_SUM": SCORE_NAME})[["IID", SCORE_NAME]]
    score_path = gl.io.write_table(scores, results / "prs-scores.tsv")
    # --8<-- [end:bbj_prs]

    # --8<-- [start:bbj_participants]
    panel_samples = gl.io.open_genotypes(bbj.VCF, build=bbj.BUILD).samples
    target = panel_samples.merge(scores, on="IID", how="inner", validate="one_to_one").sort_values("IID")
    rng = np.random.default_rng(SEED)
    target["age_simulated"] = rng.integers(40, 76, len(target))
    sd = target[SCORE_NAME].std(ddof=0)
    if not np.isfinite(sd) or sd <= 0:
        raise InputError("Regional PRS has no usable variation across samples")
    z = (target[SCORE_NAME] - target[SCORE_NAME].mean()) / sd
    probability = expit(-1.25 + 0.65 * z + 0.035 * (target["age_simulated"] - 55))
    target[CASE] = rng.binomial(1, probability)

    pcs = bbj.REPO / "docs/phenotype/example/longitudinal/ancestry.tsv"
    phenotype = gl.Phenotype(target[["IID", CASE, "age_simulated"]], traits={CASE: "binary"},
                             covariates={"age_simulated": "quantitative"})
    phenotype = phenotype.add_covariates(pcs, fields={"PC1": "quantitative", "PC2": "quantitative"})
    gl.io.write_table(phenotype.qc(), results / "participant-qc.tsv")
    gl.io.write_table(phenotype.data, results / "participants-simulated.tsv")
    complete = phenotype.select_samples(trait=CASE, covariates=list(COVARIATES), samples=panel_samples)
    complete.export_gwas(results / "participant-gwas", trait=CASE, covariates=list(COVARIATES), include_history=True)
    evaluation = gl.evaluate_prs(score_path, scores=[SCORE_NAME], traits={CASE: "binary"}, phenotypes=phenotype,
                                 covars=list(COVARIATES), groups=5, out=results / "prs")
    # --8<-- [end:bbj_participants]

    # Bind the display labels to the simulation even if the figures are viewed without the guide.
    plt.close(gl.plot_prs_distribution(target, score=SCORE_NAME, group=CASE, title="Regional PRS by simulated T2D label",
                                        out=figures / "regional-prs-distribution.png"))
    plt.close(gl.plot_prs_roc(evaluation["roc"], title="Regional PRS · simulated T2D (in-sample)",
                             out=figures / "regional-prs-roc.png"))
    plt.close(gl.plot_prs_quantiles(evaluation["quantiles"], title="Regional PRS quintiles · simulated T2D",
                                   out=figures / "regional-prs-quantiles.png"))
    metrics = pd.read_csv(evaluation["metrics"], sep="\t").iloc[0]
    return {"region": SCORE_REGION, "significant_variants": len(candidates), "ld_reference_match": len(matched),
            "weights": len(weights), "scored": len(scores), "evaluated": int(metrics["N"]),
            "simulated_cases": int(metrics["N_CASE"]), "seed": SEED, "simulated_case_formula": CASE_FORMULA,
            "auc_null": float(metrics["AUC_NULL"]), "auc_full": float(metrics["AUC_FULL"]),
            "delta_r2": float(metrics["DELTA_R2"])}
