"""Run the GWASLab v5 end-to-end workflow from a repository checkout."""

import json
import os
import shutil
import subprocess
import sys
from argparse import ArgumentParser
from contextlib import suppress
from hashlib import file_digest
from importlib.util import find_spec
from pathlib import Path
from textwrap import fill

import _end_to_end_bbj as bbj
import numpy as np
import pandas as pd
from _end_to_end_catalog import TUTORIAL_GWAS, TUTORIAL_PGS, check_catalog_sumstats, download_catalog_batch
from _end_to_end_data import BUILD, COVARIATES, REGION, SEED, WINDOW_KB, write_inputs
from scipy.stats import t

import gwaslab_agent as gl

HERE = Path(__file__).resolve().parent


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def prepare_phenotype(cohort, results, trait):
    # --8<-- [start:phenotype]
    study = gl.PhenotypeStudy.from_config(cohort / "study.yaml")
    study.export(results / "assembled")
    phenotype = study.to_phenotype(**study.derivations["mean"])
    gl.io.write_table(phenotype.qc(), results / "phenotype-qc.tsv")

    genotypes = gl.io.open_genotypes(cohort / "genotypes.vcf", build=BUILD)
    block = genotypes.read()
    sample = phenotype.select_samples(trait=trait, covariates=COVARIATES, samples=block.samples)
    sample.export_gwas(results / "gwas", trait=trait, covariates=COVARIATES, include_history=True)
    # --8<-- [end:phenotype]
    return genotypes, block, sample


def scan(block, sample, trait):
    """OLS for this example's complete dosages, adjusting both sides for covariates."""
    # --8<-- [start:scan]
    frame = sample.data
    order = pd.Index(block.samples["IID"]).get_indexer(frame["IID"])
    if (order < 0).any():
        raise ValueError("A selected phenotype sample is missing from the VCF")
    dosage = block.values[:, order].T
    y = frame[trait].to_numpy(dtype=float)
    y = (y - y.mean()) / y.std()
    design = np.column_stack([np.ones(len(y)), frame[COVARIATES].to_numpy(dtype=float)])
    q, _ = np.linalg.qr(design)
    x = dosage - q @ (q.T @ dosage)
    y = y - q @ (q.T @ y)
    ssx = np.square(x).sum(axis=0)
    beta = (y @ x) / ssx
    residual = y[:, None] - x * beta
    df = len(y) - design.shape[1] - 1
    se = np.sqrt(np.square(residual).sum(axis=0) / (df * ssx))

    variants = block.variants.data.rename(columns={"ID": "SNPID", "REF": "NEA", "COUNTED_ALLELE": "EA"})
    table = variants[["SNPID", "CHR", "POS", "NEA", "EA"]].assign(
        BETA=beta, SE=se, P=2 * t.sf(np.abs(beta / se), df), EAF=dosage.mean(axis=0) / 2, N=len(y))
    # --8<-- [end:scan]
    return table


def dirty_table(table):
    flip = table["CHR"].eq(1) & table["POS"].eq(50_001)
    row = table.loc[flip].iloc[0]
    flipped = table.loc[flip].assign(EA=row.NEA, NEA=row.EA, BETA=-row.BETA, EAF=1 - row.EAF)
    invalid = table.iloc[[-1]].assign(SNPID="22:0:A:G", POS=0)
    dirty = pd.concat([table.loc[~flip], flipped, table.iloc[[0]], invalid], ignore_index=True)
    return dirty, str(row.SNPID)


def clean_study(raw, name, fasta, out):
    # --8<-- [start:qc]
    study = gl.load(raw, fmt="gwaslab", build=BUILD, study=name, verbose=False)
    before = len(study.data)
    study.basic_check(remove=True, remove_dup=True, verbose=False)
    after_qc = len(study.data)
    study.lookup_status().reset_index().to_csv(out / "status-qc.tsv", sep="\t", index=False)
    study.harmonize(basic_check=False, ref_seq=fasta, verbose=False)
    study.lookup_status().reset_index().to_csv(out / "status-aligned.tsv", sep="\t", index=False)
    study.save(fmt="gsf", out=out / "aligned.gsf", write_log=False, verbose=False)
    # --8<-- [end:qc]
    return study, {"before_qc": before, "after_qc": after_qc, "aligned": len(study.data)}


def locus_workflow(study, genotypes, inputs, results, figures):
    from matplotlib import pyplot as plt

    # --8<-- [start:loci]
    genes = inputs / "genes.gtf"
    leads = study.get_lead(window_kb=WINDOW_KB, use_p=True, anno=True, gtf_path=genes,
                           out=results / "leads.tsv", verbose=False)
    study.get_novel(known_path=inputs / "known-loci.tsv", window_kb=WINDOW_KB, novel_window_kb=10,
                    use_p=True, out=results / "novelty.tsv", verbose=False)
    lead = str(leads.loc[leads["CHR"].eq(1), "SNPID"].iloc[0])
    plt.close(study.plot_mqq(title="Simulated systolic blood pressure", out=figures / "manhattan-qq.png"))
    plt.close(study.plot_region(region=REGION, lead=[lead], ld_vcf=genotypes.path, gtf=genes,
                                show_recombination=False, out=figures / "regional-ld.png"))
    # --8<-- [end:loci]

    # --8<-- [start:ld]
    block = genotypes.read(region=REGION)
    order = block.variants.data.rename(columns={"ID": "SNPID", "REF": "NEA", "COUNTED_ALLELE": "EA"})
    order = order[["SNPID", "CHR", "POS", "EA", "NEA"]]
    order_path = gl.io.write_table(order, results / "ld-variants.tsv")
    matrix_path = results / "ld-signed-r.tsv"
    np.savetxt(matrix_path, np.corrcoef(block.values), delimiter="\t")
    ld = gl.io.read_ld(matrix_path, variants=order, statistic="r", allele_coding="ea")
    gl.io.write_ld(results / "locus.ld.zip", ld)

    abf = study.run_abf_finemapping(variant_ids=[lead], window_kb=WINDOW_KB,
                                    out=results / "abf.tsv", verbose=False)
    files = study.extract_ld_matrix(ld_map_path=order_path, ld_path=matrix_path, ld_fmt="txt", ld_statistic="r",
                                    ld_map_rename_dic={column: column for column in order},
                                    loci=[lead], window_kb=WINDOW_KB, out=results / "susie", verbose=False)
    susie = study.run_susie_rss(filelist=files["filelist"], L=1, backend="python", show_diagnostic=False,
                                out=results / "susie.tsv", verbose=False)
    # --8<-- [end:ld]

    # --8<-- [start:panels]
    layout = {"panels": [
        {"kind": "regional", "data": "sbp", "title": "Simulated systolic blood pressure",
         "ld_vcf": str(genotypes.path), "lead": [lead], "recombination": False},
        {"kind": "pip", "pipcs": "susie"},
        {"kind": "genes", "gtf": str(genes)},
    ]}
    for extension in ("png", "svg"):
        plt.close(gl.plot_panels(layout, region=REGION, data={"sbp": study, "susie": susie},
                                 style_overrides={"figure.width": "double", "scatter.rasterized": False},
                                 out=figures / f"locus.{extension}", verbose=False))
    # --8<-- [end:panels]
    return leads, lead, {"abf_credible_set": int(abf["CREDIBLE_SET"].sum()),
                        "susie_credible_set": int(susie["CREDIBLE_SET_INDEX"].gt(0).sum())}


def compare_studies(discovery, replication, outcome, leads, lead, results, figures):
    from matplotlib import pyplot as plt

    # --8<-- [start:cross_trait]
    same_trait = gl.SumstatsMulti([discovery, replication], names=["Discovery A", "Discovery B"], verbose=False)
    meta = same_trait.run_meta_analysis(verbose=False)
    meta.save(fmt="gsf", out=results / "meta.gsf", write_log=False, verbose=False)
    gl.io.write_table(meta.data, results / "meta.tsv")

    pair = gl.SumstatsMulti([discovery, outcome], names=["SBP", "DBP"], verbose=False)
    plt.close(pair.plot_miami(out=figures / "miami.png", verbose=False))
    pair.run_coloc_abf(loci=[lead], window_kb=WINDOW_KB, types=["quant", "quant"], sdy=[1., 1.],
                       out=results / "coloc.tsv", verbose=False)
    instruments = leads.sort_values("P").drop_duplicates("CHR")[["SNPID"]]
    candidates = gl.io.write_table(instruments, results / "mr-candidates.tsv")
    mr = pair.run_two_sample_mr(instruments=candidates, methods=["mr_ivw", "mr_egger_regression"],
                                strobe_mr=True, out=results / "mr", verbose=False)
    # --8<-- [end:cross_trait]
    return mr


def evaluate_score(leads, block, target, results, figures):
    from matplotlib import pyplot as plt

    # --8<-- [start:prs]
    weights = leads[["SNPID", "EA", "BETA"]]
    gl.io.write_table(weights, results / "prs-weights.tsv")
    variants = block.variants.data.set_index("ID")
    order = variants.index.get_indexer(weights["SNPID"])
    if (order < 0).any() or not np.array_equal(variants.iloc[order]["COUNTED_ALLELE"], weights["EA"]):
        raise ValueError("The example score requires matching target variants and counted alleles")
    scores = block.samples.assign(SBP_PRS=block.values[order].T @ weights["BETA"].to_numpy(dtype=float))
    score_path = gl.io.write_table(scores, results / "prs-scores.tsv")

    traits = {"SBP_adj": "quantitative", "High_SBP": "binary"}
    phenotype = target.data.assign(High_SBP=target.data["SBP_adj"].ge(125).astype(int))
    phenotype_path = gl.io.write_table(phenotype[["IID", *traits, *COVARIATES]], results / "prs-sample.tsv")
    evaluation = gl.evaluate_prs(score_path, scores=["SBP_PRS"], traits=traits, phenotypes=phenotype_path,
                                 covariates=phenotype_path, covars=COVARIATES, groups=5, out=results / "prs")
    plt.close(gl.plot_prs_roc(evaluation["roc"], out=figures / "prs-roc.png"))
    plt.close(gl.plot_prs_quantiles(evaluation["quantiles"], traits=["SBP_adj"], out=figures / "prs-quantiles.png"))
    # --8<-- [end:prs]


def export_and_replay(study, raw, out, env, *, build, region, name, minimum_rows=100_000):
    from gwaslab_agent.pipeline.outputs import table_checksum

    # --8<-- [start:export]
    # Preserve the source IDs in GSF. The optional SSF variant_id has a different format.
    table = study.data.drop(columns="SNPID")
    ssf = gl.io.write_sumstats(out / f"{name}.ssf.tsv.gz", table, format="ssf", build=build)
    validation = gl.validate_ssf(ssf, minimum_rows=minimum_rows)
    write_json(out / "ssf-validation.json", validation)

    checkpoint = out / "qc-locus.gsf"
    pipeline = out / "steps.yaml"
    replay = out / "replay"
    qc = gl.load(raw, fmt="gwaslab", build=build, verbose=False)
    qc.basic_check(remove=True, remove_dup=True, verbose=False)
    qc.filter_region(region=region, verbose=False)
    qc.save(fmt="gsf", out=checkpoint, write_log=False, verbose=False)

    cli = [sys.executable, "-m", "gwaslab_agent_cli.main"]
    subprocess.run([*cli, "io", "history", "--in", str(checkpoint), "--as-pipeline", str(pipeline), "--quiet"],
                   env=env, check=True, stdout=subprocess.PIPE)
    run = subprocess.run([*cli, "run", str(pipeline), "--in", str(raw), "--out-dir", str(replay), "--quiet"],
                         env=env, check=True, stdout=subprocess.PIPE, text=True)
    expected = table_checksum(gl.load(checkpoint, verbose=False))
    actual = json.loads(run.stdout)["checksums"]["sumstats"]
    if actual != expected:
        raise ValueError("The CLI replay checksum differs from the saved GSF")
    # --8<-- [end:export]
    return {"ssf_valid": validation["valid"], "checkpoint_checksum": expected, "replay_checksum": actual}


def run_core(out, env, bmi, *, full_args=None, check_catalog=False):
    inputs, results, figures = (out / name for name in ("inputs", "results", "figures"))
    for directory in (inputs, results, figures):
        directory.mkdir(exist_ok=True)
    genes = inputs / "pax4.grch37.gtf"
    shutil.copyfile(HERE.parent / "tutorial" / genes.name, genes)
    genome_gtf = None
    if full_args is not None:
        import _end_to_end_full as full

        paths = full.resolve_inputs(full_args, inputs)
        if full_args.include_bbj_traits:
            import _end_to_end_traits as traits

            trait_inputs, trait_download_seconds = traits.resolve_bbj_traits(full_args, inputs)
        # The GTF reader may create sidecars. Keep them in the workflow directory.
        gtf_source = paths["gtf"]
        with gtf_source.open("rb") as stream:
            annotation_id = file_digest(stream, "sha256").hexdigest()[:12]
        genome_gtf = inputs / f"annotation-{annotation_id}{''.join(gtf_source.suffixes)}"
        if not genome_gtf.is_file():
            shutil.copyfile(gtf_source, genome_gtf)
    raw = bbj.RAW
    study, lead_study, counts = bbj.prepare_sumstats(raw, results, figures, genome_gtf=genome_gtf)
    novelty = bbj.check_novelty(lead_study, inputs, results)
    locus = bbj.harmonize_locus(study, genes, results)
    cis_trans = bbj.check_cis_trans(lead_study, locus, genes, inputs, results, figures)
    fine_mapping = bbj.fine_map(locus, genes, results, figures)
    cojo = bbj.select_signals(study, results)
    heritability_and_liftover = bbj.heritability_and_liftover(study, locus, results)
    if bmi is not None:
        bbj.compare_bbj_bmi(study, bmi, results, figures)
    verification = export_and_replay(study, raw, results, env,
                                     build=bbj.BUILD, region=bbj.REGION, name="bbj-t2d")
    report = {
        "section": "core", "study": bbj.TRAIT, "publication": "10.1038/s41588-018-0332-4",
        "source": bbj.RAW.relative_to(bbj.REPO).as_posix(), "build": "GRCh37", **counts,
        "effect_allele_source": "NBDC NHA000078 (hum0014.v13.T2DMmeta.v1)",
        "locus": bbj.REGION, "locus_variants": len(locus.data), "lead": bbj.LEAD, "lead_rsid": bbj.LEAD_RSID,
        "novelty": novelty, "cis_trans": cis_trans,
        "fine_mapping": fine_mapping, "cojo": cojo, "bmi_comparison": "results/coloc.tsv" if bmi is not None else None,
        **heritability_and_liftover, **verification,
    }
    if full_args is not None:
        from _end_to_end_score import freq_check, mr_analysis, regional_prs

        diabetes = full.load_koges(paths["koges_dm"], "koges_dm", study)
        bmi_koges = full.load_koges(paths["koges_bmi"], "koges_bmi", study)
        report.update(
            section="full",
            status="ok",
            inputs={name: str(path) for name, path in paths.items()},
            source_urls={name: full.PHEWEB + entry[0] for name, entry in full.KOGES.items()},
            reference_panels={"regional_genotypes": bbj.VCF.relative_to(bbj.REPO).as_posix(),
                              "ld_scores": "test/ref/eas_ldscores/", "mr_ld": str(paths["ld_vcf"])},
            companion_variants={"KoGES Diabetes": len(diabetes.data), "KoGES BMI": len(bmi_koges.data)},
            meta_analysis=full.meta_analysis(study, diabetes, results, figures),
            cross_trait=full.cross_trait(study, locus, diabetes, bmi_koges, genome_gtf, results, figures),
            frequency_check=freq_check(locus, results, figures),
            mr=mr_analysis(study, bmi_koges, paths["ld_vcf"], inputs, results, figures),
            prs=regional_prs(study, inputs, results, figures),
        )
        if full_args.include_bbj_traits:
            del diabetes, bmi_koges
            report["bbj_traits"] = traits.compare_bbj_traits(study, trait_inputs, results, figures,
                                                             bmi_hapmap3=out / report["cross_trait"]["bmi_hapmap3"])
            report["bbj_traits"]["download_seconds"] = trait_download_seconds
    catalog_return = 0
    if check_catalog:
        from gwaslab_agent.common.errors import GwaslabError

        try:
            report["catalog_novelty"] = bbj.check_catalog_novelty(lead_study, inputs, results)
        except GwaslabError as error:
            report["catalog_novelty"] = {"status": "error", "error": str(error)}
            print(f"GWAS Catalog novelty check failed: {error}", file=sys.stderr)
            catalog_return = 5
    write_json(out / "run.json", report)
    return catalog_return


def run_simulated(out, env):
    inputs, results, figures = (out / name for name in ("inputs", "results", "figures"))
    for directory in (inputs, results, figures):
        directory.mkdir(exist_ok=True)
    write_inputs(inputs)

    cohorts = {}
    counts = {}
    for name, trait in [("discovery_a", "SBP_adj"), ("discovery_b", "SBP_adj"),
                        ("outcome", "DBP_adj"), ("target", "SBP_adj")]:
        cohort_results = results / name
        genotypes, block, sample = prepare_phenotype(inputs / name, cohort_results, trait)
        counts[name] = {"genotyped": len(block.samples), "complete": len(sample.data)}
        if name == "target":
            cohorts[name] = (block, sample)
            continue
        raw, flipped = dirty_table(scan(block, sample, trait))
        raw_path = gl.io.write_table(raw, inputs / name / "sumstats.tsv")
        study, qc = clean_study(raw_path, name, inputs / "reference.fa", cohort_results)
        counts[name].update(qc, flipped_variant=flipped)
        cohorts[name] = (study, genotypes, raw_path)

    discovery, genotypes, raw = cohorts["discovery_a"]
    # --8<-- [start:calls]
    calls = genotypes.read_calls(region=REGION, sample_ids=["discovery_a-0002"])
    write_json(results / "example-call.json", {
        "IID": str(calls.samples.iloc[0]["IID"]),
        "SNPID": str(calls.variants.data.iloc[0]["ID"]),
        "GT": calls.calls[0][0].gt,
    })
    # --8<-- [end:calls]
    leads, lead, fine_mapping = locus_workflow(discovery, genotypes, inputs, results, figures)
    mr = compare_studies(discovery, cohorts["discovery_b"][0], cohorts["outcome"][0], leads, lead, results, figures)
    evaluate_score(leads, *cohorts["target"], results, figures)
    verification = export_and_replay(discovery, raw, results, env,
                                     build=BUILD, region=REGION, name="discovery-a", minimum_rows=22)
    write_json(out / "run.json", {"section": "simulated", "seed": SEED, "cohorts": counts, "locus": REGION,
                                  "lead": lead, "lead_count": len(leads), "fine_mapping": fine_mapping,
                                  "mr": {name: str(Path(path).resolve().relative_to(out)) for name, path in mr.items()},
                                  **verification})


def run_bbj(out, bmi, env):
    # --8<-- [start:bbj]
    subprocess.run([sys.executable, str(HERE / "harmonization_liftover.py"),
                    "--out-dir", str(out / "liftover")], env=env, check=True)
    command = [sys.executable, str(HERE / "ldsc.py"), "--out-dir", str(out / "ldsc")]
    if bmi is not None:
        command.extend(["--bmi", str(bmi)])
    subprocess.run(command, env=env, check=True)
    # --8<-- [end:bbj]
    write_json(out / "run.json", {"section": "bbj", "liftover": "liftover/lifted-hg38.gsf",
                                  "heritability": "ldsc/h2.tsv", "genetic_correlation": "ldsc/rg.tsv" if bmi else None})


def plot_catalog_associations(associations, out):
    if find_spec("matplotlib") is None or not {"reported_trait", "p_value"} <= set(associations.columns):
        return 0
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    # --8<-- [start:catalog_plot]
    rows = associations[["reported_trait", "p_value"]].explode("reported_trait").dropna(subset=["reported_trait"])
    rows["p_value"] = pd.to_numeric(rows["p_value"], errors="coerce")
    rows = rows.loc[rows["p_value"].gt(0) & rows["p_value"].le(1)]
    strongest = rows.sort_values("p_value").drop_duplicates("reported_trait").head(8)
    if strongest.empty:
        return 0

    fig, ax = plt.subplots(figsize=(8, 1.8 + 0.39 * len(strongest)), layout="constrained")
    labels = [fill(str(trait), 41) for trait in strongest["reported_trait"]]
    ax.barh(labels, -np.log10(strongest["p_value"]), color="#3A718E")
    ax.invert_yaxis()
    ax.spines[["top", "right"]].set_visible(False)
    ax.set(title="GWAS Catalog · rs2233580 (PAX4)", xlabel=r"$-\log_{10}(P)$")
    out.parent.mkdir(exist_ok=True)
    fig.savefig(out, dpi=180)
    plt.close(fig)
    # --8<-- [end:catalog_plot]
    return len(strongest)


def run_catalog(out, sumstats_accessions):
    from gwaslab_agent.common.errors import GwaslabError
    from gwaslab_agent.reference.gwascatalog.client import GWASCatalogClient

    # --8<-- [start:catalog]
    variant = "rs2233580"
    client = GWASCatalogClient(timeout=30)
    try:
        associations = client.get_associations(rs_id=variant, size=20)
        associations.to_json(out / "associations.json", orient="records", indent=2)
        figure = Path("figures/catalog-associations.png")
        plotted = plot_catalog_associations(associations, out / figure)
        query = {"variant": variant, "status": "ok", "rows": len(associations), "path": "associations.json",
                 "plotted_traits": plotted, "figure": figure.as_posix() if plotted else None}
    except GwaslabError as error:
        query = {"variant": variant, "status": "error", "error": str(error)}

    downloads, download_seconds = download_catalog_batch([*sumstats_accessions, TUTORIAL_PGS],
                                                         out / "downloads", build="GRCh38")
    for item in downloads:
        if item["accession"] == TUTORIAL_GWAS and item["status"] == "ok":
            item["processing"] = check_catalog_sumstats(item, out)
    # --8<-- [end:catalog]
    write_json(out / "run.json", {"section": "catalog", "query": query, "downloads": downloads,
                                 "download_seconds": download_seconds})
    for item in [query, *downloads]:
        print(json.dumps(item))
    errors = any(item["status"] == "error" or item.get("processing", {}).get("status") == "error"
                 for item in [query, *downloads])
    return 5 if errors else 0


def registry_environment(directory):
    directory.mkdir(parents=True, exist_ok=True)
    config = directory / "config.json"
    with suppress(FileExistsError), config.open("x", encoding="utf-8") as handle:
        json.dump({"downloaded": {}}, handle)
    gl.options.set_option("config", str(config))
    gl.options.set_option("data_directory", str(directory))
    return {**os.environ, "GWASLAB_AGENT_CONFIG": str(config), "GWASLAB_AGENT_DATA_DIR": str(directory)}


def main(argv=None):
    from _end_to_end_sources import DEFAULT_SOURCES, SOURCES, run_sources

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, default=HERE / "output" / "end-to-end")
    parser.add_argument("--section", choices=["core", "full", "simulated", "bbj", "catalog", "sources"], default="core")
    parser.add_argument("--bmi", type=Path, help="Local BBJ BMI GWAS-SSF for the chr7 comparison or BBJ genetic correlation")
    parser.add_argument("--koges-dm", type=Path, help="Full mode: local KoGES Diabetes (KoGES_DM) file")
    parser.add_argument("--koges-bmi", type=Path, help="Full mode: local KoGES BMI (KoGES_BMI) file")
    parser.add_argument("--ld-vcf", type=Path, help="Full mode: indexed genome-wide GRCh37 East Asian genotype VCF")
    parser.add_argument("--gtf", type=Path, help="Full mode: local GRCh37 Ensembl GTF")
    parser.add_argument("--download-inputs", action="store_true", help="Full or sources mode: download missing public files")
    parser.add_argument("--sources", nargs="+", choices=SOURCES, help="Sources mode: audit only these releases")
    parser.add_argument("--include-bbj-traits", action="store_true", help="Full mode: compare BBJ height and SBP with T2D")
    parser.add_argument("--bbj-height", type=Path, help="Local submitted GRCh37 BBJ height (GCST90018739)")
    parser.add_argument("--bbj-sbp", type=Path, help="Local submitted GRCh37 BBJ systolic blood pressure (GCST90018752)")
    parser.add_argument("--catalog-sumstats", nargs="+", type=str.upper, metavar="GCST",
                        help=f"Catalog mode: replace the default {TUTORIAL_GWAS} GWAS download list")
    parser.add_argument("--check-catalog", action="store_true",
                        help="Core or full mode: check the BBJ leads against live GWAS Catalog T2D loci")
    args = parser.parse_args(argv)
    if args.bmi is not None and (args.section not in ("core", "bbj") or not args.bmi.is_file()):
        parser.error("--bmi requires the default or BBJ section and an existing GWAS-SSF file")
    if args.section != "full" and any((args.koges_dm, args.koges_bmi, args.ld_vcf, args.gtf)):
        parser.error("--koges-dm, --koges-bmi, --ld-vcf and --gtf require --section full")
    if args.download_inputs and args.section not in ("full", "sources"):
        parser.error("--download-inputs requires --section full or sources")
    if args.sources is not None and args.section != "sources":
        parser.error("--sources requires --section sources")
    if args.include_bbj_traits and args.section != "full":
        parser.error("--include-bbj-traits requires --section full")
    if (args.bbj_height or args.bbj_sbp) and not args.include_bbj_traits:
        parser.error("--bbj-height and --bbj-sbp require --include-bbj-traits")
    if args.catalog_sumstats is not None:
        from gwaslab_agent.reference.catalog_data import GCST_ID

        if args.section != "catalog" or not all(GCST_ID.fullmatch(id_) for id_ in args.catalog_sumstats):
            parser.error("--catalog-sumstats requires --section catalog and one or more GCST accessions")
    if args.check_catalog and args.section not in ("core", "full"):
        parser.error("--check-catalog requires the default or full section")

    out = args.out_dir.resolve()
    if args.section != "core":
        out /= args.section
    out.mkdir(parents=True, exist_ok=True)
    env = registry_environment(out / "registry")
    if args.section == "sources":
        return run_sources(out, list(dict.fromkeys(args.sources or DEFAULT_SOURCES)), args.download_inputs)
    if args.section == "catalog":
        return run_catalog(out, list(dict.fromkeys(args.catalog_sumstats or [TUTORIAL_GWAS])))
    status = 0
    if args.section == "bbj":
        run_bbj(out, args.bmi, env)
    else:
        import matplotlib

        matplotlib.use("Agg")
        if args.section == "simulated":
            run_simulated(out, env)
        else:
            from gwaslab_agent.common.errors import GwaslabError

            if args.section == "full":
                write_json(out / "run.json", {"section": "full", "status": "running"})
            try:
                status = run_core(out, env, args.bmi, full_args=args if args.section == "full" else None,
                                  check_catalog=args.check_catalog)
            except (GwaslabError, OSError, EOFError, pd.errors.ParserError, subprocess.CalledProcessError) as error:
                if args.section != "full":
                    raise
                write_json(out / "run.json", {"section": "full", "status": "error", "error": str(error)})
                print(f"Full workflow failed: {error}", file=sys.stderr)
                return 1
    print(f"Results: {out / 'run.json'}")
    return status


if __name__ == "__main__":
    raise SystemExit(main())
