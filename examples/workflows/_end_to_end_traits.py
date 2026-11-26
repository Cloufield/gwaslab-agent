"""Optional BBJ height and systolic blood pressure comparisons."""

import re
from pathlib import Path
from time import perf_counter

import _end_to_end_bbj as bbj
import numpy as np
import pandas as pd
import yaml
from _end_to_end_catalog import download_catalog_batch
from _end_to_end_full import AUTOSOMES, coordinate_keys, read_input

import gwaslab_agent as gl
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.schema.build import resolve_build

BBJ_TRAITS = {
    "height": ("GCST90018739", "BBJ height", 165_056),
    "sbp": ("GCST90018752", "BBJ systolic blood pressure", 145_505),
}
BBJ_CATALOG = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000"
REQUIRED = {"CHR", "POS", "EA", "NEA", "EAF", "BETA", "SE", "P"}


def resolve_bbj_traits(args, inputs):
    resolved = {}
    downloads = []
    registry = gl.check_downloaded_ref(verbose=False)
    for name, (accession, _, _) in BBJ_TRAITS.items():
        supplied = getattr(args, f"bbj_{name}")
        path = (supplied or inputs / accession / f"{accession}_buildGRCh37.tsv.gz").resolve()
        if supplied is not None and not path.is_file():
            raise InputError(f"--bbj-{name} file not found: {path}")
        if not path.is_file():
            if not args.download_inputs:
                raise InputError(f"Missing --bbj-{name}. Supply {path} or use --download-inputs.")
            downloads.append(accession)
        record = {"path": str(path), "acquisition": "local" if supplied is not None else "cached"}
        registered = registry.get(f"{accession}:raw", {})
        if registered.get("local_path") == str(path):
            record.update(build=registered.get("build"), source_url=registered.get("url"),
                          md5_verified=registered.get("md5_verified"))
        resolved[name] = record

    seconds = 0.0
    if downloads:
        items, seconds = download_catalog_batch(downloads, inputs, harmonised=False)
        failures = [f"{item['accession']}: {item['error']['message']}" for item in items if item["status"] == "error"]
        if failures:
            raise InputError("BBJ trait downloads failed: " + ", ".join(failures))
        by_accession = {item["accession"]: item for item in items}
        for name, (accession, _, _) in BBJ_TRAITS.items():
            if accession not in by_accession:
                continue
            item = by_accession[accession]
            if item["variant"] != "raw":
                raise InputError(f"Expected the submitted GRCh37 file for {accession}")
            resolved[name].update(path=item["registered_path"], source_url=item["source_url"],
                                  acquisition="cached" if item["cache_hit"] else "downloaded",
                                  md5_verified=item["md5_verified"], build=item["build"])
    for name, (accession, trait, _) in BBJ_TRAITS.items():
        record = resolved[name]
        path = Path(record["path"])
        with read_input(f"--bbj-{name}", path):
            build = record.get("build")
            sidecar = path.with_name(path.name + "-meta.yaml")
            if sidecar.is_file():
                try:
                    metadata = yaml.safe_load(sidecar.read_text())
                except yaml.YAMLError as error:
                    raise InputError(f"Unable to read Catalog metadata {sidecar}") from error
                if not isinstance(metadata, dict):
                    raise InputError(f"Invalid Catalog metadata {sidecar}")
                if metadata.get("gwas_id", accession) != accession:
                    raise InputError(f"Expected {accession}, but {sidecar.name} names {metadata['gwas_id']}")
                build = metadata.get("genome_assembly") or build
            if build is not None:
                assembly = resolve_build(build, "homo sapiens")
                if assembly is None or assembly.code != bbj.BUILD:
                    raise InputError(f"Expected GRCh37, but the supplied file declares {build}")
            if "grch38" in path.name.lower():
                raise InputError("Expected a submitted GRCh37 file")
        record.setdefault("source_url", f"{BBJ_CATALOG}/{accession}/{accession}_buildGRCh37.tsv.gz")
        record.update(accession=accession, trait=trait, build="GRCh37", declared_build=build, bytes=path.stat().st_size)
    return resolved, seconds


def load_bbj_trait(path, name, bbj_keys):
    accession, trait, sample_size = BBJ_TRAITS[name]
    read_columns = {key: value for key, value in gl.check_format("ssf", log=Log(verbose=False))["format_dict"].items()
                    if value in REQUIRED | {"N"}}
    kept = []
    before = 0
    with read_input(f"--bbj-{name}", path):
        dtypes = {column: "string" if target in ("CHR", "EA", "NEA") else "float64"
                  for column, target in read_columns.items()}
        with pd.read_csv(path, sep="\t", usecols=read_columns.__contains__, dtype=dtypes,
                         na_values=["#NA"], chunksize=500_000) as reader:
            for chunk in reader:
                before += len(chunk)
                chunk = chunk.rename(columns=read_columns)
                if missing := REQUIRED - set(chunk):
                    raise InputError(f"Missing GWAS-SSF columns: {', '.join(sorted(missing))}")
                chunk["CHR"] = pd.to_numeric(chunk["CHR"], errors="coerce")
                valid = chunk.loc[chunk["CHR"].isin(AUTOSOMES) & chunk["POS"].notna()]
                if not valid["POS"].mod(1).eq(0).all():
                    raise InputError("The base_pair_location column contains non-integer coordinates")
                keep = valid["CHR"].eq(7) | coordinate_keys(valid["CHR"], valid["POS"]).isin(bbj_keys)
                kept.append(valid.loc[keep])
        table = pd.concat(kept, ignore_index=True)
        if table.empty:
            raise InputError("No variants at BBJ coordinates or on chromosome 7")
        if "N" in table:
            size_filled = int(table["N"].isna().sum())
            table["N"] = table["N"].fillna(sample_size)
        else:
            size_filled = len(table)
            table["N"] = sample_size
        study = gl.Sumstats(table, fmt="gwaslab", build=bbj.BUILD, study=accession, trait=trait, verbose=False)
        study.basic_check(remove=True, remove_dup=True, verbose=False)
        if missing := (REQUIRED | {"N"}) - set(study.data):
            raise InputError(f"No usable values in required columns: {', '.join(sorted(missing))}")
        if study.data.empty:
            raise InputError("No usable variants after QC")
    return study, {"input_variants": before, "selected_before_qc": len(table), "selected_after_qc": len(study.data),
                   "sample_size": sample_size, "sample_size_filled": size_filled}


def compare_bbj_traits(study, inputs, results, figures, *, bmi_hapmap3):
    from matplotlib import pyplot as plt

    started = perf_counter()
    bbj_keys = pd.Index(coordinate_keys(study.data["CHR"], study.data["POS"]).unique())
    t2d = study.copy()
    t2d.filter_value(expr="CHR == 7", verbose=False)
    bbj.align_chr7(t2d)
    comparisons = {}
    correlations = []
    hapmap3 = {"BMI": bmi_hapmap3}
    for name, record in inputs.items():
        accession, trait, _ = BBJ_TRAITS[name]
        companion, counts = load_bbj_trait(Path(record["path"]), name, bbj_keys)
        prefix = f"bbj-{name}"
        region = gl.Sumstats(companion.data.loc[companion.data["CHR"].eq(7)], fmt="gwaslab",
                             build=bbj.BUILD, study=accession, trait=trait, verbose=False)
        saved = companion.save(fmt="gwaslab", out=results / prefix, tab_fmt="parquet",
                               hapmap3=True, write_log=False, verbose=False)
        del companion
        hm3 = gl.load(saved["sumstats"], fmt="gwaslab", tab_fmt="parquet", build=bbj.BUILD, verbose=False)
        hapmap3[name.upper()] = Path(saved["sumstats"])
        autosomes = set(hm3.data["CHR"].unique())
        if autosomes != AUTOSOMES or len(hm3.data) < 500_000:
            raise InputError(f"{record['path']}: insufficient HapMap3 coverage across 22 autosomes. Check GRCh37.")
        # --8<-- [start:bbj_traits_effects]
        bbj.align_chr7(region)
        pair = gl.SumstatsMulti([t2d, region], names=["BBJ T2D", trait], verbose=False)
        columns = ["SNPID", "CHR", "POS", "EA", "NEA", "BETA_1", "SE_1", "P_1", "BETA_2", "SE_2", "P_2"]
        leads = pair.get_lead_multi(use_p=True, verbose=False)
        effects = leads[columns].dropna(subset=["BETA_1", "SE_1", "BETA_2", "SE_2"])
        if effects.empty:
            raise InputError(f"{record['path']}: no aligned chr7 lead effects")
        effect_path = gl.io.write_table(effects, results / f"{prefix}-effects.tsv")
        miami = figures / f"{prefix}-miami.png"
        comparison = figures / f"{prefix}-compare-effects.png"
        plt.close(pair.plot_miami(title=f"BBJ T2D and {trait} · chromosome 7", out=miami, verbose=False))
        plt.close(pair.plot_compare_effect(variant_ids=effects["SNPID"].tolist(), het_test="none",
                                           title=f"BBJ T2D and {trait} · chromosome 7",
                                           xlabel="BBJ T2D log odds", ylabel=f"{trait} (reported β)",
                                           out=comparison, verbose=False))
        # --8<-- [end:bbj_traits_effects]
        # --8<-- [start:bbj_traits_rg]
        ld_scores = str(bbj.REF / "eas_ldscores" / "@")
        log_start = len(study.log.records)
        rg = study.estimate_rg_by_ldsc(other_traits=[hm3], trait_names=["BBJ T2D", trait],
                                       ref_ld_chr=ld_scores, w_ld_chr=ld_scores, verbose=False)
        log_text = study.log.text_since(log_start)
        log_path = results / f"{prefix}-rg.log"
        log_path.write_text(log_text, encoding="utf-8")
        matches = re.search(r"(\d+) SNPs with valid alleles", log_text)
        if len(rg) != 1 or not matches or not np.isfinite(rg[["rg", "se", "p"]].to_numpy(dtype=float)).all():
            raise InputError(f"No usable LDSC genetic correlation for {trait}. See {log_path}.")
        rg["matched_variants"] = int(matches[1])
        rg["hapmap3_autosomes"] = len(autosomes)
        correlations.append(rg)
        # --8<-- [end:bbj_traits_rg]
        comparisons[name] = {**record, **counts, "chr7_variants": len(region.data), "shared_leads": len(effects),
                             "hapmap3_variants": len(hm3.data), "effects": f"results/{effect_path.name}",
                             "miami": f"figures/{miami.name}", "effect_plot": f"figures/{comparison.name}",
                             "genetic_correlation": {"rg": float(rg["rg"].item()), "se": float(rg["se"].item()),
                                                     "p": float(rg["p"].item()), "matched_variants": int(matches[1]),
                                                     "hapmap3_autosomes": len(autosomes)},
                             "ldsc_log": f"results/{log_path.name}"}
        del hm3, region, pair
    rg_path = gl.io.write_table(pd.concat(correlations, ignore_index=True), results / "bbj-traits-rg.tsv")
    sem = common_factor(study, hapmap3, results, figures)
    return {"comparisons": comparisons, "rg": f"results/{rg_path.name}", "genomic_sem": sem,
            "analysis_seconds": round(perf_counter() - started, 3)}


def common_factor(study, hapmap3, results, figures):
    """Fit one genetic factor to BBJ T2D, KoGES BMI, BBJ SBP and BBJ height."""
    from matplotlib import pyplot as plt
    from scipy.stats import norm

    # --8<-- [start:bbj_traits_sem]
    names = ["T2D", "BMI", "SBP", "HEIGHT"]
    companions = [gl.load(hapmap3[name], fmt="gwaslab", tab_fmt="parquet", build=bbj.BUILD, verbose=False)
                  for name in names[1:]]
    traits = gl.SumstatsMulti([study, *companions], names=names, verbose=False)
    # BBJ T2D has 36,614 cases among 191,764 participants. Use a population prevalence of 10 %
    # to place T2D on the liability scale. NaN marks the continuous traits.
    nan = float("nan")
    ld_scores = str(bbj.REF / "eas_ldscores" / "@")
    gcov = traits.estimate_gcov_by_ldsc(ref_ld_chr=ld_scores,
                                        sample_prevalences=[36_614 / 191_764, nan, nan, nan],
                                        population_prevalences=[0.10, nan, nan, nan],
                                        out=results / "gsem-gcov.tsv", save_gcov=results / "gsem-gcov.json",
                                        verbose=False)
    factor = traits.fit_sem(verbose=False)      # one common factor of the four traits
    gl.io.write_table(factor, results / "gsem-common-factor.tsv")

    pairs = gcov[gcov["TRAIT_1"].ne(gcov["TRAIT_2"])].rename(
        columns={"TRAIT_1": "p1", "TRAIT_2": "p2", "RG": "rg", "RG_SE": "se"})
    pairs["p"] = 2 * norm.sf((pairs["rg"] / pairs["se"]).abs())
    plt.close(gl.plot_rg(pairs, order=names, show_rg="upper", out=figures / "gsem-rg.png"))
    # --8<-- [end:bbj_traits_sem]
    loadings = factor[factor["OP"].eq("=~")].set_index("RHS")
    fit = {key: float(value) for key, value in traits.sem_fit.items()}
    print("Genomic SEM common factor: standardized loadings "
          + ", ".join(f"{name} {loadings.loc[name, 'STD_GENOTYPE']:.3f}" for name in names)
          + f"; CFI {fit['CFI']:.3f}, SRMR {fit['SRMR']:.3f}", flush=True)
    return {"traits": names, "hapmap3": {name: f"results/{path.name}" for name, path in hapmap3.items()},
            "t2d_sample_prevalence": 36_614 / 191_764, "t2d_population_prevalence": 0.10,
            "gcov": "results/gsem-gcov.tsv", "gcov_json": "results/gsem-gcov.json",
            "model": "results/gsem-common-factor.tsv", "figure": "figures/gsem-rg.png", "fit": fit,
            "standardized_loadings": {name: {"estimate": float(loadings.loc[name, "STD_GENOTYPE"]),
                                             "se": float(loadings.loc[name, "STD_GENOTYPE_SE"]),
                                             "p": float(loadings.loc[name, "P"])} for name in names}}
