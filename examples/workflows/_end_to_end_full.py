"""The KoGES comparisons in the BBJ T2D showcase."""

import shutil
from contextlib import contextmanager
from importlib.util import find_spec
from pathlib import Path
from zlib import error as ZlibError

import _end_to_end_bbj as bbj
import numpy as np
import pandas as pd
import pysam

import gwaslab_agent as gl
from gwaslab_agent.common.download import stream_download
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.io.formats.compress import open_text

KOGES = {
    "koges_dm": ("KoGES_DM", "KoGES Diabetes", 5083 + 67127),
    "koges_bmi": ("KoGES_BMI", "KoGES BMI", 72282),
}
PHEWEB = "https://koges.leelabsg.org/download/"
AUTOSOMES = set(range(1, 23))
SIGNIFICANT = 5e-8
EXPOSURE_COLUMNS = ["SNPID", "CHR", "POS", "EA", "NEA", "P", "BETA", "SE", "EAF", "N"]
BBJ_COUNTS = {"cases": 36614, "controls": 155150}
PHEWEB_COLUMNS = {
    "chrom": "CHR", "pos": "POS", "alt": "EA", "ref": "NEA", "rsids": "rsID",
    "pval": "P", "beta": "BETA", "sebeta": "SE", "af": "EAF",
}


def autosomal_contigs(handle):
    names = {str(chrom): chrom for chrom in AUTOSOMES}
    return {names[key]: contig for contig in handle.header.contigs
            if (key := contig.removeprefix("chr")) in names}


@contextmanager
def read_input(flag, path):
    try:
        yield
    except (InputError, OSError, EOFError, ValueError, ZlibError) as error:
        raise InputError(f"{flag} ({path}): {error}") from error


def resolve_inputs(args, directory):
    if not shutil.which("plink2"):
        raise InputError("The full workflow requires PLINK 2 on PATH")
    if find_spec("statsmodels") is None:
        raise InputError("The full workflow requires the GWASLab prs extra for participant evaluation")
    fields = {"koges_dm": "KoGES_DM.tsv.gz", "koges_bmi": "KoGES_BMI.tsv.gz",
              "ld_vcf": "EAS.ALL.split_norm_af.1kgp3v5.hg19.vcf.gz", "gtf": "Homo_sapiens.GRCh37.87.chr.gtf.gz"}
    paths = {name: Path(getattr(args, name) or (directory / filename)).resolve() for name, filename in fields.items()}
    log = Log()
    for name, path in paths.items():
        if getattr(args, name) is not None and not path.is_file():
            raise InputError(f"--{name.replace('_', '-')} file not found: {path}")
    for name, path in paths.items():
        missing_download_index = (name == "ld_vcf" and args.ld_vcf is None and args.download_inputs
                                  and not any(Path(str(path) + suffix).is_file() for suffix in (".tbi", ".csi")))
        if path.is_file() and not missing_download_index:
            continue
        if not args.download_inputs:
            raise InputError(f"Missing --{name.replace('_', '-')} ({path.name}). Supply a local file or --download-inputs.")
        if name in KOGES:
            stream_download(PHEWEB + KOGES[name][0], str(path), overwrite=False, progress_log=log)
        else:
            key = "1kg_eas_hg19" if name == "ld_vcf" else "ensembl_hg19_gtf"
            downloaded = gl.download_ref(key, directory=str(directory), local_filename=path.name, log=log)
            if downloaded is None or not Path(downloaded).is_file():
                raise InputError(f"Download of {key} failed. Supply --{name.replace('_', '-')} with a local file.")
            paths[name] = Path(downloaded).resolve()

    for name in KOGES:
        koges_columns(paths[name], name)
    with read_input("--ld-vcf", paths["ld_vcf"]):
        panel = gl.io.open_genotypes(paths["ld_vcf"], build=bbj.BUILD)
        if panel.format != "vcf" or panel.metadata.build.code != bbj.BUILD:
            raise InputError("--ld-vcf requires an indexed GRCh37 VCF")
        with pysam.VariantFile(str(panel.path)) as handle:
            contigs = autosomal_contigs(handle)
            if (handle.index is None or set(contigs) != AUTOSOMES or not set(contigs.values()).issubset(handle.index)
                    or not len(handle.header.samples) or "GT" not in handle.header.formats):
                raise InputError("--ld-vcf requires an indexed GRCh37 VCF with sample genotypes and all 22 autosomes")
            for chrom, grch38_length in ((1, 248956422), (7, 159345973)):
                if handle.header.contigs[contigs[chrom]].length == grch38_length:
                    raise InputError("--ld-vcf contains GRCh38 chromosome lengths. Supply a GRCh37 VCF.")

    validate_gtf(paths["gtf"])
    return paths


def validate_gtf(path):
    chroms = set()
    pax4 = False
    with read_input("--gtf", path), open_text(path) as stream:
        for line in stream:
            if line.startswith("#"):
                if "GRCh38" in line or "hg38" in line:
                    raise InputError("--gtf declares GRCh38. Supply a GRCh37 Ensembl GTF.")
                continue
            fields = line.split("\t", 8)
            if len(fields) != 9 or fields[2] != "gene":
                continue
            chrom = fields[0].removeprefix("chr")
            if chrom.isdecimal():
                chroms.add(int(chrom))
            if chrom == "7" and 'gene_name "PAX4"' in fields[8]:
                pax4 = int(fields[3]) <= 127253550 <= int(fields[4])
    if not pax4 or not AUTOSOMES <= chroms:
        raise InputError(f"--gtf requires genes on all 22 autosomes and PAX4 at its GRCh37 position: {path}")


def koges_columns(path, name):
    with read_input(f"--{name.replace('_', '-')}", path):
        header = pd.read_csv(path, sep="\t", nrows=0).columns
    frequency = ["case_af", "control_af"] if name == "koges_dm" else ["af"]
    columns = [col for col in PHEWEB_COLUMNS if col != "af"] + frequency
    missing = set(columns) - set(header)
    if missing:
        raise InputError(f"{path}: missing KoGES {name} column(s): {', '.join(sorted(missing))}")
    return columns


def coordinate_keys(chrom, pos):
    return chrom.astype("int64") * 1_000_000_000 + pos.astype("int64")


def load_koges(path, name, study):
    # --8<-- [start:koges_load]
    accession, trait, n = KOGES[name]
    columns = koges_columns(path, name)
    bbj_keys = pd.Index(coordinate_keys(study.data["CHR"], study.data["POS"]).unique())
    chunks = []
    with read_input(f"--{name.replace('_', '-')}", path):
        numeric = ("pos", "pval", "beta", "sebeta", "case_af", "control_af", "af")
        dtypes = {"chrom": "string", "rsids": "string", **dict.fromkeys(numeric, "float64")}
        with pd.read_csv(path, sep="\t", usecols=columns, chunksize=500_000, dtype=dtypes) as reader:
            for frame in reader:
                frame = frame.rename(columns=PHEWEB_COLUMNS)
                frame["CHR"] = pd.to_numeric(frame["CHR"], errors="coerce")
                frame = frame.loc[frame["CHR"].isin(AUTOSOMES) & frame["POS"].notna()]
                if not frame["POS"].mod(1).eq(0).all():
                    raise InputError("The pos column contains non-integer coordinates")
                keep = coordinate_keys(frame["CHR"], frame["POS"]).isin(bbj_keys)
                if name == "koges_bmi":
                    keep |= frame["P"].lt(SIGNIFICANT)
                chunks.append(frame.loc[keep])
        data = pd.concat(chunks, ignore_index=True)
        if data.empty:
            raise InputError("No usable variants after coordinate filtering. Check the file and assembly.")
        if name == "koges_dm":
            data["EAF"] = (5083 * data.pop("case_af") + 67127 * data.pop("control_af")) / n
    data["N"] = n
    data["rsID"] = data["rsID"].str.extract(r"\b(rs\d+)\b", expand=False)
    study_koges = gl.Sumstats(data, fmt="gwaslab", build=bbj.BUILD, study=accession, trait=trait, verbose=False)
    study_koges.basic_check(remove=True, remove_dup=True, verbose=False)
    study_koges.fix_id(fixid=True, forcefixid=True, verbose=False)
    # --8<-- [end:koges_load]
    return study_koges


def shared_studies(first, second):
    return gl.SumstatsMulti([first, second], keep_all_variants=False, verbose=False)


def meta_analysis(study, diabetes, results, figures):
    from matplotlib import pyplot as plt

    # --8<-- [start:koges_meta]
    pair = shared_studies(study, diabetes)
    if len(pair.data) < len(study.data) // 2 or set(pair.data["CHR"].unique()) != AUTOSOMES:
        raise InputError("Too few allele-matched BBJ and KoGES Diabetes variants. Check GRCh37 and the KoGES file.")
    meta = pair.run_meta_analysis(verbose=False)
    # Both studies must have contributed to every reported effect.
    meta.filter_value(expr="DOF == 1", verbose=False)
    meta.save(fmt="gsf", out=results / "meta.gsf", write_log=False, verbose=False)
    gl.io.write_table(meta.data, results / "meta.tsv")

    lead = meta.get_lead(use_p=True, verbose=False).nsmallest(1, "P").iloc[0]
    source = pair.data.loc[pair.data["SNPID"].eq(lead["SNPID"])].iloc[0]
    forest = pd.DataFrame({"Study": ["BBJ T2D", "KoGES Diabetes", "Fixed-effect meta"],
                           "BETA": [source["BETA_1"], source["BETA_2"], lead["BETA"]],
                           "SE": [source["SE_1"], source["SE_2"], lead["SE"]],
                           "SNPID": lead["SNPID"], "EA": lead["EA"], "NEA": lead["NEA"]})
    gl.io.write_table(forest, results / "meta-forest.tsv")
    plt.close(gl.plot_forest(forest, study_col="Study", beta_col="BETA", se_col="SE", meta=False,
                             title=f"Diabetes meta-analysis at {lead['SNPID']}", out=figures / "meta-forest.png"))
    # --8<-- [end:koges_meta]
    return {"aligned": len(pair.data), "two_study_variants": len(meta.data), "forest_variant": str(lead["SNPID"]),
            "phenotypes": ["BBJ type 2 diabetes", "KoGES Diabetes"],
            "phenotype_note": "BBJ uses ICD-10 E11 for T2D. KoGES Diabetes is based on self-reported disease status."}


def cross_trait(study, locus, diabetes, bmi, genes, results, figures):
    from matplotlib import pyplot as plt

    # --8<-- [start:koges_rg]
    saved = bmi.save(fmt="gwaslab", out=results / "koges-bmi-hm3", tab_fmt="parquet",
                     hapmap3=True, write_log=False, verbose=False)
    bmi_hm3 = gl.load(saved["sumstats"], fmt="gwaslab", tab_fmt="parquet", build=bbj.BUILD, verbose=False)
    if set(bmi_hm3.data["CHR"].unique()) != AUTOSOMES:
        raise InputError("KoGES BMI must match HapMap3 across all 22 autosomes for LDSC")
    ld_scores = str(bbj.REF / "eas_ldscores" / "@")
    log_start = len(study.log.records)
    rg = study.estimate_rg_by_ldsc(other_traits=[bmi_hm3], trait_names=["BBJ T2D", "KoGES BMI"],
                                   ref_ld_chr=ld_scores, w_ld_chr=ld_scores, out=results / "rg.tsv", verbose=False)
    (results / "rg.log").write_text(study.log.text_since(log_start), encoding="utf-8")
    if rg.empty or not np.isfinite(rg[["rg", "se", "p"]].to_numpy(dtype=float)).all():
        raise InputError("LDSC did not produce a finite genetic correlation. Check the matched genome-wide SNPs.")
    plt.close(gl.plot_rg(rg, order=["BBJ T2D", "KoGES BMI"], show_rg="upper",
                         out=figures / "genetic-correlation.png"))
    # --8<-- [end:koges_rg]

    # --8<-- [start:koges_stacked]
    regional = [locus]
    for companion in (diabetes, bmi):
        view = companion.copy()
        view.filter_region(region=bbj.REGION, verbose=False)
        if view.data.empty:
            raise InputError(f"{companion.meta['gwaslab']['study_name']} has no records in the GRCh37 PAX4 interval")
        regional.append(view)
    stacked = gl.SumstatsMulti(regional, names=["BBJ T2D", "KoGES Diabetes", "KoGES BMI"], verbose=False)
    plt.close(stacked.plot_stacked(region=bbj.REGION, lead=[bbj.LEAD_RSID], ld_vcf=bbj.VCF, gtf=genes,
                                   show_recombination=False, pipcs=results / "susie.tsv",
                                   pip_title="BBJ T2D\nSuSiE PIP",
                                   style_overrides={"figure.height": 205, "font.label_size": 9},
                                   out=figures / "pax4-stacked.png", verbose=False))
    # --8<-- [end:koges_stacked]
    return {"bmi_hapmap3_variants": len(bmi_hm3.data), "bmi_hapmap3_autosomes": 22,
            "bmi_hapmap3": f"results/{Path(saved['sumstats']).name}", "log": "results/rg.log", "rg": float(rg.iloc[0]["rg"]),
            "se": float(rg.iloc[0]["se"]), "p": float(rg.iloc[0]["p"]),
            "pax4_rows": {name: len(s.data) for name, s in zip(stacked.names, regional, strict=True)}}
