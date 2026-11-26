"""Run the public BBJ T2D summary statistics in the offline showcase."""

import re
import shutil
import subprocess
from datetime import date
from importlib.util import find_spec
from pathlib import Path

import numpy as np
import pandas as pd

import gwaslab_agent as gl
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.reference.ancestry import builtin_eaf_path

REPO = Path(__file__).resolve().parents[2]
REF = REPO / "test" / "ref"
BUILD = "19"
RAW = REF / "bbj_t2d_hm3_chr7_variants.txt.gz"
VCF = REF / "1kg_eas_hg19.chr7_126253550_128253550.vcf.gz"
REGION = "7:127203550-127303550"
COJO_REGION = "7:126253550-128253550"   # the 2 Mb covered by the regional VCF
WINDOW_KB = 50
NOVEL_WINDOW_KB = 1_000
CIS_WINDOW_KB = 50
LEAD = "7:127253550_C_T"
LEAD_RSID = "rs2233580"
TRAIT = "BBJ type 2 diabetes"


def prepare_sumstats(raw, results, figures, *, genome_gtf=None):
    from matplotlib import pyplot as plt

    # --8<-- [start:real_infer]
    # Omit the cached STATUS so the build comes from the positions.
    study = gl.load(raw, fmt="gwaslab", exclude=["STATUS"], study="BBJ_T2D", trait=TRAIT, verbose=False)
    before = len(study.data)
    study.infer_build(verbose=False)
    if study.build != BUILD:
        raise InputError(f"BBJ coordinates inferred as {study.build}; this workflow requires GRCh37 reference panels")
    study.basic_check(remove=True, remove_dup=True, verbose=False)
    panel = builtin_eaf_path(study.build)
    population = study.infer_ancestry(ref_path=panel, verbose=False)
    confidence = study.meta["gwaslab"]["genome_build_confidence"]
    inference = {
        "build": "GRCh37", "build_confidence": confidence, "ancestry": study.ancestry,
        "closest_population": population, "ancestry_panel": panel.name, "log": "results/inference.log",
    }
    study.log.save(str(results / "inference.log"), verbose=False)
    print(f"BBJ inferred build: GRCh37 ({confidence}); closest ancestry: {study.ancestry} ({population})", flush=True)
    # --8<-- [end:real_infer]

    # --8<-- [start:real_qc]
    gl.io.write_table(study.lookup_status().reset_index(), results / "status-qc.tsv")
    study.save(fmt="gsf", out=results / "t2d-qc.gsf", write_log=False, verbose=False)
    # --8<-- [end:real_qc]

    # --8<-- [start:real_genome]
    leads = study.get_lead(out=results / "leads.tsv", use_p=True, anno=genome_gtf is not None,
                           gtf_path=genome_gtf, verbose=False)
    plt.close(study.plot_mqq(title=TRAIT, highlight=[LEAD], stratified=True,
                             style_overrides={"figure.width": "double", "axes.skip": 2},
                             out=figures / "manhattan-qq.png", verbose=False))
    # --8<-- [end:real_genome]
    if genome_gtf is not None:
        plot_gene_manhattan(study, leads, figures)
    lead_study = gl.Sumstats(leads, fmt="gwaslab", build=BUILD,
                            other=[column for column in ("GENE", "LOCATION") if column in leads], verbose=False)
    return study, lead_study, {"inference": inference, "before_qc": before,
                               "after_qc": len(study.data), "lead_count": len(leads)}


def check_novelty(lead_study, inputs, results):
    # --8<-- [start:bbj_novelty]
    # Early T2D GWAS loci represented by the corresponding leads in this study (Tutorial chapter 5).
    known = pd.DataFrame({
        "CHR": [3, 3, 6, 8, 9, 10, 10, 11, 16, 17],
        "POS": [12383714, 185536223, 20686996, 118184783, 22134094,
                94436851, 114754088, 2858440, 53800954, 36099840],
    })
    known_path = gl.io.write_table(known, inputs / "known-loci.tsv")
    novelty = lead_study.get_novel(known_path=known_path, if_get_lead=False, novel_window_kb=NOVEL_WINDOW_KB,
                                   out=results / "novelty.tsv", verbose=False)
    # --8<-- [end:bbj_novelty]
    return {"window_kb": NOVEL_WINDOW_KB, "reference_loci": len(known),
            "within_reference": int(novelty["NOVEL"].eq(False).sum()),
            "outside_reference": int(novelty["NOVEL"].eq(True).sum())}


def check_catalog_novelty(lead_study, inputs, results):
    from gwaslab_agent.reference.gwascatalog.client import GWASCatalogClient

    # --8<-- [start:bbj_catalog_novelty]
    trait = "MONDO_0005148"
    sig_level = 5e-8
    client = GWASCatalogClient(timeout=45)
    associations = client.get_known_variants_for_trait(
        trait, sig_level=sig_level, show_child_traits=False, cache_dir=str(inputs), size=500,
    )
    known = associations[["CHR", "POS", "SNPID"]].drop_duplicates(subset=["CHR", "POS"]).copy()
    if known.empty:
        raise InputError(f"GWAS Catalog returned no significant mapped loci for {trait}")
    known["CHR"] = known["CHR"].str.upper().map(gl.get_chr_to_number()).astype(int)
    known_path = gl.io.write_table(known, inputs / "catalog-t2d-known-grch38.tsv")

    lifted_leads = lead_study.copy()
    lifted_leads.liftover(to_build="38", filter_by_status=False, verbose=False)
    if lifted_leads.build != "38" or lifted_leads.data.empty:
        raise InputError("No BBJ leads could be lifted to GRCh38 for the Catalog comparison")
    novelty = lifted_leads.get_novel(known_path=known_path, if_get_lead=False, novel_window_kb=NOVEL_WINDOW_KB,
                                     out=results / "novelty-catalog.tsv", verbose=False)
    # --8<-- [end:bbj_catalog_novelty]
    return {"status": "ok", "trait": trait, "show_child_traits": False, "checked_date": date.today().isoformat(),
            "build": "GRCh38", "p_less_than": sig_level, "window_kb": NOVEL_WINDOW_KB,
            "reference_associations": len(associations), "reference_loci": len(known), "compared": len(novelty),
            "unmapped": len(lead_study.data) - len(novelty), "within_reference": int(novelty["NOVEL"].eq(False).sum()),
            "outside_reference": int(novelty["NOVEL"].eq(True).sum()),
            "reference_path": "inputs/catalog-t2d-known-grch38.tsv", "result_path": "results/novelty-catalog.tsv"}


def check_cis_trans(lead_study, locus, genes, inputs, results, figures):
    from matplotlib import pyplot as plt

    # --8<-- [start:bbj_gene_table]
    columns = {"gene_name": "TARGET_GENE", "gene_id": "ENSEMBL_GENE_ID", "seqname": "CHR",
               "start": "START", "end": "END"}
    gene_table = gl.io.read_annotation(genes, features={"gene"}, usecols=list(columns)).rename(columns=columns)
    gene_table = gene_table[list(columns.values())].astype({"CHR": int, "START": int, "END": int})
    gene_path = gl.io.write_table(gene_table, inputs / "genes-grch37.tsv")
    # --8<-- [end:bbj_gene_table]

    # --8<-- [start:bbj_cis_trans]
    pairs = pd.DataFrame([
        (LEAD, "PAX4"), (LEAD, "SND1"), ("7:157038803_A_G", "PAX4"),
        ("11:2858440_G_A", "PAX4"), ("11:2858440_G_A", "KCNQ1"),
    ], columns=["SNPID", "TARGET_GENE"])
    paired = pairs.merge(lead_study.data, on="SNPID", how="left", validate="many_to_one")
    if paired["POS"].isna().any():
        raise InputError("A variant in the cis/trans examples is missing from the BBJ lead table")
    pax4_rsid = locus.data.loc[locus.data["SNPID"].eq(LEAD), "rsID"].item()
    paired.loc[paired["SNPID"].eq(LEAD), "rsID"] = pax4_rsid
    gl.io.write_table(paired[["SNPID", "rsID", "TARGET_GENE"]], inputs / "variant-gene-pairs.tsv")

    view = lead_study.copy()
    view.data = paired
    classified = view.check_cis(known=gene_path, group_key="TARGET_GENE", window_kb=CIS_WINDOW_KB,
                                out=results / "cis-trans.tsv", verbose=False)
    view.data = classified
    view.fill_data(cols=["MLOG10P"], verbose=False)
    fig = view.plot_gwheatmap(title="BBJ T2D leads and selected gene positions",
                              style_overrides={"figure.width": "onehalf"}, verbose=False)
    ax = fig.axes[0]
    left, right = ax.get_xlim()
    ax.set_xlim(left, right + 0.035 * (right - left))  # Keep the rightmost marker inside the plot.
    fig.savefig(figures / "cis-trans.png", dpi=180, bbox_inches="tight")
    plt.close(fig)
    # --8<-- [end:bbj_cis_trans]
    return {"window_kb": CIS_WINDOW_KB, "reference_genes": len(gene_table),
            "counts": classified["CIS/TRANS"].value_counts().to_dict()}


def plot_gene_manhattan(study, leads, figures):
    from matplotlib import pyplot as plt

    # --8<-- [start:gene_manhattan]
    labels = leads.dropna(subset=["GENE"]).nsmallest(14, "P").set_index("SNPID")["GENE"]
    view = study.copy()
    view.data["GENENAME"] = view.data["SNPID"].map(labels)
    plt.close(view.plot_manhattan(anno="GENENAME", anno_set=labels.index.tolist(), highlight=[LEAD],
                                   title="BBJ type 2 diabetes · nearest Ensembl genes",
                                   style_overrides={"figure.width": "double", "axes.skip": 2, "labels.rotation": 90},
                                   out=figures / "manhattan-genes.png", verbose=False))
    # --8<-- [end:gene_manhattan]


def harmonize_locus(study, genes, results):
    # --8<-- [start:real_harmonize]
    locus = study.copy()
    locus.filter_region(region=REGION, verbose=False)
    locus.harmonize(basic_check=False, ref_seq=REF / "chr7.fasta.gz", verbose=False)
    locus.assign_rsid(ref_path=REF / "1kg_dbsnp151_hg19_auto_hm3_chr7_variants.txt.gz", verbose=False)
    gl.io.write_table(locus.lookup_status().reset_index(), results / "status-aligned.tsv")
    locus.get_lead(anno=True, gtf_path=genes, use_p=True, out=results / "locus-leads.tsv", verbose=False)
    locus.save(fmt="gsf", out=results / "aligned.gsf", write_log=False, verbose=False)
    # --8<-- [end:real_harmonize]
    return locus


def fine_map(locus, genes, results, figures):
    from matplotlib import pyplot as plt

    # --8<-- [start:real_ld]
    genotypes = gl.io.open_genotypes(VCF, build=BUILD)
    block = genotypes.read(region=REGION)
    panel = block.variants.data
    usable = panel["ALTS"].str.len().eq(1) & np.isfinite(block.values).all(axis=1) & (np.ptp(block.values, axis=1) > 0)
    order = panel.loc[usable, ["ID", "CHR", "POS", "COUNTED_ALLELE", "REF"]].rename(
        columns={"ID": "SNPID", "COUNTED_ALLELE": "EA", "REF": "NEA"})
    order_path = gl.io.write_table(order, results / "ld-variants.tsv")
    matrix_path = results / "ld-signed-r.tsv"
    np.savetxt(matrix_path, np.corrcoef(block.values[usable.to_numpy()]), delimiter="\t")
    ld = gl.io.read_ld(matrix_path, variants=order, statistic="r", allele_coding="ea")
    gl.io.write_ld(results / "locus.ld.zip", ld)

    abf = locus.run_abf_finemapping(variant_ids=[LEAD], window_kb=WINDOW_KB, out=results / "abf.tsv", verbose=False)
    files = locus.extract_ld_matrix(ld_map_path=order_path, ld_path=matrix_path, ld_fmt="txt", ld_statistic="r",
                                    ld_map_rename_dic={column: column for column in order},
                                    loci=[LEAD], window_kb=WINDOW_KB, out=results / "susie", verbose=False)
    susie = locus.run_susie_rss(filelist=files["filelist"], L=1, backend="python", show_diagnostic=False,
                                out=results / "susie.tsv", verbose=False)
    # --8<-- [end:real_ld]

    calls = genotypes.read_calls(region="7:127253550-127253550", sample_indices=[0])
    variant = calls.variants.data.iloc[0]
    gl.io.write_table(pd.DataFrame({"IID": calls.samples["IID"], "SNPID": variant["ID"],
                                    "GT": calls.calls[0][0].gt}), results / "reference-call.tsv")

    # --8<-- [start:real_panels]
    plt.close(locus.plot_region(region=REGION, lead=[LEAD], ld_vcf=VCF, gtf=genes,
                                show_recombination=False, out=figures / "regional-ld.png", verbose=False))
    layout = {"panels": [
        {"kind": "regional", "data": "t2d", "title": TRAIT, "ld_vcf": str(VCF), "lead": [LEAD], "recombination": False},
        {"kind": "pip", "pipcs": "susie"},
        {"kind": "genes", "gtf": str(genes)},
    ]}
    for extension in ("png", "svg"):
        plt.close(gl.plot_panels(layout, region=REGION, data={"t2d": locus, "susie": susie},
                                 style_overrides={"figure.width": "double", "scatter.rasterized": False},
                                 out=figures / f"locus.{extension}", verbose=False))
    # --8<-- [end:real_panels]
    return {"abf_variants": len(abf), "abf_credible_set": int(abf["CREDIBLE_SET"].sum()),
            "susie_variants": len(susie), "susie_credible_set": int(susie["CREDIBLE_SET_INDEX"].gt(0).sum())}


def select_signals(study, results):
    """Select independent signals with stepwise COJO across the regional panel."""
    if shutil.which("plink2") is None or find_spec("pgenlib") is None:
        return {"status": "skipped", "reason": "COJO needs plink2 on PATH and pgenlib (gwaslab-agent[plink])"}
    # --8<-- [start:real_cojo]
    # COJO reads a PLINK reference and matches variants by ID and allele pair.
    reference = results / "cojo-reference"
    subprocess.run(["plink2", "--vcf", str(VCF), "--set-all-var-ids", "@:#_$r_$a",
                    "--new-id-max-allele-len", "100", "missing", "--snps-only", "just-acgt",
                    "--max-alleles", "2", "--rm-dup", "exclude-all", "--mac", "1",
                    "--make-bed", "--threads", "1", "--out", str(reference)],
                   check=True, stdout=subprocess.DEVNULL)
    window = study.copy()
    window.filter_region(region=COJO_REGION, verbose=False)
    joint = window.run_cojo(bfile=reference, cojo_slct=True, out=results / "cojo-joint.tsv", verbose=False)
    # --8<-- [end:real_cojo]
    matched = re.search(r"([\d,]+) matched autosomal variants", window.log.log_text)
    columns = ["SNPID", "EAF", "EAF_REF", "BETA", "P", "BETA_JOINT", "SE_JOINT", "P_JOINT"]
    selected = joint[columns].astype(object).where(joint[columns].notna(), None).to_dict("records")
    print(f"COJO selected {len(joint)} signals in {COJO_REGION}", flush=True)
    return {"status": "ok", "window": COJO_REGION, "window_variants": len(window.data),
            "matched_variants": int(matched[1].replace(",", "")) if matched else None,
            "table": "results/cojo-joint.tsv", "selected": selected}


def heritability_and_liftover(study, locus, results):
    # --8<-- [start:real_heritability]
    ld_scores = str(REF / "eas_ldscores" / "@")
    h2 = study.estimate_h2_by_ldsc(ref_ld_chr=ld_scores, w_ld_chr=ld_scores, munge=True,
                                  out=results / "h2.tsv", verbose=False).iloc[0]
    heritability = {
        "table": "results/h2.tsv",
        "observed_h2": float(h2["h2_obs"]), "se": float(h2["h2_se"]),
        "intercept": float(h2["Intercept"]), "intercept_se": float(h2["Intercept_se"]),
        "lambda_gc": float(h2["Lambda_gc"]), "mean_chi2": float(h2["Mean_chi2"]),
        "ratio": float(h2["Ratio"]), "ratio_se": float(h2["Ratio_se"]),
    }
    print(f"LDSC observed h² {heritability['observed_h2']:.4f} (SE {heritability['se']:.4f}), "
          f"intercept {heritability['intercept']:.4f}")
    # --8<-- [end:real_heritability]

    # --8<-- [start:real_liftover]
    lifted = locus.copy()
    lifted.liftover(to_build="38", verbose=False)
    lifted.save(fmt="gsf", out=results / "locus-grch38.gsf", write_log=False, verbose=False)
    before = locus.data.loc[locus.data["rsID"].eq(LEAD_RSID), ["CHR", "POS"]].iloc[0]
    after = lifted.data.loc[lifted.data["rsID"].eq(LEAD_RSID), ["CHR", "POS"]].iloc[0]
    source, target = (f"{lead.CHR}:{lead.POS}" for lead in (before, after))
    print(f"Liftover retained {len(lifted.data)}/{len(locus.data)} rows. {LEAD_RSID} {source} → {target}")
    # --8<-- [end:real_liftover]
    return {
        "heritability": heritability,
        "liftover": {
            "gsf": "results/locus-grch38.gsf",
            "from_build": "GRCh37", "to_build": "GRCh38",
            "input_variants": len(locus.data), "retained_variants": len(lifted.data),
            "lead_rsid": LEAD_RSID, "lead_from": source, "lead_to": target,
        },
    }


def align_chr7(study):
    study.harmonize(basic_check=False, ref_seq=REF / "chr7.fasta.gz", verbose=False)
    study.fix_id(fixid=True, forcefixid=True, overwrite=True, verbose=False)


def compare_bbj_bmi(study, bmi_path, results, figures):
    from matplotlib import pyplot as plt

    # --8<-- [start:real_compare]
    bmi = gl.load(bmi_path, fmt="ssf", build=BUILD, trait="BBJ BMI", chrom_pat="^7$", verbose=False)
    bmi.basic_check(remove=True, remove_dup=True, verbose=False)
    t2d = study.copy()
    t2d.filter_value(expr="CHR == 7", verbose=False)
    for trait in (t2d, bmi):
        align_chr7(trait)
    pair = gl.SumstatsMulti([t2d, bmi], names=["BBJ T2D", "BBJ BMI"], verbose=False)
    lead = str(t2d.data.loc[t2d.data["POS"].eq(127253550)].nsmallest(1, "P")["SNPID"].iloc[0])
    plt.close(pair.plot_miami(title="BBJ T2D and BMI · chromosome 7", out=figures / "miami-chr7.png", verbose=False))
    plt.close(pair.plot_compare_effect(anno="CHR:POS", anno_set=[lead], anno_alias={lead: "PAX4"},
                                       title="BBJ T2D and BMI lead effects · chromosome 7",
                                       xlabel="BBJ T2D log odds", ylabel="BBJ BMI effect (β)",
                                       out=figures / "compare-effects-chr7.png", verbose=False))
    pair.run_coloc_abf(loci=[lead], window_kb=WINDOW_KB, types=["cc", "quant"], sdy=[None, 1.],
                       out=results / "coloc.tsv", verbose=False)
    # --8<-- [end:real_compare]
