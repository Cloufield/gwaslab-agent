"""Per-locus, ordered LD files for single-matrix fine-mapping."""

from __future__ import annotations

from urllib.parse import quote

import numpy as np
import pandas as pd

from gwaslab_agent.analysis.finemap_inputs import (
    VARIANT_COLUMNS,
    extract_variants_in_locus,
    ld_statistic,
    locus_sumstats,
    write_ld_filelist,
)
from gwaslab_agent.analysis.ld_sources import (
    aligned_matrix,
    match_ld_reference,
    open_panel,
)
from gwaslab_agent.common.errors import GwaslabError, InputError, UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.io.formats.plink import _process_plink_input_files
from gwaslab_agent.ops.filter import filter_variants
from gwaslab_agent.ops.signals import get_lead
from gwaslab_agent.schema.region import GenomicInterval


def _single_ld_loci(sumstats, *, loci, loci_chrpos, suffixes, lead_window_kb, sig_level, exclude_hla, log):
    if loci_chrpos is not None:
        leads = pd.DataFrame([{"SNPID": f"{chrom}:{pos}", "CHR": chrom, "POS": pos} for chrom, pos in loci_chrpos])
    elif loci is not None:
        leads = sumstats.loc[sumstats["SNPID"].isin(loci)]
    else:
        leads = get_lead(sumstats, p_col="P" + suffixes[0], mlog10p_col="MLOG10P" + suffixes[0],
                         window_kb=lead_window_kb, sig_level=sig_level, log=log)
    return filter_variants(leads, kind="hla", keep=False, log=log) if exclude_hla and not leads.empty else leads


def _finite_effects(variants, suffixes, log):
    """Drop rows whose BETA or SE (per suffix, when both exist) is missing or infinite."""
    for suffix in suffixes:
        effects = [key + suffix for key in ("BETA", "SE")]
        if all(key in variants for key in effects):
            values = variants[effects].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
            finite = np.isfinite(values).all(axis=1)
            if not finite.all():
                log.write(f" -Dropped {int((~finite).sum())} variant(s) with missing or non-finite "
                          f"{'/'.join(effects)}")
                variants = variants.loc[finite]
    return variants


def _single_ld_inputs(sumstats, leads, *, prepare_source, window_kb, statistic, fillldna, options, log,
                      suffixes=("",)):
    for _, lead in leads.iterrows():
        chrom, pos = lead["CHR"], lead["POS"]
        variants = extract_variants_in_locus(sumstats, window_kb, locus=(chrom, pos))
        variants = _finite_effects(variants.dropna(subset=VARIANT_COLUMNS), suffixes, log)
        if variants.empty:
            continue
        region = GenomicInterval.from_inclusive(chrom, int(variants["POS"].min()), int(variants["POS"].max()))
        try:
            source, preparation_log = prepare_source(region)
            indices = match_ld_reference(variants, source)
            keep = indices >= 0
            variants = variants.loc[keep]
            if variants.empty:
                log.write(f" -Locus {lead['SNPID']}: no matched variants")
                continue
            actual_statistic = statistic or "r"
            matrix, command_log = aligned_matrix(
                source, indices[keep], variants, chromosome=chrom, statistic=actual_statistic, fillldna=fillldna,
                context=f"Locus {lead['SNPID']}", log=log, **options)
        except GwaslabError as exc:
            raise type(exc)(f"Locus {lead['SNPID']}: {exc}", hint_command=exc.hint_command) from exc
        except (OSError, ValueError) as exc:
            raise InputError(f"Locus {lead['SNPID']}: {exc}") from exc
        yield lead, variants, matrix, preparation_log + command_log


def _write_single_ld(inputs, *, out, study, window_kb, statistic, suffixes, log):
    columns = ["SNPID", "SNPID_LIST", "LD_R_MATRIX", "LOCUS_SUMSTATS", "STUDY", "LD_STATISTIC", "LD_ALLELE_CODING"]
    study = str(study or "Study")
    label = quote(study, safe=":")
    exports = (({"SNPID": lead["SNPID"], "STUDY": study}, locus_sumstats(variants, suffixes), matrix, None, message)
               for lead, variants, matrix, message in inputs)
    return write_ld_filelist(exports, out=out, label=label, window_kb=window_kb, statistic=statistic, columns=columns,
                             filelist_name=lambda table: f"{label}_{len(table)}loci_{window_kb}kb.filelist", log=log)


def _to_finemapping(
    sumstats: pd.DataFrame,
    *,
    study=None,
    bfile=None,
    pfile=None,
    vcf=None,
    bgen=None,
    sample=None,
    loci=None,
    loci_chrpos=None,
    out="./",
    plink="plink",
    plink2="plink2",
    window_kb=1000,
    sig_level=5e-8,
    lead_window_kb=1000,
    threads=1,
    mode="r",
    exclude_hla=False,
    memory=None,
    overwrite=False,
    log: Log,
    suffixes=None,
    extra_plink_option="",
    fillldna=False,
    species="homo sapiens",
    build=None,
) -> tuple[str | None, pd.DataFrame, str]:
    """Generate matrices in effect-allele order from the specified genotypes."""
    sources = [(kind, path) for kind, path in (("bfile", bfile), ("pfile", pfile), ("vcf", vcf), ("bgen", bgen))
               if path is not None]
    if len(sources) != 1:
        raise UsageError("Specify one of bfile, pfile, vcf or bgen")
    kind, source = sources[0]
    statistic = ld_statistic(mode)
    suffixes = suffixes or [""]
    if sumstats["SNPID"].duplicated().any():
        raise InputError("Fine-mapping summary statistics contain duplicate SNP IDs")
    leads = _single_ld_loci(sumstats, loci=loci, loci_chrpos=loci_chrpos, suffixes=suffixes,
                            lead_window_kb=lead_window_kb, sig_level=sig_level, exclude_hla=exclude_hla, log=log)

    def prepare_source(region):
        if kind in ("bfile", "pfile"):
            return open_panel(source, kind, region=region, species=species, build=build), ""
        prefix, command_log, _, filetype = _process_plink_input_files(
            chrlist=[int(region.contig)], vcf=vcf, bgen=bgen, sample=sample, plink_log="", threads=threads,
            memory=memory, log=log, overwrite=overwrite, plink=plink, plink2=plink2, convert="bfile")
        return open_panel(prefix, filetype, region=region, species=species, build=build), command_log

    options = {"plink": plink, "plink2": plink2, "threads": threads, "memory": memory,
               "extra_plink_option": extra_plink_option}
    inputs = _single_ld_inputs(sumstats, leads, prepare_source=prepare_source, window_kb=window_kb,
                               statistic=statistic, fillldna=fillldna, options=options, log=log,
                               suffixes=suffixes)
    return _write_single_ld(inputs, out=out, study=study, window_kb=window_kb, statistic=statistic,
                            suffixes=suffixes, log=log)
