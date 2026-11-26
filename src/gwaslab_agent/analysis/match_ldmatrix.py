"""Prepare LD and summary statistics in a shared variant order for each locus."""

from __future__ import annotations

from pathlib import Path
from urllib.parse import quote

import numpy as np
import pandas as pd

from gwaslab_agent.io.files import chr_path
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
    open_precomputed,
)
from gwaslab_agent.common.errors import GwaslabError, InputError, UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.ops.filter import filter_variants
from gwaslab_agent.ops.signals import get_lead
from gwaslab_agent.schema.region import GenomicInterval

_FILELIST_COLUMNS = ["SNPID", "SNPID_LIST", "LD_R_MATRIX", "LOCUS_SUMSTATS", "LOCUS",
                     "SUBSTUDY", "STUDY", "GROUP", "LD_STATISTIC", "LD_ALLELE_CODING"]


def _per_reference(value, count, *, default=None):
    if isinstance(value, (list, tuple)):
        if len(value) != count:
            raise UsageError(f"Expected one LD source entry per study ({count}), got {len(value)}")
        return value
    return [default if value is None else value] * count


def _lead_rows(sumstats, *, loci, loci_chrpos, locus, suffix, getlead_kwargs, exclude_hla, log):
    if loci is not None:
        leads = sumstats.loc[sumstats["SNPID"].isin(loci)]
    elif loci_chrpos is not None or locus is not None:
        coords = pd.MultiIndex.from_frame(sumstats[["CHR", "POS"]])
        leads = sumstats.loc[coords.isin(loci_chrpos if loci_chrpos is not None else [locus])]
    else:
        leads = get_lead(sumstats, p_col=f"P{suffix}", mlog10p_col=f"MLOG10P{suffix}",
                         log=log, **(getlead_kwargs or {"window_kb": 1000}))
    if exclude_hla:
        leads = filter_variants(leads, kind="hla", keep=False, log=log)
    return leads


def _prepare_locus(sumstats, lead, references, suffixes, *, window_kb, species, build, log):
    chrom, pos = lead["CHR"], lead["POS"]
    locus = extract_variants_in_locus(sumstats, window_kb, locus=(chrom, pos))
    for suffix in suffixes:
        effects = [key + suffix for key in ("BETA", "SE")]
        if all(key in locus for key in effects):
            locus = locus.dropna(subset=effects)
    if locus.empty:
        return locus, []
    interval = GenomicInterval.from_inclusive(chrom, max(1, int(locus["POS"].min())), int(locus["POS"].max()))
    matched, matched_sources = [], {}
    for index, (kind, path) in enumerate(references, 1):
        try:
            location = id(path) if kind == "precomputed" else Path(chr_path(path, interval.contig)).absolute()
            key = kind, location
            if key not in matched_sources:
                source = path if kind == "precomputed" else open_panel(location, kind, region=interval, species=species, build=build)
                matched_sources[key] = source, match_ld_reference(locus, source)
            matched.append(matched_sources[key])
        except (OSError, ValueError) as exc:
            raise InputError(f"Locus {lead['SNPID']}, study {index}: {exc}") from exc
        except GwaslabError as exc:
            raise type(exc)(f"Locus {lead['SNPID']}, study {index}: {exc}", hint_command=exc.hint_command) from exc
    keep = np.logical_and.reduce([indices >= 0 for _, indices in matched_sources.values()])
    log.write(f" -Locus {lead['SNPID']}: {int(keep.sum())} variants in all LD references")
    return locus.loc[keep], [(source, indices[keep]) for source, indices in matched]


def _locus_inputs(variants, matched, lead, studies, suffixes, *, group, statistic, **options):
    locus_id = lead["SNPID"]
    matrix_studies = {}
    for index, (study, suffix, (source, indices)) in enumerate(zip(studies, suffixes, matched), 1):
        # Each source was matched once to the common variant axis for this locus.
        source_id = id(source)
        matrix, message = None, ""
        if source_id not in matrix_studies:
            try:
                matrix, message = aligned_matrix(source, indices, variants, chromosome=lead["CHR"], statistic=statistic,
                                                 **options)
            except (OSError, ValueError) as exc:
                raise InputError(f"Locus {locus_id}, study {study}: {exc}") from exc
            except GwaslabError as exc:
                raise type(exc)(f"Locus {locus_id}, study {study}: {exc}", hint_command=exc.hint_command) from exc
            matrix_studies[source_id] = index
        rename = {"SNPID": "SNP", f"BETA{suffix}": "Beta", f"SE{suffix}": "Se", f"N{suffix}": "N"}
        stats = locus_sumstats(variants, [suffix]).rename(columns=rename)
        row = {"SNPID": locus_id, "LOCUS": locus_id, "SUBSTUDY": index, "STUDY": study, "GROUP": group}
        yield row, stats, matrix, matrix_studies[source_id], message


def _ordered_sources(studies, *, ld_bundle, ld_paths, ld_maps, ld_types, ld_map_dics, ld_map_kwargs, bfile, pfile,
                     vcf, statistic, square, add_transpose, species, build, log):
    count = len(studies)
    if ld_bundle is not None:
        if any(value is not None for value in (bfile, pfile, vcf, ld_paths, ld_maps)):
            raise UsageError("ld_bundle is mutually exclusive with other LD sources")
        if isinstance(ld_bundle, (str, Path)) or len(ld_bundle) != count or any(path is None for path in ld_bundle):
            raise UsageError(f"ld_bundle requires {count} entries in study order")
    defaults = (ld_bundle, ld_paths, ld_maps, ld_types, ld_map_dics, bfile, pfile, vcf)
    columns = [_per_reference(value, count) for value in defaults]
    sources, precomputed = [], {}
    for study, (bundle, raw, ld_map, fmt, mapping, bed, pgen, variants) in zip(studies, zip(*columns)):
        if (raw is None) != (ld_map is None):
            raise UsageError(f"Study {study} needs both a precomputed LD matrix and its ordered variant map")
        if bundle is not None or raw is not None:
            try:
                path = Path(bundle if bundle is not None else raw).absolute()
                map_path = Path(ld_map).absolute() if ld_map is not None else None
                map_columns = tuple(mapping.items()) if isinstance(mapping, dict) else mapping
                key = path, map_path, fmt or "npz", None if map_columns is None else tuple(map_columns)
                if key not in precomputed:
                    precomputed[key] = open_precomputed(path, map_path=map_path, fmt=fmt or "npz", map_columns=mapping,
                                                        map_options=ld_map_kwargs, square=square, add_transpose=add_transpose,
                                                        species=species, build=build, statistic=statistic, log=log)
            except (GwaslabError, OSError, ValueError) as exc:
                raise InputError(f"Study {study}: {exc}") from exc
            sources.append(("precomputed", precomputed[key]))
        else:
            choices = [(kind, path) for kind, path in (("bfile", bed), ("pfile", pgen), ("vcf", variants))
                       if path is not None]
            if len(choices) != 1:
                raise UsageError(f"Study {study} needs one LD source: bfile, pfile, vcf or ld_bundle")
            sources.append(choices[0])
    return sources


def tofinemapping_m(
    sumstats: pd.DataFrame,
    studies=None,
    group=None,
    ld_paths=None,
    ld_types=None,
    ld_maps=None,
    ld_map_dics=None,
    bfile=None,
    pfile=None,
    vcf=None,
    locus=None,
    loci=None,
    loci_chrpos=None,
    out="./",
    plink="plink",
    plink2="plink2",
    window_kb=1000,
    threads=1,
    mode="r",
    exclude_hla=False,
    getlead_kwargs=None,
    memory=None,
    overwrite=False,
    *,
    log: Log,
    suffixes=None,
    ld_map_kwargs=None,
    ld_if_square=False,
    ld_if_add_T=False,
    extra_plink_option="",
    tabix=None,
    ld_bundle=None,
    species="homo sapiens",
    build=None,
) -> tuple[str | None, pd.DataFrame, str]:
    """Export common variants and LD per study, keeping sign and variant order explicit."""
    if studies is None:
        sizes = [len(value) for value in (ld_paths, ld_maps, ld_bundle, bfile, pfile, vcf)
                 if isinstance(value, (list, tuple))]
        studies = [f"Study_{index + 1}" for index in range(max([2, *sizes]))]
    suffixes = suffixes or [""] * len(studies)
    if len(suffixes) != len(studies):
        raise UsageError("Expected a column suffix for each study")
    group = group or "multi"
    statistic = ld_statistic(mode)
    if ld_if_square:
        statistic = "r2"
    missing = set(VARIANT_COLUMNS) - set(sumstats.columns)
    if missing:
        raise InputError(f"Missing summary statistic columns: {', '.join(sorted(missing))}")
    sumstats = sumstats.dropna(subset=VARIANT_COLUMNS)
    if sumstats["SNPID"].duplicated().any():
        raise InputError("Fine-mapping summary statistics contain duplicate SNP IDs")
    leads = _lead_rows(sumstats, loci=loci, loci_chrpos=loci_chrpos, locus=locus, suffix=suffixes[0],
                       getlead_kwargs=getlead_kwargs, exclude_hla=exclude_hla, log=log)
    references = _ordered_sources(studies, ld_bundle=ld_bundle, ld_paths=ld_paths, ld_maps=ld_maps,
                                  ld_types=ld_types, ld_map_dics=ld_map_dics, ld_map_kwargs=ld_map_kwargs,
                                  bfile=bfile, pfile=pfile, vcf=vcf, statistic=statistic, square=ld_if_square,
                                  add_transpose=ld_if_add_T, species=species, build=build, log=log)
    label = quote(str(group), safe=":")

    def inputs():
        for _, lead in leads.iterrows():
            variants, matched = _prepare_locus(sumstats, lead, references, suffixes, window_kb=window_kb,
                                               species=species, build=build, log=log)
            if variants.empty:
                continue
            yield from _locus_inputs(
                variants, matched, lead, studies, suffixes, group=group, statistic=statistic, plink=plink, plink2=plink2,
                threads=threads, memory=memory, extra_plink_option=extra_plink_option, log=log,
            )

    def filelist_name(_table):
        last_locus = quote(str(leads.iloc[-1]["SNPID"]), safe=":")
        return f"{label}_{len(studies)}study_{last_locus}_{window_kb}kb.filelist"

    return write_ld_filelist(inputs(), out=out, label=label, window_kb=window_kb, statistic=statistic,
                             columns=_FILELIST_COLUMNS, filelist_name=filelist_name, log=log)
