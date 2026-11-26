"""Match score weights to target alleles and apply them with PLINK 2."""

import shlex
from pathlib import Path

import numpy as np
import pandas as pd

from gwaslab_agent.io.files import chr_path, has_chr_placeholder
from gwaslab_agent.common.errors import InputError, OpError, UsageError
from gwaslab_agent.common.process import run_process
from gwaslab_agent.common.tools import require_tool
from gwaslab_agent.io.files import read_text
from gwaslab_agent.io.formats.plink import plink_input_args, resolve_plink_files
from gwaslab_agent.io.formats.tabular import write_delimited
from gwaslab_agent.io.plink import PlinkDataset
from gwaslab_agent.io.prs import read_prs
from gwaslab_agent.schema.genomic import MetadataSource


def _calculate_prs(sumstats, *, bfile=None, pfile=None, vcf=None, out, id_to_use=None,
                   threads=1, memory=None, mode=None, plink2="plink2", species, build, log):
    """Score one model on a whole target or disjoint chromosome filesets."""
    inputs = {fmt: str(path) for fmt, path in (("bfile", bfile), ("pfile", pfile), ("vcf", vcf))
              if path is not None}
    if len(inputs) != 1:
        raise UsageError("Specify exactly one of bfile, pfile, and vcf")
    fmt, pattern = next(iter(inputs.items()))
    modifiers = shlex.split(mode or "")
    se = "se" in modifiers
    query = _score_weights(sumstats, id_to_use, se)
    chroms = sorted(query["CHR"].dropna().unique()) if has_chr_placeholder(pattern) else [None]
    work = Path(out)
    source = MetadataSource("sumstats", species, build)
    match_key = "ID" if id_to_use is not None else "POS"
    filesets, candidates, ids = {}, [], []
    for chrom in chroms:
        path = chr_path(pattern, chrom)
        files = _score_fileset(fmt, path, work / f"target-{chrom}", plink2, threads, memory)
        target = PlinkDataset(files, source).variant_table.data
        if chrom is not None:
            target = target.loc[target["CHR"] == chrom]
        # Count duplicate target IDs across shards, including rows outside the score.
        ids.append(target["ID"])
        subset = target.loc[target[match_key].isin(query[match_key]),
                            ["CHR", "POS", "ID", "COUNTED_ALLELE", "OTHER_ALLELE", "REF", "ALTS"]]
        candidates.append(subset)
        filesets[chrom] = files
    if not candidates:
        raise InputError("No chromosomes in the scoring model")
    target_ids = pd.concat(ids, ignore_index=True)
    duplicates = target_ids[target_ids.duplicated()].unique()
    model = _match_score_rows(query, pd.concat(candidates, ignore_index=True), by_id=id_to_use is not None,
                              allow_partial=True, duplicate_ids=duplicates,
                              reject_duplicate_ids="ignore-dup-ids" not in modifiers, log=log)
    outputs = []
    for chrom, files in filesets.items():
        flags = plink_input_args(files)
        part = model
        if chrom is not None:
            part = model.loc[query.loc[model.index, "CHR"].eq(chrom)]
            if part.empty:
                continue
            flags.extend(["--chr", str(chrom)])
        outputs.append(_score_model(part, work / f"score-{chrom}.model", flags, threads=threads,
                                    memory=memory, mode=modifiers, plink2=plink2, log=log))
    return read_prs(outputs[0], chromosomes=outputs[1:], se=se)


def _score_weights(sumstats, id_to_use, se):
    if sumstats.empty:
        raise InputError("No variants in the score weights")
    weight = "SE" if se else "BETA"
    columns = {"CHR", "EA", weight, id_to_use or "POS"}
    if missing := columns - set(sumstats):
        raise InputError(f"Missing score columns: {sorted(missing)}")
    query = sumstats[list(columns)].reset_index(drop=True).rename(columns={weight: "WEIGHT"})
    if id_to_use is not None:
        query["ID"] = sumstats[id_to_use].reset_index(drop=True).astype("string")
    query["NEA"] = pd.Series(sumstats.get("NEA", pd.NA), index=sumstats.index, dtype="string").array
    query["EA"] = query["EA"].astype("string")
    weights = pd.to_numeric(query["WEIGHT"], errors="coerce")
    if not np.isfinite(weights.to_numpy(float, na_value=np.nan)).all() or (se and weights.lt(0).any()):
        raise InputError(f"{weight} must contain finite {'nonnegative ' if se else ''}weights")
    query["WEIGHT"] = weights
    return query


def _score_fileset(fmt, path, prefix, plink2, threads, memory):
    if fmt != "vcf":
        return resolve_plink_files(path, fmt=fmt)
    args = [plink2, "--vcf", str(path), "--set-missing-var-ids", "@:#:$r:$a",
            "--make-pgen", "--out", str(prefix), "--threads", str(threads)]
    if memory is not None:
        args.extend(["--memory", str(memory)])
    run_process(args, check=True)
    return resolve_plink_files(prefix, fmt="pfile")


def _score_model(model, model_path, genotype_args, *, threads=1, memory=None, mode, plink2="plink2", log):
    """Run PLINK and verify the scored variant list before publishing scores."""
    require_tool(plink2, "PLINK2", log=log)
    write_delimited(model, model_path, sep="\t", index=False, float_format="%.17g")
    prefix = str(model_path.with_suffix(""))
    modifiers = list(mode)
    if not {"list-variants", "list-variants-zs"}.intersection(modifiers):
        modifiers.append("list-variants")
    if "header-read" not in modifiers and "header" not in modifiers:
        modifiers.append("header")
    descriptors = [item for item in modifiers if item.startswith("cols=")]
    if len(descriptors) > 1:
        raise UsageError("Specify a single PLINK score column descriptor")
    descriptor = descriptors[0] if descriptors else "cols="
    columns = descriptor.removeprefix("cols=").split(",")
    relative = not columns[0] or columns[0].startswith(("+", "-"))
    required = ["scoresums", "denom"]
    columns = [col for col in columns if col and col.lstrip("+-") not in required]
    columns.extend("+" + col if relative else col for col in required)
    modifiers = [item for item in modifiers if item != descriptor]
    args = [plink2, *genotype_args, "--score", str(model_path), "1", "2", "3",
            *modifiers, "cols=" + ",".join(columns), "--threads", str(threads), "--out", prefix]
    if memory is not None:
        args.extend(["--memory", str(memory)])
    run_process(args, check=True)
    suffix = ".zst" if "list-variants-zs" in modifiers else ""
    used = read_text(prefix + ".sscore.vars" + suffix).splitlines()
    if len(used) != len(model) or set(used) != set(model["ID"]):
        raise OpError(f"PLINK 2 scored {len(used)} variants; expected the {len(model)} matched variants")
    log.write(f" -PLINK 2 scored {len(used)} variants")
    return prefix + (".sscore.zst" if "zs" in modifiers else ".sscore")


def _match_score_rows(score, target, *, allow_partial, log, by_id=False, duplicate_ids=None, reject_duplicate_ids=False):
    coordinates = ["CHR", "ID"] if by_id else ["CHR", "POS"]
    query = score.loc[score[coordinates].notna().all(axis=1), [*coordinates, "EA", "NEA", "WEIGHT"]]
    query = query.reset_index(names="_row")
    candidates = target[["CHR", "POS", "ID", "COUNTED_ALLELE", "OTHER_ALLELE", "REF", "ALTS"]].copy()
    ids = candidates["ID"]
    if duplicate_ids is None:
        duplicate_ids = ids[ids.duplicated()].unique()
    candidates["_duplicate_id"] = ids.isin(duplicate_ids) & ~ids.isin(("", ".")) & ids.notna()
    candidates = candidates.loc[candidates["CHR"].notna() & candidates["POS"].notna()]
    hits = query.merge(candidates, on=coordinates, how="inner")
    hits["EA"] = _matched_effect_allele(hits)
    hits = hits.loc[hits["EA"].notna()]

    if reject_duplicate_ids and hits["_duplicate_id"].any():
        duplicate = hits.loc[hits["_duplicate_id"], "ID"].iloc[0]
        raise InputError(f"Duplicate target ID {duplicate!r}; use ignore-dup-ids to skip duplicate IDs")
    multiple = hits["_row"].duplicated(keep=False) | hits["_duplicate_id"]
    ambiguous = hits.loc[multiple, "_row"].nunique()
    unique = hits.loc[~hits["_row"].isin(hits.loc[multiple, "_row"])]
    repeated = unique["ID"].duplicated(keep=False)
    invalid_id = unique["ID"].isna() | unique["ID"].isin(("", "."))
    ambiguous += (repeated & ~invalid_id).sum()
    model = unique.loc[~(repeated | invalid_id), ["_row", "ID", "EA", "WEIGHT"]].set_index("_row")
    unmatched = len(query) - len(model) - ambiguous
    missing = len(score) - len(query)
    field = "IDs" if by_id else "coordinates"
    counts = (f"Score matching: {len(model)}/{len(score)} matched, {missing} missing {field}, "
              f"{unmatched} unmatched, {ambiguous} ambiguous")
    if model.empty or (len(model) != len(score) and not allow_partial):
        raise InputError(counts)
    if len(model) != len(score):
        log.warning(counts)
    else:
        log.write(counts)
    return model


def _matched_effect_allele(hits):
    ea = hits["EA"].str.upper()
    nea = hits["NEA"].str.upper()
    first = hits["COUNTED_ALLELE"].astype("string")
    second = hits["OTHER_ALLELE"].astype("string")
    forward = ea.eq(first.str.upper()) & (nea.isna() | nea.eq(second.str.upper()))
    reverse = ea.eq(second.str.upper()) & (nea.isna() | nea.eq(first.str.upper()))
    matched = first.where(forward).fillna(second.where(reverse))
    multi = hits["ALTS"].str.len().gt(1).fillna(False)
    if multi.any():
        matched.loc[multi] = [
            _multiallelic_effect(effect, other, ref, alts)
            for effect, other, ref, alts in zip(ea[multi], nea[multi], hits.loc[multi, "REF"], hits.loc[multi, "ALTS"])
        ]
    return matched


def _multiallelic_effect(effect, other, ref, alts):
    alleles = {str(a).upper(): a for a in (ref, *alts)}
    if pd.notna(other) and (other == effect or other not in alleles):
        return pd.NA
    return alleles.get(effect, pd.NA)
