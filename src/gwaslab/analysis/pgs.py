"""Match a Catalog score to target genotypes and run an additive PLINK 2 score."""

from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from gwaslab.analysis.prs import _combine_all_chr_prs, _run_plink_score
from gwaslab.common.errors import InputError, OpError, UsageError
from gwaslab.common.process import run_process
from gwaslab.io import open_genotypes, read_score
from gwaslab.io.files import read_text
from gwaslab.io.formats.plink import plink_input_args, resolve_plink_files
from gwaslab.io.formats.tabular import write_delimited
from gwaslab.io.plink import PlinkDataset
from gwaslab.schema.build import resolve_build
from gwaslab.schema.genomic import MetadataSource

_MODEL_FLAGS = ("is_interaction", "is_dominant", "is_recessive", "is_haplotype", "is_diplotype")
_MODEL_FIELDS = ("dosage_0_weight", "dosage_1_weight", "dosage_2_weight", "inclusion_criteria")
_MISSING_VALUES = {"", ".", "na", "n/a", "nr", "nan"}


def score_catalog_file(path, *, target_build, score_build, bfile, pfile, vcf, allow_partial, log):
    """Validate a Catalog score before invoking the shared PLINK 2 runner."""
    if sum(value is not None for value in (bfile, pfile, vcf)) != 1:
        raise UsageError("Specify exactly one of bfile, pfile, and vcf")
    score = read_score(path, build=score_build)
    genomic = score.metadata["genomic"]
    score_assembly = genomic.build
    target_assembly = resolve_build(target_build, genomic.species)
    if target_assembly is None:
        raise InputError(f"Invalid or unknown target build: {target_build!r}")
    if score_assembly is None:
        raise InputError("Unknown score build. Supply score_build for the coordinates used in the file")
    if score_assembly != target_assembly:
        raise InputError(f"Score build {score_assembly.assembly} conflicts with target build {target_assembly.assembly}")
    _require_additive_model(score.data)
    target_source = MetadataSource("target_build", genomic.species, target_build)

    with TemporaryDirectory(prefix="gwaslab-pgs-") as directory:
        work = Path(directory)
        files = _prepare_score_target(work, target_source, bfile=bfile, pfile=pfile, vcf=vcf)
        target = PlinkDataset(files, target_source).variant_table
        model = _match_score_rows(score.data, target.data, allow_partial=allow_partial, log=log)
        model_path = work / "pgs.model"
        write_delimited(model, model_path, sep="\t", index=False, float_format="%.17g")
        output, _ = _run_plink_score(model_path, plink_input_args(files), mode="list-variants no-mean-imputation", log=log)
        used = read_text(work / "pgs.sscore.vars").splitlines()
        if len(used) != len(model) or set(used) != set(model["ID"]):
            raise OpError("PLINK 2 did not score the complete set of matched PGS variants")
        return _combine_all_chr_prs([output], preserve_sample_ids=True)


def _prepare_score_target(work, source, *, bfile, pfile, vcf):
    if vcf is None:
        return resolve_plink_files(bfile if bfile is not None else pfile, fmt="bfile" if bfile is not None else "pfile")
    dataset = open_genotypes(vcf, format="vcf", build=source.build)
    if dataset.metadata.build is None:
        raise InputError("VCF target build could not be resolved")
    prefix = work / "target"
    run_process(["plink2", "--vcf", str(dataset.path), "--set-missing-var-ids", "@:#:$r:$a",
                 "--make-pgen", "--threads", "1", "--out", str(prefix)], check=True)
    return resolve_plink_files(prefix, fmt="pfile")


def _require_additive_model(data):
    for field in _MODEL_FLAGS:
        if field not in data:
            continue
        values = set(data[field].str.strip().str.lower().unique()) - _MISSING_VALUES - {"false", "0"}
        if values:
            raise InputError(f"PGS model uses a non-additive or invalid {field} value")
    for field in _MODEL_FIELDS:
        if field in data and (~data[field].str.strip().str.lower().isin(_MISSING_VALUES)).any():
            raise InputError(f"PGS model uses unsupported {field}")
    if data["EA"].str.contains(r";|_x_", case=False, regex=True).any():
        raise InputError("PGS model uses complex effect alleles")


def _match_score_rows(score, target, *, allow_partial, log):
    coordinates = ["CHR", "POS"]
    query = score.loc[score[coordinates].notna().all(axis=1), [*coordinates, "EA", "NEA", "WEIGHT"]]
    query = query.rename_axis("_row").reset_index()
    candidates = target[["CHR", "POS", "ID", "COUNTED_ALLELE", "OTHER_ALLELE", "REF", "ALTS"]].copy()
    candidates["_duplicate_id"] = (
        candidates["ID"].duplicated(keep=False) & ~candidates["ID"].isin(("", ".")) & candidates["ID"].notna()
    )
    candidates = candidates.loc[candidates["CHR"].notna() & candidates["POS"].notna()]
    hits = query.merge(candidates, on=coordinates, how="inner")
    hits["EA"] = _matched_effect_allele(hits)
    hits = hits.loc[hits["EA"].notna()]

    multiple = hits["_row"].duplicated(keep=False) | hits["_duplicate_id"]
    ambiguous = hits.loc[multiple, "_row"].nunique()
    unique = hits.loc[~hits["_row"].isin(hits.loc[multiple, "_row"])]
    repeated = unique["ID"].duplicated(keep=False)
    invalid_id = unique["ID"].isna() | unique["ID"].isin(("", "."))
    ambiguous += (repeated & ~invalid_id).sum()
    model = unique.loc[~(repeated | invalid_id), ["ID", "EA", "WEIGHT"]]
    unmatched = len(query) - len(model) - ambiguous
    missing = len(score) - len(query)
    counts = (f"PGS matching: {len(model)}/{len(score)} matched, {missing} missing coordinates, "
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
    multi = nea.isna() & hits["ALTS"].str.len().gt(1).fillna(False)
    if multi.any():
        matched.loc[multi] = [
            next((allele for allele in (ref, *alts) if str(allele).upper() == effect), pd.NA)
            for effect, ref, alts in zip(ea[multi], hits.loc[multi, "REF"], hits.loc[multi, "ALTS"])
        ]
    return matched
