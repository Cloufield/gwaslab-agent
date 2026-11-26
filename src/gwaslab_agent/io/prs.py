"""Read individual score tables and combine chromosome-specific PLINK scores."""

from pathlib import Path

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.io.samples import sample_table
from gwaslab_agent.schema.samples import sample_keys

_COUNTS = ("ALLELE_CT", "DENOM", "NAMED_ALLELE_DOSAGE_SUM")


def _plink_scores(frame, profile, *, combine, profile_no_mean_imputation, profile_missing_phenotype):
    keys = sample_keys(frame)
    if profile:
        frame = frame.rename(columns={"CNT": "ALLELE_CT", "SCORE": "SCORE1_AVG", "SCORESUM": "SCORE1_SUM"})
        if "PHENO" in frame and profile_missing_phenotype is not None:
            phenotype = frame["PHENO"]
            missing = phenotype.astype("string").eq(str(profile_missing_phenotype))
            code = pd.to_numeric(profile_missing_phenotype, errors="coerce")
            if pd.notna(code):
                missing |= pd.to_numeric(phenotype, errors="coerce").eq(code)
            frame["PHENO"] = phenotype.mask(missing)
        if profile_no_mean_imputation:
            if "ALLELE_CT" not in frame:
                raise InputError("PLINK 1 no-mean-imputation requires CNT to reconstruct the score sum")
            frame["DENOM"] = frame["ALLELE_CT"]
    counts = [c for c in _COUNTS if c in frame]
    names = sorted({c.rsplit("_", 1)[0] for c in frame if c.endswith(("_AVG", "_SUM")) and c not in counts})
    if not names:
        raise InputError("PLINK score file has no score sums or averages")
    score_columns = [c for name in names for c in (name + "_AVG", name + "_SUM") if c in frame]
    for column in counts + score_columns:
        try:
            frame[column] = pd.to_numeric(frame[column].replace(["NA", "NaN", "nan", "-nan", ".", ""], float("nan")), errors="raise")
        except ValueError as exc:
            raise InputError(f"Invalid PLINK {column}: {exc}") from exc
    if "DENOM" in frame and frame["DENOM"].lt(0).any():
        raise InputError("Negative PLINK score denominator")
    values = counts.copy()
    for name in names:
        total, avg = name + "_SUM", name + "_AVG"
        if total not in frame and "DENOM" in frame:
            frame[total] = (frame[avg] * frame["DENOM"]).mask(frame["DENOM"].eq(0), 0.)
        if total in frame:
            if combine and "DENOM" in frame:
                frame[total] = frame[total].mask(frame["DENOM"].eq(0), 0.)
            values.append(total)
        if "DENOM" not in frame and avg in frame:
            if combine and total not in frame:
                if profile:
                    raise InputError("Combining PLINK 1 averages requires the effective denominator. "
                                     "Use score sums or confirm profile_no_mean_imputation for a matching run.")
                raise InputError("Combining score averages requires PLINK 2 DENOM (cols=+denom)")
            if not combine:
                values.append(avg)
    return (frame[keys + values] if combine else frame), keys, names


def read_prs(path, *, chromosomes=None, se=False, profile_no_mean_imputation=False, profile_missing_phenotype="-9"):
    """Read a sample table or combine PLINK chromosome files with identical sample keys.

    Supply the first path and optional additional paths in chromosome order.
    PLINK 2 supplies DENOM. PLINK 1 CNT is a denominator only for the appropriate scoring mode.
    """
    files = [path, *(chromosomes or [])]
    if len({Path(file).resolve() for file in files}) != len(files):
        raise InputError("Repeated chromosome score file")
    result = None
    expected_ids = None
    for file in files:
        suffixes = Path(file).suffixes
        frame = sample_table(file)
        if not ({".profile", ".sscore"} & set(suffixes)):
            if len(files) != 1:
                raise InputError("Chromosome aggregation requires PLINK .sscore or .profile files")
            sample_keys(frame)
            return frame
        part, keys, names = _plink_scores(frame, ".profile" in suffixes, combine=len(files) > 1,
                                        profile_no_mean_imputation=profile_no_mean_imputation,
                                        profile_missing_phenotype=profile_missing_phenotype)
        part = part.set_index(keys)
        if result is None:
            result = part
            expected_ids = part.index.sort_values()
        else:
            if (part.index.names != result.index.names or set(part.columns) != set(result.columns)
                    or not expected_ids.equals(part.index.sort_values())):
                raise InputError("Chromosome score files must have matching sample IDs and score columns")
            aligned = part.reindex(index=result.index, columns=result.columns)
            errors = [name + "_SUM" for name in names] if se else []
            if errors:
                # PLINK reports the square root of the sum of independent variances.
                result[errors] = np.hypot(result[errors], aligned[errors])
            additive = result.columns.difference(errors)
            result[additive] = result[additive] + aligned[additive]
    if "DENOM" in result:
        denom = result["DENOM"].where(result["DENOM"] > 0)
        for name in names:
            result[name + "_AVG_recal"] = result[name + "_SUM"] / denom
            if len(files) > 1:
                result[name + "_AVG"] = result[name + "_AVG_recal"]
    result = result.reset_index()
    result.attrs["plink_score_columns"] = [name + suffix for name in names for suffix in ("_SUM", "_AVG", "_AVG_recal")
                                          if name + suffix in result]
    return result


def observed_prs(frame, columns):
    """Mask undefined PLINK observations before fitting, binning or plotting scores."""
    if "DENOM" not in frame:
        return frame
    declared = frame.attrs.get("plink_score_columns")
    selected = []
    for column in frame.columns.intersection(columns):
        base, _, suffix = column.removesuffix("_recal").rpartition("_")
        if suffix not in {"SUM", "AVG"} or column == "NAMED_ALLELE_DOSAGE_SUM":
            continue
        # Serialized GWASLab tables retain the PLINK naming convention and denominator.
        if declared is not None:
            known_score = column in declared
        else:
            known_score = ((base.startswith("SCORE") and base[5:].isdigit())
                           or (base + "_AVG" in frame and base + "_SUM" in frame)
                           or base + "_AVG_recal" in frame)
        if known_score:
            selected.append(column)
    if selected:
        frame = frame.copy()
        unobserved = pd.to_numeric(frame["DENOM"], errors="raise").eq(0)
        frame.loc[unobserved, selected] = np.nan
    return frame


def write_prs_evaluation(tables, out):
    """Publish named evaluation tables together, restoring previous outputs on failure."""
    from gwaslab_agent.io.samples import write_sample_tables

    return write_sample_tables(tables, out)
