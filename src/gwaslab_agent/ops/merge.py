"""L2 ops: N-way merge of studies into one wide table, and its long form (ARCHITECTURE.md §3).

The wide table has one row per variant and the shared columns ``SNPID``, ``rsID``, ``CHR``,
``POS``, ``EA``, ``NEA``; every other column of study ``i`` (1-based) carries the suffix
``_i`` (``BETA_1``, ``STATUS_2``, ...). Alleles are those of the first study that has the
variant; the statistics of the other studies are aligned to them.
"""

from __future__ import annotations

import re
from collections.abc import Iterator, Sequence
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.frames import to_pandas, to_polars
from gwaslab_agent.common.log import Log
from gwaslab_agent.harmonize.casting import study_to_polars
from gwaslab_agent.schema.headers import flip_plan, shared_columns
from gwaslab_agent.schema.status import (
    FIELDS,
    status_columns,
    unchecked_status,
)
from gwaslab_agent.schema.status.code import status_field_expr, update_status_field_expr

if TYPE_CHECKING:
    import polars as pl

#: Columns shared by all studies of a wide table (not suffixed).
#: Columns that appear once in the wide table (groups marked shared in ``schema/headers``).
SHARED_COLUMNS = shared_columns()

_SUFFIX = re.compile(r"^(.+)_(\d+)$")
_MISSING_ALLELES = frozenset({"", "nan", "NaN", "<NA>", "None", "NA"})


_MERGE_PARTITION_ROWS = 500_000
_MATCH_COLUMNS = ("CHR", "POS", "EA", "NEA")
_KEY_COLUMNS = (*_MATCH_COLUMNS, "SNPID", "rsID")
_TEMPLATE_ALLELES = {"EA": "EA_MOLD", "NEA": "NEA_MOLD"}
_FILLABLE = frozenset({"OR", "OR_95L", "OR_95U", "BETA", "SE", "P", "Z", "CHISQ", "MLOG10P", "MAF"})


def _key_frame(frame: pl.DataFrame, study: int) -> pl.DataFrame:
    """View the normalized keys of a study, with a distinct key for incomplete rows."""
    import polars as pl

    dtypes = {col: pl.Int64 if col in ("CHR", "POS") else pl.String for col in _KEY_COLUMNS}
    keys = frame.select(
        (pl.col(col).cast(dtype) if col in frame.columns else pl.lit(None, dtype=dtype)).alias(col)
        for col, dtype in dtypes.items()
    ).with_columns(
        pl.when(~pl.col(col).is_in(_MISSING_ALLELES)).then(pl.col(col)).alias(col) for col in ("EA", "NEA")
    ).with_row_index("_ROW")
    ea, nea = pl.col("EA"), pl.col("NEA")
    first = pl.when(ea <= nea).then(ea).otherwise(nea)
    second = pl.when(ea <= nea).then(nea).otherwise(ea)
    key = pl.concat_str(pl.col("CHR"), pl.col("POS"), first, second, separator=":")
    return keys.with_columns(
        pl.lit(study, dtype=pl.Int64).alias("_STUDY"),
        key.fill_null(pl.format("?{}:{}", pl.lit(study), pl.col("_ROW"))).alias("_K"),
    )


def _swap_mask(match: pl.DataFrame) -> pl.Series:
    """Identify complete allele pairs in reverse order relative to the template."""
    import polars as pl

    return match.select(
        (
            (pl.col("EA") == pl.col("NEA_MOLD"))
            & (pl.col("NEA") == pl.col("EA_MOLD"))
            & (pl.col("EA") != pl.col("NEA"))
        ).fill_null(False)
    ).to_series()


def _align_study(frame: pl.DataFrame, swapped: pl.Series) -> pl.DataFrame:
    """Orient study statistics and STATUS to the template alleles selected for output."""
    import polars as pl

    if not swapped.any():
        return frame
    mutations = {
        "negate": lambda value: -value,
        "invert": lambda value: 1 / value,
        "complement": lambda value: 1 - value,
        "reverse": lambda value: value.cast(pl.String).str.replace_many(["+", "-"], ["-", "+"]),
        "unknown": lambda value: pl.lit(None),
        "swap": lambda value: value,
    }
    updates = [
        pl.when(swapped).then(mutations[op](pl.col(source or col))).otherwise(pl.col(col)).alias(col)
        for col, op, source in flip_plan(frame.columns)
        if col not in SHARED_COLUMNS
    ]
    if "STATUS" in frame.columns:
        code = pl.col("STATUS").fill_null(unchecked_status())
        allele = FIELDS["allele"].values
        kind = status_field_expr(code, "allele")
        new_kind = (
            pl.when(kind == allele["insertion"]).then(allele["deletion"])
            .when(kind == allele["deletion"]).then(allele["insertion"])
            .otherwise(kind)
        )
        code = update_status_field_expr(code, "allele", new_kind)
        code = update_status_field_expr(code, "align", "match")
        code = update_status_field_expr(code, "source", "ref_sumstats")
        code = update_status_field_expr(code, "strand", "unchecked")
        code = update_status_field_expr(code, "fixed", "swapped")
        updates.append(pl.when(swapped).then(code).otherwise(pl.col("STATUS")).alias("STATUS"))
    return frame.with_columns(updates)


def _to_study_pandas(frame: pl.DataFrame) -> pd.DataFrame:
    """Keep STATUS out of the conversion through nullable floating-point values."""
    status = status_columns(frame)
    ids = [col for col in ("SNPID", "rsID") if col in frame.columns]
    result = to_pandas(frame.drop(status + ids), split_blocks=True)
    if status:
        codes = to_pandas(frame.select(status), nullable_int=True, split_blocks=True)
        for col in status:
            result[col] = codes[col]
    for col in ids:
        result[col] = pd.array(frame[col].to_arrow(), dtype="string[pyarrow]")
    return _restore_dtypes(result)


def align_study_to_template(sumstats: pd.DataFrame, *, template: pd.DataFrame, log: Log) -> pd.DataFrame:
    """Orient matching rows to the first template row for each variant."""
    import polars as pl

    for label, frame in (("study", sumstats), ("template", template)):
        missing = [col for col in _MATCH_COLUMNS if col not in frame.columns]
        if missing:
            raise InputError(f"{label} lacks column(s) {', '.join(missing)}", hint_op="qc.basic_check")

    shared = [col for col in SHARED_COLUMNS if col in template.columns]
    mold = _key_frame(study_to_polars(template[shared]), 0).select("_K", "_ROW", *shared)
    mold = mold.unique(subset="_K", keep="first", maintain_order=True).rename(
        {"_ROW": "_TEMPLATE_ROW", **_TEMPLATE_ALLELES}
    )
    study = study_to_polars(sumstats)
    keys = _key_frame(study, 1)
    match = keys.select("_ROW", "_K", "EA", "NEA").join(mold, on="_K", how="inner")
    match = match.sort(["_TEMPLATE_ROW", "_ROW"])
    swapped = _swap_mask(match)
    aligned = _align_study(study[match["_ROW"]], swapped)
    alleles_and_ids = match.select(pl.col(_TEMPLATE_ALLELES.get(col, col)).alias(col) for col in shared)
    result = _to_study_pandas(
        alleles_and_ids.hstack([aligned[col] for col in aligned.columns if col not in SHARED_COLUMNS])
    )
    log.write(f" -Aligned {len(result):,} variants to the template, {swapped.sum():,} with swapped alleles")
    return result[[*shared, *(col for col in sumstats.columns if col not in SHARED_COLUMNS)]]


def _fill_study(frame: pl.DataFrame, missing: list[str], log: Log) -> pl.DataFrame:
    """Use the shared numeric derivations only for studies missing requested fields."""
    from gwaslab_agent.qc.fill import fill_data

    inputs = [c for c in frame.columns if c in _FILLABLE or c in ("EAF", "DOF", "P_MANTISSA", "P_EXPONENT")]
    if not inputs:
        return frame
    original = to_pandas(frame.select(inputs))
    filled = fill_data(original, cols=missing, log=log)
    removed = [c for c in inputs if c not in filled.columns]
    changed = [c for c in filled.columns if c not in original.columns or not filled[c].equals(original[c])]
    frame = frame.drop(removed)
    return frame.with_columns(to_polars(filled[changed]).get_columns()) if changed else frame


def merge_studies(
    frames: Sequence[pd.DataFrame],
    *,
    names: Sequence[str] | None = None,
    keep_all_variants: bool = True,
    log: Log,
) -> pd.DataFrame:
    """Merge N studies into one wide table: one row per variant, study columns suffixed ``_1``…``_N``.

    Variants are matched by CHR, POS and allele set (EA/NEA in either order), so variants at
    the same position with different alleles stay separate rows. The key set is built once
    from all studies: the union (``keep_all_variants``) or the variants present in every
    study. Each variant uses the current alleles of the first study that has it; rows in
    reverse order are flipped using the header-schema rules. Statistics a study lacks
    relative to the first study are filled where derivable (``qc.fill``). Rows with a missing
    CHR, POS, EA or NEA never match another study and are kept as their own variant.
    Each partition joins all studies in one Polars query.

Parameters
----------
frames : sequence of pd.DataFrame
    Summary statistics of each study (GWASLab columns); at least two.
names : sequence of str, optional
    Study names, for the log only.
keep_all_variants : bool
    Keep the union of variants (missing study columns are NA); otherwise the variants
    present in every study.
log : Log
    Logger.

Returns
-------
pd.DataFrame
    Wide table with SNPID, rsID (when any study has them), CHR, POS, EA, NEA and the
    suffixed study columns, sorted by CHR and POS.
"""
    import polars as pl

    from gwaslab_agent.harmonize.casting import _sort_pair_cols

    n = len(frames)
    if n < 2:
        raise UsageError(f"merging needs at least 2 studies, got {n}")
    names = list(names) if names is not None else [f"Study_{i + 1}" for i in range(n)]
    for i, df in enumerate(frames):
        missing = [c for c in ("CHR", "POS") if c not in df.columns]
        if missing:
            raise InputError(f"study {names[i]} lacks column(s) {', '.join(missing)}", hint_op="qc.basic_check")
    log.write(f" -Merging {n} studies ({'union' if keep_all_variants else 'intersection'} of variants)...")

    studies = [study_to_polars(df) for df in frames]
    ref_stats = [c for c in frames[0].columns if c in _FILLABLE]
    for i, (name, frame) in enumerate(zip(names, studies), 1):
        log.write(f" -Study {i} ({name}): {frame.height:,} variants")

    # Fill derived columns on a whole study so the existing derivation logic sees
    # the same data. Otherwise chromosome partitions bound the working join size.
    needs_fill = any(not set(ref_stats) <= set(frame.columns) for frame in studies[1:])
    partitions = [studies] if needs_fill else _study_partitions(studies)
    parts = []
    in_every_study = 0
    matches = [0] * n
    flips = [0] * n
    for partition in partitions:
        part, common, counts = _merge_frames(partition, ref_stats, keep_all_variants, log)
        parts.append(part)
        in_every_study += common
        for i, (matched, flipped) in enumerate(counts):
            matches[i] += matched
            flips[i] += flipped
    wide = parts[0] if len(parts) == 1 else pl.concat(parts, how="vertical_relaxed")
    log.write(f" -Variants in the merged table: {wide.height:,} (in all studies: {in_every_study:,})")
    for i, (matched, flipped) in enumerate(zip(matches, flips), 1):
        log.write(f" -Aligning study {i}: {matched:,} variants matched, {flipped:,} with swapped alleles")
    del parts, studies

    merged = _to_study_pandas(wide)
    for col in ("SNPID", "rsID"):
        if col in merged.columns and merged[col].isna().all() and (
            not merged.empty or all(col not in frame.columns for frame in frames)
        ):
            merged = merged.drop(columns=[col])
    with log.muted():
        merged = _sort_pair_cols(merged, log=log, suffixes=[f"_{i + 1}" for i in range(n)])
    log.write(f" -Merged {n} studies: {len(merged):,} variants, {merged.shape[1]} columns.")
    return merged


def _study_partitions(studies: list[pl.DataFrame]) -> Iterator[list[pl.DataFrame]]:
    """Yield chromosome slices for large merges in the same order as the output."""
    import polars as pl

    if max(frame.height for frame in studies) <= _MERGE_PARTITION_ROWS:
        yield studies
        return

    indices = []
    for frame in studies:
        groups = frame.select("CHR").with_row_index("_ROW").group_by("CHR").agg(pl.col("_ROW"))
        indices.append({chrom: groups["_ROW"][i] for i, chrom in enumerate(groups["CHR"])})
    chromosomes = sorted(set().union(*indices), key=lambda chrom: (chrom is None, chrom))
    for chrom in chromosomes:
        parts = []
        for frame, groups in zip(studies, indices):
            rows = groups.get(chrom)
            if rows is None:
                parts.append(frame.clear())
            elif len(rows) == rows[-1] - rows[0] + 1:
                parts.append(frame.slice(rows[0], len(rows)))
            else:
                parts.append(frame[rows])
        yield parts


def _merge_frames(
    studies: list[pl.DataFrame], ref_stats: list[str], keep_all_variants: bool, log: Log
) -> tuple[pl.DataFrame, int, list[tuple[int, int]]]:
    """Match and align one partition and return its wide table and counts."""
    import polars as pl

    keys = [_key_frame(frame, i) for i, frame in enumerate(studies)]
    ref = (
        pl.concat(keys, how="vertical")
        .group_by("_K", maintain_order=True)
        .agg(
            pl.col(*_KEY_COLUMNS).first(),
            pl.col("_STUDY").n_unique().alias("_N_STUDIES"),
        )
    )
    if not keep_all_variants:
        ref = ref.filter(pl.col("_N_STUDIES") == len(studies))
    ref = ref.sort(["CHR", "POS"], nulls_last=True, maintain_order=True).with_row_index("_KID")
    in_every_study = int((ref["_N_STUDIES"] == len(studies)).sum())

    mold = ref.select("_K", "_KID", "EA", "NEA").rename(_TEMPLATE_ALLELES)
    lf = ref.select("_KID", "SNPID", "rsID", "CHR", "POS", "EA", "NEA").lazy()
    counts = []
    for i, (frame, key) in enumerate(zip(studies, keys)):
        match = key.select("_ROW", "_K", "EA", "NEA").join(mold, on="_K", how="inner", maintain_order="left")
        sub = frame if keep_all_variants else frame[match["_ROW"]]
        swapped = _swap_mask(match)
        counts.append((len(sub), swapped.sum()))
        sub = _align_study(sub, swapped)
        missing = [c for c in ref_stats if c not in sub.columns] if i else []
        if missing:
            with log.muted():
                sub = _fill_study(sub, missing, log)
        own = [c for c in sub.columns if c not in SHARED_COLUMNS]
        if not own:  # a study of shared columns only (e.g. a bare template) adds nothing
            continue
        payload = sub.select(pl.col(c).alias(f"{c}_{i + 1}") for c in own).with_columns(match["_KID"])
        lf = lf.join(payload.lazy(), on="_KID", how="left", maintain_order="left_right")

    return lf.drop("_KID").collect(), in_every_study, counts


def _restore_dtypes(merged: pd.DataFrame) -> pd.DataFrame:
    """Canonical dtypes for shared and suffixed reserved columns after the polars join."""
    from gwaslab_agent.schema.headers import canonical_dtype, is_valid_dtype

    casts = {}
    for col in merged.columns:
        base = study_column(col)[0]
        preferred = canonical_dtype(base)
        if preferred is None:
            continue
        if not is_valid_dtype(base, merged[col].dtype) or (preferred == "Int64" and merged[col].dtype != "Int64"):
            casts[col] = preferred
    for col, dtype in casts.items():
        try:
            merged[col] = merged[col].astype(dtype)
        except (TypeError, ValueError):
            pass
    return merged


def study_column(col: str) -> tuple[str, int | None]:
    """Split a wide-table column into (base name, 1-based study index); index None if shared."""
    if col in SHARED_COLUMNS:
        return col, None
    m = _SUFFIX.match(col)
    if m is None:
        return col, None
    return m.group(1), int(m.group(2))


def n_studies(merged: pd.DataFrame) -> int:
    """Number of studies in a wide table (largest column suffix)."""
    indices = [i for c in merged.columns for _, i in [study_column(c)] if i is not None]
    return max(indices) if indices else 0


def split_study(merged: pd.DataFrame, study: int) -> pd.DataFrame:
    """The columns of one study (1-based) without suffix, rows where the study has any value.

Parameters
----------
merged : pd.DataFrame
    Wide table from ``merge_studies``.
study : int
    1-based study index.

Returns
-------
pd.DataFrame
    Shared columns plus the study's columns under their base names.
"""
    shared = [c for c in SHARED_COLUMNS if c in merged.columns]
    own = {c: base for c in merged.columns for base, i in [study_column(c)] if i == study}
    part = merged[shared + list(own)].rename(columns=own)
    if own:
        present = part[list(own.values())].notna().any(axis=1)
        part = part.loc[present.to_numpy()]
    return part.reset_index(drop=True)


def to_long(merged: pd.DataFrame, *, names: Sequence[str]) -> pd.DataFrame:
    """Stack the studies of a wide table into a long table with a ``STUDY`` column.

Parameters
----------
merged : pd.DataFrame
    Wide table from ``merge_studies``.
names : sequence of str
    Study names, in study order; the values of ``STUDY``.

Returns
-------
pd.DataFrame
    ``STUDY`` first, then the shared columns and the study columns without suffix; one row
    per variant and study that has it.
"""
    parts = []
    for i, name in enumerate(names):
        part = split_study(merged, i + 1)
        part.insert(0, "STUDY", name)
        parts.append(part)
    long = pd.concat(parts, ignore_index=True)
    for col in ("EA", "NEA"):
        if col in long.columns:
            long[col] = long[col].astype("category")
    return long


def select_variants(table: pd.DataFrame, variant_ids: Sequence[str]) -> pd.DataFrame:
    """Rows whose SNPID or rsID is in ``variant_ids``; ``chr:pos[:a:b]`` IDs also match by CHR and POS.

Parameters
----------
table : pd.DataFrame
    Table with SNPID (and optionally rsID, CHR, POS).
variant_ids : sequence of str
    Variant IDs (``rs123``, ``1:12345:A:G``, ``chr1:12345``).

Returns
-------
pd.DataFrame
    The matching rows.
"""
    ids = [str(v) for v in variant_ids]
    keep = np.zeros(len(table), dtype=bool)
    for col in ("SNPID", "rsID"):
        if col in table.columns:
            keep |= table[col].astype(object).isin(ids).to_numpy()
    if "CHR" in table.columns and "POS" in table.columns:
        chrpos = set()
        for v in ids:
            m = re.match(r"^(?:chr)?(\w+?)[:_-](\d+)(?:[:_-][ACGTN]+[:_-][ACGTN]+)?$", v, flags=re.IGNORECASE)
            if m is not None and m.group(1).isdigit():
                chrpos.add((int(m.group(1)), int(m.group(2))))
        if chrpos:
            pairs = list(zip(pd.to_numeric(table["CHR"], errors="coerce"), pd.to_numeric(table["POS"], errors="coerce")))
            keep |= np.array([(c, p) in chrpos for c, p in pairs], dtype=bool)
    return table.loc[keep].reset_index(drop=True)
