"""L2 ops: N-way merge of studies into one wide table, and its long form (ARCHITECTURE.md §3).

The wide table has one row per variant and the shared columns ``SNPID``, ``rsID``, ``CHR``,
``POS``, ``EA``, ``NEA``; every other column of study ``i`` (1-based) carries the suffix
``_i`` (``BETA_1``, ``STATUS_2``, ...). Alleles are those of the first study that has the
variant; the statistics of the other studies are aligned to them.
"""

from __future__ import annotations

import re
from typing import TYPE_CHECKING, List, Optional, Sequence

import numpy as np
import pandas as pd

from gwaslab.common.errors import InputError, UsageError
from gwaslab.common.log import Log
from gwaslab.schema.headers import shared_columns
from gwaslab.schema.status import SHADOW, unchecked_status

if TYPE_CHECKING:
    import polars as pl

#: Columns shared by all studies of a wide table (not suffixed).
#: Columns that appear once in the wide table (groups marked shared in ``schema/headers``).
SHARED_COLUMNS = shared_columns()

_SUFFIX = re.compile(r"^(.+)_(\d+)$")
_MISSING_ALLELES = frozenset({"", "nan", "NaN", "<NA>", "None", "NA"})


def _alleles(df: pd.DataFrame, col: str) -> pd.Series:
    """Allele column as plain strings with None for missing (categorical-safe)."""
    if col not in df.columns:
        return pd.Series([None] * len(df), index=df.index, dtype=object)
    values = df[col]
    if isinstance(values.dtype, pd.CategoricalDtype):
        # each category once, then by code (-1 = missing): no per-row Python work
        cats = np.array([None if str(c) in _MISSING_ALLELES else str(c) for c in values.cat.categories] + [None],
                        dtype=object)
        codes = values.cat.codes.to_numpy()
        return pd.Series(cats[np.where(codes < 0, len(cats) - 1, codes)], index=df.index, dtype=object)
    text = values.astype("string")
    missing = (text.isna() | text.isin(_MISSING_ALLELES)).to_numpy()
    out = text.astype(object).to_numpy(copy=True)
    out[missing] = None
    return pd.Series(out, index=df.index, dtype=object)


def _int_or_na(values: pd.Series) -> np.ndarray:
    """Integer values as Int64; non-numeric and non-integral values become NA."""
    if pd.api.types.is_integer_dtype(values.dtype):  # already integers (CHR, POS, STATUS)
        return values.astype("Int64").to_numpy()
    num = pd.to_numeric(values, errors="coerce").astype(float)
    num = num.where(num == np.floor(num))
    return num.astype("Int64").to_numpy()


def _id_strings(df: pd.DataFrame, col: str):
    """An ID column for polars: arrow strings as they are (no per-row Python objects)."""
    if col not in df.columns:
        return None
    values = df[col]
    if isinstance(values.dtype, pd.StringDtype):
        return values.to_numpy() if values.dtype.storage == "python" else values.array
    return values.astype(object).where(values.notna(), None).to_numpy()


def _key_frame(df: pd.DataFrame, study: int) -> "pl.DataFrame":
    """CHR/POS/allele-set key of every row of one study, as polars."""
    import polars as pl

    from gwaslab.common.frames import to_polars

    keys = pd.DataFrame({
        "CHR": _int_or_na(df["CHR"]),
        "POS": _int_or_na(df["POS"]),
        "EA": _alleles(df, "EA").to_numpy(),
        "NEA": _alleles(df, "NEA").to_numpy(),
        "SNPID": _id_strings(df, "SNPID"),
        "rsID": _id_strings(df, "rsID"),
        "STATUS": (_int_or_na(df["STATUS"])
                   if "STATUS" in df.columns else pd.array([pd.NA] * len(df), dtype="Int64")),
    })
    pk = to_polars(keys).with_columns(
        pl.col("CHR").cast(pl.Int64), pl.col("POS").cast(pl.Int64),
        pl.col("EA").cast(pl.Utf8), pl.col("NEA").cast(pl.Utf8),
        pl.col("SNPID").cast(pl.Utf8), pl.col("rsID").cast(pl.Utf8), pl.col("STATUS").cast(pl.Int64),
        pl.lit(study, dtype=pl.Int64).alias("_STUDY"),
        pl.int_range(pl.len(), dtype=pl.Int64).alias("_ROW"),
    )
    ea, nea = pl.col("EA"), pl.col("NEA")
    matchable = (ea.is_not_null() & nea.is_not_null() & pl.col("CHR").is_not_null()
                 & pl.col("POS").is_not_null())
    allele_set = pl.when(ea <= nea).then(pl.concat_str([ea, nea], separator=":")) \
        .otherwise(pl.concat_str([nea, ea], separator=":"))
    key = pl.when(matchable).then(
        pl.concat_str([pl.col("CHR").cast(pl.Utf8), pl.col("POS").cast(pl.Utf8), allele_set], separator=":")
    ).otherwise(pl.format("?{}:{}", pl.col("_STUDY"), pl.col("_ROW")))
    return pk.with_columns(key.alias("_K"))


def _study_columns(df: pd.DataFrame) -> List[str]:
    """Columns of a study that become suffixed in the wide table."""
    return [c for c in df.columns if c not in SHARED_COLUMNS]


def _align_study(sub: pd.DataFrame, *, ref_cols: Sequence[str], fill_cols: Sequence[str], log: Log) -> pd.DataFrame:
    """Align the alleles of one study to the reference alleles of its keys (``*_MOLD``)."""
    from gwaslab.harmonize.casting import _align_with_mold, _fill_missing_columns
    from gwaslab.qc.flip import flip_allele_stats

    is_ref = sub["_IS_REF"].to_numpy()
    parts = [sub.loc[is_ref]]
    other = sub.loc[~is_ref]
    if len(other) > 0:
        other = other.assign(
            EA=_alleles(other, "EA"), NEA=_alleles(other, "NEA"),
            STATUS_MOLD=other["STATUS_MOLD"].fillna(unchecked_status()).astype("Int64"),
        )
        other = _align_with_mold(other, log=log, suffixes=("_MOLD", ""), keep_all_variants=True)
        other = flip_allele_stats(other, log=log)
        parts.append(other)
    sub = pd.concat(parts).sort_values("_ROW", kind="stable") if len(parts) > 1 else parts[0]
    missing = [c for c in ref_cols if c not in sub.columns and c in fill_cols]
    if missing:
        sub = _fill_missing_columns(sub, missing, log=log)
    return sub


def merge_studies(
    frames: Sequence[pd.DataFrame],
    *,
    names: Optional[Sequence[str]] = None,
    keep_all_variants: bool = True,
    log: Log,
) -> pd.DataFrame:
    """Merge N studies into one wide table: one row per variant, study columns suffixed ``_1``…``_N``.

    Variants are matched by CHR, POS and allele set (EA/NEA in either order), so variants at
    the same position with different alleles stay separate rows. The key set is built once
    from all studies: the union (``keep_all_variants``) or the variants present in every
    study. The alleles of a variant are those of the first study that has it; every other
    study is aligned to them with ``harmonize.casting`` (STATUS copy for perfect matches,
    allele flip and ``flip_allele_stats`` for swapped alleles). Statistics a study lacks
    relative to the first study are filled where derivable (``qc.fill``). Rows with a missing
    CHR, POS, EA or NEA never match another study and are kept as their own variant.
    The final join is one polars query over all studies.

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

    from gwaslab.common.frames import to_pandas, to_polars
    from gwaslab.harmonize.casting import _sort_pair_cols

    n = len(frames)
    if n < 2:
        raise UsageError(f"merging needs at least 2 studies, got {n}")
    names = list(names) if names is not None else [f"Study_{i + 1}" for i in range(n)]
    for i, df in enumerate(frames):
        missing = [c for c in ("CHR", "POS") if c not in df.columns]
        if missing:
            raise InputError(f"study {names[i]} lacks column(s) {', '.join(missing)}", hint_op="qc.basic_check")
    log.write(f" -Merging {n} studies ({'union' if keep_all_variants else 'intersection'} of variants)...")

    # 1. variant keys of all studies, reference alleles from the first study with the key
    keys = [_key_frame(df, i) for i, df in enumerate(frames)]
    ref = (
        pl.concat(keys, how="vertical")
        .group_by("_K", maintain_order=True)
        .agg(
            pl.col("CHR", "POS", "EA", "NEA", "SNPID", "rsID", "STATUS").first(),
            pl.col("_STUDY").first().alias("_REF_STUDY"),
            pl.col("_STUDY").n_unique().alias("_N_STUDIES"),
        )
    )
    for i, k in enumerate(keys):
        log.write(f" -Study {i + 1} ({names[i]}): {k.height:,} variants")
    if not keep_all_variants:
        ref = ref.filter(pl.col("_N_STUDIES") == n)
    ref = ref.sort(["CHR", "POS"], nulls_last=True, maintain_order=True).with_row_index("_KID")
    log.write(f" -Variants in the merged table: {ref.height:,} "
              f"(in all studies: {int((ref['_N_STUDIES'] == n).sum()):,})")

    # 2. align every study to the reference alleles
    # statistics of the first study that fill_data can derive for the others
    fill_cols = {"OR", "OR_95L", "OR_95U", "BETA", "SE", "P", "Z", "CHISQ", "MLOG10P", "MAF"}
    ref_stats = [c for c in frames[0].columns if c in fill_cols]
    joined = ref.select("_K", "_KID", "EA", "NEA", "STATUS", "_REF_STUDY").rename(
        {"EA": "EA_MOLD", "NEA": "NEA_MOLD", "STATUS": "STATUS_MOLD"})
    aligned: List[pl.LazyFrame] = []
    for i, (df, k) in enumerate(zip(frames, keys)):
        match = k.select("_ROW", "_K").join(joined, on="_K", how="inner").sort("_ROW", maintain_order=True)
        rows = match["_ROW"].to_numpy()
        sub = df.iloc[rows].reset_index(drop=True)
        added_status = "STATUS" not in sub.columns
        sub = sub.assign(
            _ROW=rows,
            _KID=match["_KID"].to_numpy(),
            _IS_REF=(match["_REF_STUDY"].to_numpy() == i),
            EA_MOLD=match["EA_MOLD"].to_numpy(),
            NEA_MOLD=match["NEA_MOLD"].to_numpy(),
            STATUS_MOLD=match["STATUS_MOLD"].to_pandas().astype("Int64").array,
        )
        if added_status:
            sub["STATUS"] = pd.array([unchecked_status()] * len(sub), dtype="Int64")
        n_flip = int(((~sub["_IS_REF"]) & (_alleles(sub, "EA") != sub["EA_MOLD"])).sum())
        log.write(f" -Aligning study {i + 1}: {len(sub):,} variants matched, {n_flip:,} with swapped alleles")
        with log.muted():
            sub = _align_study(sub, ref_cols=ref_stats if i > 0 else [], fill_cols=fill_cols, log=log)
        drop = [c for c in SHARED_COLUMNS if c in sub.columns]
        drop += ["_ROW", "_IS_REF", "EA_MOLD", "NEA_MOLD", "STATUS_MOLD"]
        drop += ["STATUS"] * added_status + [SHADOW] * (SHADOW in sub.columns)
        sub = sub.drop(columns=drop)
        sub = sub.rename(columns={c: f"{c}_{i + 1}" for c in sub.columns if c != "_KID"})
        sub = sub.astype({c: object for c in sub.columns if isinstance(sub[c].dtype, pd.CategoricalDtype)})
        aligned.append(to_polars(sub).lazy())

    # 3. one join of all studies on the variant key
    lf = ref.select("_KID", "SNPID", "rsID", "CHR", "POS", "EA", "NEA").lazy()
    for part in aligned:
        lf = lf.join(part, on="_KID", how="left")
    merged = to_pandas(lf.sort("_KID", maintain_order=True).drop("_KID"))
    merged = _restore_dtypes(merged)
    for col in ("SNPID", "rsID"):
        if col in merged.columns and merged[col].isna().all():
            merged = merged.drop(columns=[col])
    with log.muted():
        merged = _sort_pair_cols(merged, log=log, suffixes=[f"_{i + 1}" for i in range(n)])
    log.write(f" -Merged {n} studies: {len(merged):,} variants, {merged.shape[1]} columns.")
    return merged


def _restore_dtypes(merged: pd.DataFrame) -> pd.DataFrame:
    """Canonical dtypes for shared and suffixed reserved columns after the polars join."""
    from gwaslab.schema.headers import canonical_dtype, is_valid_dtype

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


def study_column(col: str) -> tuple[str, Optional[int]]:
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
