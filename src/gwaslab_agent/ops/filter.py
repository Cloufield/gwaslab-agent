"""L2 ops: row filters on one sumstats table (SQL value expressions, regions and BED files,
flanking windows, variant kinds, ID lists, sampling, search)."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Literal, Optional

import numpy as np
import pandas as pd

from gwaslab_agent.algorithm.allele.palindrome import is_palindromic_alleles
from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.frames import to_polars
from gwaslab_agent.common.log import Log
from gwaslab_agent.io.formats.bed import read_bed
from gwaslab_agent.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab_agent.schema.dtypes import categorical_safe_str, categorical_str_len
from gwaslab_agent.schema.chromosomes import chromosome_words, non_autosome_numbers
from gwaslab_agent.schema.region import parse_region

#: Extended MHC (xMHC) on chromosome 6, the same bounds for hg19 and hg38 (Horton et al. 2004).
HLA_REGION = "6:25000000-34000000"
VARIANT_KINDS = ("snp", "indel", "palindromic", "hla", "hapmap3")


# --------------------------------------------------------------------------- helpers


def chrom_as_number(chrom: pd.Series, species: Optional[str] = None) -> pd.Series:
    """Return chromosomes as nullable integers (``chr`` prefix dropped; human ``X``/``Y``/``MT`` -> 23/24/25).

    Parameters
    ----------
    chrom : pd.Series
        Chromosome column, numeric or text.
    species : str, optional
        Species whose chromosome names are mapped (``schema.chromosomes``); human by default.

    Returns
    -------
    pd.Series
        ``Int64`` series aligned with ``chrom``; unrecognised values are ``<NA>``.
    """
    # float NaN -> Int64 <NA> is not an error even when numpy errors are set to raise
    with np.errstate(invalid="ignore"):
        if pd.api.types.is_numeric_dtype(chrom):
            return pd.to_numeric(chrom, errors="coerce").astype("Int64")
        text = categorical_safe_str(chrom).str.strip().str.upper().str.replace(r"^CHR", "", regex=True)
        mapped = text.map(chromosome_words(species))
        numeric = pd.to_numeric(text, errors="coerce")
        return numeric.fillna(mapped).astype("Int64")


def pos_as_number(pos: pd.Series) -> pd.Series:
    """Return positions as nullable integers (non-numeric values become ``<NA>``, fractions are floored).

    Parameters
    ----------
    pos : pd.Series
        Position column.

    Returns
    -------
    pd.Series
        ``Int64`` series aligned with ``pos``.
    """
    with np.errstate(invalid="ignore"):
        return np.floor(pd.to_numeric(pos, errors="coerce")).astype("Int64")


def _region_mask(sumstats: pd.DataFrame, region: str, species: Optional[str] = None) -> np.ndarray:
    chrom, start, end = parse_region(region, species)
    chr_num = chrom_as_number(sumstats["CHR"], species)
    pos = pd.to_numeric(sumstats["POS"], errors="coerce")
    mask = (chr_num == chrom) & (pos >= start) & (pos <= end)
    return mask.fillna(False).to_numpy(dtype=bool)


def _bed_mask(sumstats: pd.DataFrame, bed: Path, *, log: Log) -> np.ndarray:
    """Membership of every variant in the intervals of a BED file (0-based, half-open)."""
    bed = Path(bed)
    if not bed.is_file():
        raise InputError(f"BED file not found: {bed}")
    log.write(f" -Loading BED file: {bed}")
    bed_df = read_bed(str(bed), log=log)
    mask = np.zeros(len(sumstats), dtype=bool)
    if len(bed_df) == 0:
        log.warning("BED file is empty.")
        return mask

    mapper = ChromosomeMapper(species="homo sapiens", log=log)
    mapper.detect_sumstats_format(sumstats["CHR"])
    mapper.detect_reference_format(str(bed))

    def _bed_chrom_to_number(value: object) -> object:
        if pd.isna(value):
            return pd.NA
        text = str(value).strip()
        number = mapper.reference_to_number(text, reference_file=str(bed))
        if pd.isna(number):
            tail = text[3:] if len(text) > 3 and text.lower().startswith("chr") else text
            number = mapper.sumstats_to_number(tail)
        try:
            return int(number)
        except (TypeError, ValueError):
            return pd.NA

    bed_chr = pd.to_numeric(bed_df["chrom"].map(_bed_chrom_to_number), errors="coerce")
    n_invalid = int(bed_chr.isna().sum())
    if n_invalid > 0:
        log.warning(f"{n_invalid} BED regions have unconvertible chromosome notation.")

    if pd.api.types.is_numeric_dtype(sumstats["CHR"]):
        sumstats_chr = pd.to_numeric(sumstats["CHR"], errors="coerce")
    else:
        sumstats_chr = pd.to_numeric(
            sumstats["CHR"].map(lambda x: mapper.sumstats_to_number(x) if pd.notna(x) else np.nan),
            errors="coerce",
        )
    positions = pd.to_numeric(sumstats["POS"], errors="coerce").to_numpy(dtype=float)
    chr_values = sumstats_chr.to_numpy(dtype=float)
    # BED [chromStart, chromEnd) 0-based == [chromStart + 1, chromEnd] 1-based.
    starts_all = pd.to_numeric(bed_df["chromStart"], errors="coerce").to_numpy(dtype=float) + 1
    ends_all = pd.to_numeric(bed_df["chromEnd"], errors="coerce").to_numpy(dtype=float)
    bed_chr_values = bed_chr.to_numpy(dtype=float)

    for chrom in np.unique(bed_chr_values[~np.isnan(bed_chr_values)]):
        on_chr = np.flatnonzero(chr_values == chrom)
        if on_chr.size == 0:
            continue
        sel = bed_chr_values == chrom
        order = np.argsort(starts_all[sel], kind="stable")
        starts = starts_all[sel][order]
        max_end = np.maximum.accumulate(ends_all[sel][order])
        pos = positions[on_chr]
        idx = np.searchsorted(starts, pos, side="right") - 1
        hit = idx >= 0
        hit[hit] = max_end[idx[hit]] >= pos[hit]
        mask[on_chr] = hit
    log.write(f" -Variants in BED regions: {int(mask.sum())}")
    return mask


_SCI = re.compile(r"(?<![\w.])(\d+)([eE][+-]?\d+)(?![\w.])")


def _normalize_numbers(expr: str) -> str:
    """Write ``5e-8`` as ``5.0e-8`` outside quoted strings (polars SQL rejects the former)."""
    parts = re.split(r"('(?:[^']|'')*'|\"[^\"]*\")", expr)
    return "".join(p if i % 2 else _SCI.sub(r"\1.0\2", p) for i, p in enumerate(parts))


def _sql_mask(sumstats: pd.DataFrame, expr: str) -> np.ndarray:
    """Evaluate a SQL ``WHERE`` expression on the columns it references."""
    import polars as pl
    words = set(re.findall(r'"([^"]+)"|([A-Za-z_][A-Za-z0-9_]*)', expr))
    names = {a or b for a, b in words}
    used = [c for c in sumstats.columns if c in names]
    status_cols = _status_columns(sumstats, names - set(used))
    if not used:
        used = list(sumstats.columns[:1])
    frame = to_polars(sumstats[used])
    if status_cols:
        frame = frame.with_columns(*(pl.Series(n, v, dtype=pl.String) for n, v in status_cols.items()))
    # categorical alleles and chromosomes compare and measure as strings in SQL
    frame = frame.with_columns(pl.col(pl.Categorical, pl.Enum).cast(pl.String))
    try:
        result = frame.select(pl.sql_expr(_normalize_numbers(expr)).alias("__keep")).to_series()
    except pl.exceptions.ColumnNotFoundError as exc:
        # only the referenced columns are passed to polars, so its own list of valid names is partial
        found = re.search(r'column "([^"]+)"', str(exc))
        name = found.group(1) if found else "?"
        raise InputError(f"filter expression {expr!r} names column {name!r}, which is not in the sumstats; "
                         f"columns: {', '.join(map(str, sumstats.columns))}") from exc
    except pl.exceptions.PolarsError as exc:
        raise InputError(f"invalid filter expression {expr!r}: {exc}") from exc
    if result.dtype != pl.Boolean:
        raise InputError(f"filter expression {expr!r} must evaluate to true or false, got {result.dtype}")
    if len(result) != len(sumstats):
        raise InputError(f"filter expression {expr!r} must be evaluated per row")
    return result.fill_null(False).to_numpy()


def _status_columns(sumstats: pd.DataFrame, names: set) -> dict:
    """``status_<field>`` values named in a SQL expression: the STATUS field as value names
    (bit fields: names joined by ``|``, ``none`` when no bit is set; NULL where STATUS is NA)."""
    from gwaslab_agent.schema import status

    wanted = sorted(n for n in names if n.startswith("status_") and n[7:] in status.FIELDS and n != "status_version")
    if not wanted:
        return {}
    if "STATUS" not in sumstats.columns:
        raise InputError(f"{', '.join(wanted)} need a STATUS column")
    return {n: status.get(sumstats["STATUS"], n[7:]).astype(object).where(sumstats["STATUS"].notna(), None).tolist()
            for n in wanted}


def _log_kept(log: Log, before: int, after: int) -> None:
    log.write(f" -Kept {after} of {before} variants.")
    log.log_variants_removed(before - after, reason="by filter")


def _id_columns(sumstats: pd.DataFrame) -> list[str]:
    cols = [c for c in ("rsID", "SNPID") if c in sumstats.columns]
    if not cols:
        raise InputError("sumstats needs a SNPID or rsID column to match variant ids", hint_op="qc.fix_id")
    return cols


# --------------------------------------------------------------------------- filters


def filter_value(sumstats: pd.DataFrame, *, expr: str, log: Log) -> pd.DataFrame:
    """Keep variants for which a SQL ``WHERE`` expression is true.

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics.
    expr : str
        SQL ``WHERE`` expression on reserved column names, evaluated by polars
        (``"P < 5e-8 AND CHR = 6"``, ``"EAF BETWEEN 0.01 AND 0.99"``). Exclude with
        ``"NOT (...)"``. Rows where the expression is NULL are dropped. ``status_<field>``
        reads a STATUS field as value names (``"status_align = 'match'"``; bit fields joined
        by ``|``: ``"status_fixed LIKE '%swapped%'"``; docs/StatusCode.md).
    log : Log
        Log to write to.

    Returns
    -------
    pd.DataFrame
        The rows that satisfy ``expr``.
    """
    log.write(f" -Expression: {expr}")
    out = sumstats.loc[_sql_mask(sumstats, expr)]
    _log_kept(log, len(sumstats), len(out))
    return out


def filter_status(
    sumstats: pd.DataFrame,
    *,
    preset: Optional[str | list] = None,
    fields: Optional[dict] = None,
    keep: bool = True,
    log: Log,
) -> pd.DataFrame:
    """Keep (or remove) variants whose STATUS matches a preset and field conditions.

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics with STATUS.
    preset : str or list of str, optional
        STATUS preset(s) that must all hold: ``coords_ok``, ``alleles_ok``, ``harmonised``,
        ``switched`` (docs/StatusCode.md); a string may join several with ``,``.
    fields : dict, optional
        ``field -> value`` conditions, all of which must hold; a value is a value name, a
        list of names, or names joined by ``|`` (``{"align": "match|flip"}``). For a bit
        field (``filled``, ``fixed``, ...) any of the named bits must be set.
    keep : bool
        Keep the matching variants (``True``) or remove them (``False``).
    log : Log
        Log to write to.

    Returns
    -------
    pd.DataFrame
        The kept rows.
    """
    from gwaslab_agent.schema import status

    if preset is None and not fields:
        raise UsageError("filter_status needs a preset or field conditions")
    if isinstance(preset, str):
        preset = preset.split(",")
    conditions = {k: v.split("|") if isinstance(v, str) and "|" in v else v for k, v in (fields or {}).items()}
    try:
        mask = status.is_(sumstats["STATUS"], preset=preset, **conditions).to_numpy()
    except ValueError as e:  # unknown preset, field or value name
        raise UsageError(str(e)) from None
    log.write(f" -STATUS {'matching' if keep else 'not matching'}: preset={preset}, fields={conditions}: "
              f"{int(mask.sum() if keep else (~mask).sum())}")
    out = sumstats.loc[mask if keep else ~mask]
    _log_kept(log, len(sumstats), len(out))
    return out


def filter_region(
    sumstats: pd.DataFrame,
    *,
    region: Optional[str] = None,
    bed: Optional[Path] = None,
    keep: bool = True,
    species: Optional[str] = None,
    log: Log,
) -> pd.DataFrame:
    """Keep (or remove) variants inside a region or the intervals of a BED file.

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics with CHR and POS.
    region : str, optional
        ``CHR:START-END``, 1-based and inclusive. Exactly one of ``region`` and ``bed``.
    bed : Path, optional
        BED file (0-based, half-open; ``.bed`` or ``.bed.gz``). Chromosome notation is mapped
        automatically.
    keep : bool
        Keep the variants inside; ``False`` removes them instead.
    species : str, optional
        Species whose chromosome names are read; human by default.
    log : Log
        Log to write to.

    Returns
    -------
    pd.DataFrame
        The filtered rows, in the input order.
    """
    if (region is None) == (bed is None):
        raise UsageError("filter_region takes exactly one of region and bed")
    if region is not None:
        log.write(f" -Region: {region}")
        mask = _region_mask(sumstats, region, species)
    else:
        mask = _bed_mask(sumstats, bed, log=log)
    out = sumstats.loc[mask if keep else ~mask]
    _log_kept(log, len(sumstats), len(out))
    return out


def filter_flanking(
    sumstats: pd.DataFrame,
    *,
    variant_ids: list[str],
    window_kb: int,
    log: Log,
) -> pd.DataFrame:
    """Keep variants within ``window_kb`` of any of the given variants.

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics with CHR, POS and SNPID or rsID.
    variant_ids : list of str
        Centre variants, matched against rsID and SNPID.
    window_kb : int
        Half window size in kb on each side of a centre variant (bounds included).
    log : Log
        Log to write to.

    Returns
    -------
    pd.DataFrame
        Variants in the union of the windows.

    Raises
    ------
    InputError
        When a variant id is not in the sumstats, or a centre variant has a missing CHR
        or POS. Chromosomes are compared as numbers (``chr`` prefix dropped, X/Y/MT ->
        23/24/25), so ``"1"``, ``"chr1"`` and ``1`` are the same chromosome.
    """
    if isinstance(variant_ids, str):
        variant_ids = [variant_ids]
    cols = _id_columns(sumstats)
    is_centre = np.zeros(len(sumstats), dtype=bool)
    found: set[str] = set()
    for col in cols:
        hit = sumstats[col].isin(variant_ids).to_numpy(dtype=bool)
        is_centre |= hit
        found.update(map(str, sumstats.loc[hit, col].tolist()))
    missing = [v for v in variant_ids if v not in found]
    if missing:
        raise InputError(f"variant id(s) not found in {'/'.join(cols)}: {', '.join(missing)}")
    log.write(f" -Centre variants: {', '.join(variant_ids)}; window: ±{window_kb} kb")
    chrom = chrom_as_number(sumstats["CHR"])
    pos = pd.to_numeric(sumstats["POS"], errors="coerce")
    unplaced = is_centre & (chrom.isna() | pos.isna()).to_numpy(dtype=bool)
    if unplaced.any():
        ids = sorted({str(v) for col in cols for v in sumstats.loc[unplaced, col].dropna().tolist()} & set(variant_ids))
        raise InputError(f"centre variant(s) without a valid CHR and POS: {', '.join(ids)}", hint_op="qc.fix_chr")
    window = int(window_kb) * 1000
    keep = pd.Series(False, index=sumstats.index)
    for c, p in zip(chrom[is_centre].tolist(), pos[is_centre].tolist()):
        in_window = (chrom == c) & (pos >= p - window) & (pos <= p + window)
        log.write(f" -Variants in {c}:{int(p) - window}-{int(p) + window}: {int(in_window.sum())}")
        keep |= in_window.fillna(False)
    out = sumstats.loc[keep.to_numpy(dtype=bool)]
    _log_kept(log, len(sumstats), len(out))
    return out


def variant_kind_mask(
    sumstats: pd.DataFrame,
    *,
    kind: Literal["snp", "indel", "palindromic", "hla", "hapmap3"],
    build: Optional[str] = None,
    log: Log,
) -> np.ndarray:
    """Return a boolean array marking the variants of one kind.

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics.
    kind : {"snp", "indel", "palindromic", "hla", "hapmap3"}
        ``snp``: both alleles one base; ``indel``: alleles of different length;
        ``palindromic``: A/T or C/G SNPs; ``hla``: extended MHC, chr6:25-34 Mb;
        ``hapmap3``: HapMap3 variants (by rsID, else CHR:POS of ``build``; alleles must match).
    build : str, optional
        Genome build (``"19"`` or ``"38"``); required for ``hapmap3``.
    log : Log
        Log to write to.

    Returns
    -------
    np.ndarray
        Boolean mask aligned with the rows of ``sumstats``.
    """
    if kind in ("snp", "indel", "palindromic"):
        missing = [c for c in ("EA", "NEA") if c not in sumstats.columns]
        if missing:
            raise InputError(f"filter_variants(kind={kind!r}) needs EA and NEA", hint_op="qc.fix_allele")
    if kind == "snp":
        mask = (categorical_str_len(sumstats["EA"]) == 1) & (categorical_str_len(sumstats["NEA"]) == 1)
        mask = mask.to_numpy(dtype=bool)
    elif kind == "indel":
        mask = (categorical_str_len(sumstats["EA"]) != categorical_str_len(sumstats["NEA"])).to_numpy(dtype=bool)
    elif kind == "palindromic":
        mask = np.asarray(
            is_palindromic_alleles(
                categorical_safe_str(sumstats["NEA"]).to_numpy(),
                categorical_safe_str(sumstats["EA"]).to_numpy(),
            ),
            dtype=bool,
        )
    elif kind == "hla":
        mask = _region_mask(sumstats, HLA_REGION)
    elif kind == "hapmap3":
        if build is None or str(build) not in ("19", "38"):
            raise UsageError("filter_variants(kind='hapmap3') needs build '19' or '38'", hint_op="qc.set_build")
        from gwaslab_agent.ops.hapmap3 import hapmap3_mask

        mask = hapmap3_mask(sumstats, build=str(build), log=log)
    else:
        raise UsageError(f"unknown variant kind {kind!r}; choose one of {', '.join(VARIANT_KINDS)}")
    log.write(f" -Variants of kind {kind}: {int(mask.sum())}")
    return mask


def filter_variants(
    sumstats: pd.DataFrame,
    *,
    kind: Literal["snp", "indel", "palindromic", "hla", "hapmap3"],
    keep: bool = True,
    build: Optional[str] = None,
    log: Log,
) -> pd.DataFrame:
    """Keep (or remove) SNPs, indels, palindromic SNPs, HLA variants or HapMap3 variants.

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics.
    kind : {"snp", "indel", "palindromic", "hla", "hapmap3"}
        Which variants (see ``variant_kind_mask``).
    keep : bool
        Keep the variants of this kind; ``False`` removes them instead.
    build : str, optional
        Genome build; required for ``hapmap3``.
    log : Log
        Log to write to.

    Returns
    -------
    pd.DataFrame
        The filtered rows.
    """
    mask = variant_kind_mask(sumstats, kind=kind, build=build, log=log)
    out = sumstats.loc[mask if keep else ~mask]
    _log_kept(log, len(sumstats), len(out))
    return out


def exclude_sexchr(sumstats: pd.DataFrame, *, species: Optional[str] = None, log: Log) -> pd.DataFrame:
    """Remove variants on the sex chromosomes and MT (human X, Y, MT = 23, 24, 25).

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics with CHR.
    species : str, optional
        Species whose sex-chromosome and MT numbers are used; human by default.
    log : Log
        Log to write to.

    Returns
    -------
    pd.DataFrame
        Autosomal variants.
    """
    on_sex = (chrom_as_number(sumstats["CHR"], species).isin(non_autosome_numbers(species))
              .fillna(False).to_numpy(dtype=bool))
    log.write(f" -Excluded {int(on_sex.sum())} variants on sex chromosomes and MT.")
    return sumstats.loc[~on_sex]


def _extract(sumstats: pd.DataFrame, extract: Optional[list[str]] = None, *, id_use: str = "SNPID",
             log: Log) -> pd.DataFrame:
    """Keep variants whose ``id_use`` value is in ``extract`` (used by ``save`` and the v4 CLI).

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics.
    extract : list of str, optional
        Variant ids to keep; ``None`` keeps everything.
    id_use : str
        ID column, ``SNPID`` or ``rsID``.
    log : Log
        Log to write to.

    Returns
    -------
    pd.DataFrame
        The selected rows.
    """
    if extract is None:
        return sumstats
    log.write(f" -Extracting {len(extract)} variants from sumstats...")
    out = sumstats.loc[sumstats[id_use].isin(extract)]
    log.write(f" -Extracted {len(out)} variants from sumstats...")
    return out


def _exclude(sumstats: pd.DataFrame, exclude: Optional[list[str]] = None, *, id_use: str = "SNPID",
             log: Log) -> pd.DataFrame:
    """Remove variants whose ``id_use`` value is in ``exclude`` (used by ``save`` and the v4 CLI).

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics.
    exclude : list of str, optional
        Variant ids to remove; ``None`` keeps everything.
    id_use : str
        ID column, ``SNPID`` or ``rsID``.
    log : Log
        Log to write to.

    Returns
    -------
    pd.DataFrame
        The remaining rows.
    """
    if exclude is None:
        return sumstats
    log.write(f" -Excluding {len(exclude)} variants from sumstats...")
    out = sumstats.loc[~sumstats[id_use].isin(exclude)]
    log.write(f" -Excluded {len(sumstats) - len(out)} variants from sumstats...")
    return out


def sample_variants(
    sumstats: pd.DataFrame,
    *,
    n: Optional[int] = None,
    frac: Optional[float] = None,
    seed: Optional[int] = None,
    log: Log,
) -> pd.DataFrame:
    """Draw a random sample of variants.

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics.
    n : int, optional
        Number of variants; default 1 when ``frac`` is not given.
    frac : float, optional
        Fraction of variants in [0, 1]; exclusive with ``n``.
    seed : int, optional
        Random seed; drawn when not given, then logged and kept in the step record.
    log : Log
        Log to write to.

    Returns
    -------
    pd.DataFrame
        The sampled rows (the seed is written to the log and to the step record).
    """
    if n is not None and frac is not None:
        raise UsageError("give n or frac, not both")
    if frac is not None:
        if not 0 <= frac <= 1:
            raise UsageError(f"frac must be in [0, 1], got {frac}")
        n = int(len(sumstats) * frac)
    elif n is None:
        n = 1
    if n < 0:
        raise UsageError(f"n must be at least 0, got {n}")
    if n > len(sumstats):
        raise UsageError(f"cannot sample {n} variants from {len(sumstats)}")
    if seed is None:
        from gwaslab_agent.common.registry import record_resolved

        seed = int(np.random.default_rng().integers(0, 2**32 - 1))
        record_resolved(seed=seed)  # the step record keeps it, so replay draws the same sample
    log.write(f" -Sampling {n} variants with seed {seed}")
    return sumstats.sample(n=n, random_state=seed)


_VARIANT_RE = re.compile(r"^(?:chr)?(\d+|[A-Z][A-Z0-9]*)[:_-](\d+)(?:[:_-]([ACGTN]+)[:_-]([ACGTN]+))?$", re.IGNORECASE)


def search_variants(sumstats: pd.DataFrame, *, variant_ids: list[str], species: Optional[str] = None,
                    log: Log) -> pd.DataFrame:
    """Find variants by rsID, SNPID, ``CHR:POS`` or ``CHR:POS:A1:A2`` (alleles in either order).

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics.
    variant_ids : list of str
        Identifiers to look up.
    species : str, optional
        Species whose chromosome names are read; human by default.
    log : Log
        Log to write to.

    Returns
    -------
    pd.DataFrame
        Matching rows.
    """
    if isinstance(variant_ids, str):
        variant_ids = [variant_ids]
    hit = np.zeros(len(sumstats), dtype=bool)
    for col in ("rsID", "SNPID"):
        if col in sumstats.columns:
            hit |= sumstats[col].isin(variant_ids).to_numpy(dtype=bool)
    if "CHR" in sumstats.columns and "POS" in sumstats.columns:
        chr_num = chrom_as_number(sumstats["CHR"], species)
        pos = pd.to_numeric(sumstats["POS"], errors="coerce")
        has_alleles = "EA" in sumstats.columns and "NEA" in sumstats.columns
        if has_alleles:
            ea = categorical_safe_str(sumstats["EA"])
            nea = categorical_safe_str(sumstats["NEA"])
        for variant in variant_ids:
            m = _VARIANT_RE.match(str(variant).strip())
            if m is None:
                continue
            c = m.group(1).upper()
            c = int(c) if c.isdigit() else chromosome_words(species).get(c)
            if c is None:
                continue
            sel = (chr_num == c) & (pos == int(m.group(2)))
            if m.group(3) is not None and has_alleles:
                a1, a2 = m.group(3).upper(), m.group(4).upper()
                sel &= ((ea == a1) & (nea == a2)) | ((ea == a2) & (nea == a1))
            hit |= sel.fillna(False).to_numpy(dtype=bool)
    out = sumstats.loc[hit]
    log.write(f" -Found {len(out)} variants.")
    return out


def _get_region_start_and_end(chrom: int | str, pos: int, *, window_kb: int) -> list[int | str]:
    """Return ``[chrom, start, end]`` of a window of ``window_kb`` on each side of ``pos``.

    Parameters
    ----------
    chrom : int or str
        Chromosome; converted to int when numeric.
    pos : int
        Centre position.
    window_kb : int
        Half window in kb.

    Returns
    -------
    list
        ``[chrom, start, end]`` with ``start >= 1``.
    """
    try:
        centre = int(float(pos))
    except (TypeError, ValueError) as exc:
        raise InputError(f"invalid position {pos!r}") from exc
    window = int(float(window_kb) * 1000)
    chrom_text = str(chrom)
    chrom_out: int | str = int(chrom_text) if chrom_text.isdigit() else chrom_text
    return [chrom_out, max(1, centre - window), centre + window]
