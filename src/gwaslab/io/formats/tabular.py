import gzip
from pathlib import Path
from typing import TYPE_CHECKING, Any, Dict, Mapping, Optional

import pandas as pd

if TYPE_CHECKING:
    from gwaslab.common.log import Log



def format_comment_leading_skip_count(meta_data: Optional[Mapping[str, Any]], path: str) -> int:
    """Number of leading file lines to skip for formatbook ``format_comment``.

    ``format_comment='#'`` skips only consecutive ``##`` meta lines (VCF header /
    PLINK comments), preserving the ``#CHROM`` column header row.
"""
    if not meta_data:
        return 0
    fc = meta_data.get("format_comment")
    if not isinstance(fc, str):
        return 0
    if fc == "#":
        return _count_leading_lines_with_prefix(path, "##")
    if len(fc) > 1:
        return _count_leading_lines_with_prefix(path, fc)
    return 0


def _merge_skiprows_into_readargs(readargs: Dict[str, Any], new_rows: list) -> None:
    existing = readargs.get("skiprows")
    skip = set(new_rows)
    if existing is not None:
        if isinstance(existing, int):
            skip.update(range(existing))
        else:
            skip.update(existing)
    readargs["skiprows"] = sorted(skip)


def apply_format_comment_readargs(
    meta_data: Optional[Mapping[str, Any]],
    readargs: Dict[str, Any],
    path: Optional[str] = None,
    user_kwargs: Optional[Mapping[str, Any]] = None,
) -> None:
    """Apply formatbook ``format_comment`` to pandas read kwargs.

    ``format_comment='#'`` must not become ``comment='#'`` (that drops ``#CHROM``).
"""
    user_kwargs = user_kwargs or {}
    if not meta_data:
        return
    fc = meta_data.get("format_comment")
    if fc is None or not isinstance(fc, str):
        return

    if fc == "#":
        readargs.pop("comment", None)
        return

    if len(fc) > 1 and path and "skiprows" not in user_kwargs:
        skip_n = _count_leading_lines_with_prefix(path, fc)
        if skip_n:
            _merge_skiprows_into_readargs(readargs, list(range(skip_n)))
    elif len(fc) == 1 and "comment" not in user_kwargs:
        readargs["comment"] = fc


def build_path_skiprows(inpath: str, meta_data: Optional[Mapping[str, Any]]) -> Optional[list]:
    """Leading skip row indices from ``format_comment`` (excludes vcf.gz handling).
"""
    n = format_comment_leading_skip_count(meta_data, inpath) if inpath else 0
    return list(range(n)) if n else None


def _count_leading_lines_with_prefix(path: str, prefix: str) -> int:
    """Count initial lines starting with ``prefix`` (e.g. skip VCF/PLINK2 ``##`` meta).
"""
    n = 0
    if path.endswith(".gz"):
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
            for line in f:
                if line.startswith(prefix):
                    n += 1
                else:
                    break
    else:
        with open(path, encoding="utf-8", errors="replace") as f:
            for line in f:
                if line.startswith(prefix):
                    n += 1
                else:
                    break
    return n


def _multiline_header_skiprows(
    meta_data: Mapping[str, Any],
    load_kwargs_dict: Dict[str, Any],
    user_kwargs: Mapping[str, Any],
) -> None:
    """Skip trailing header rows after the column-name row (formatbook ``format_header_lines``).

    Line 0 of the file (after any leading ``skiprows``) is the column header; lines
    ``lead + 1`` … ``lead + format_header_lines - 1`` are additional header lines to skip.
"""
    if "skiprows" in user_kwargs:
        return
    raw_nl = meta_data.get("format_header_lines", 1)
    try:
        n_header_lines = int(raw_nl)
    except (TypeError, ValueError):
        return
    if n_header_lines <= 1:
        return
    if "format_header" not in meta_data:
        return
    fh = meta_data["format_header"]
    if fh is None or fh is False:
        return

    def _header_row_index(skiprows_val: Any) -> Optional[int]:
        if skiprows_val is None:
            return 0
        if isinstance(skiprows_val, int):
            return skiprows_val
        if isinstance(skiprows_val, list):
            if not skiprows_val:
                return 0
            if skiprows_val == list(range(len(skiprows_val))):
                return len(skiprows_val)
        return None

    existing = load_kwargs_dict.get("skiprows")
    lead = _header_row_index(existing)
    if lead is None:
        return
    extra = list(range(lead + 1, lead + n_header_lines))
    if not extra:
        return
    if existing is None:
        load_kwargs_dict["skiprows"] = extra
    elif isinstance(existing, int):
        load_kwargs_dict["skiprows"] = list(range(existing)) + extra
    else:
        load_kwargs_dict["skiprows"] = list(existing) + extra


def write_table(table: pd.DataFrame, out: Optional[Path | str], *, log: Optional["Log"] = None,
                verbose: bool = True) -> Optional[Path]:
    """Write a result table; the format follows the extension of ``out``.

    The one writer for op and pipeline result tables (ARCHITECTURE.md §3 Ownership).

    Parameters
    ----------
    table : pandas.DataFrame
        Table to write.
    out : Path or str, optional
        ``.parquet`` writes Parquet; anything else (``.tsv``, ``.tsv.gz``, ``.txt``) writes
        tab-separated text, compressed when the name ends in ``.gz``. Nothing is written when ``None``.
    log : Log, optional
        When given, the written row count is logged.
    verbose : bool
        Write progress to ``log``.

    Returns
    -------
    Path or None
        The written path.
    """
    if out is None:
        return None
    path = Path(out)
    if path.parent != Path(""):
        path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".parquet":
        table.to_parquet(path, index=False)
    else:
        table.to_csv(path, sep="\t", index=False)
    if log is not None:
        log.write(f" -Wrote {len(table)} rows to {path}", verbose=verbose)
    return path


def read_table(path: Path | str) -> pd.DataFrame:
    """Read a table written by :func:`write_table` (Parquet by extension, else tab-separated)."""
    path = Path(path)
    if path.suffix == ".parquet":
        return pd.read_parquet(path)
    return pd.read_csv(path, sep="\t")
