from os import PathLike
from typing import Any, Dict, Mapping, Optional

import pandas as pd

from gwaslab_agent.io.files import stage_output
from gwaslab_agent.io.formats.compress import open_text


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
    from itertools import takewhile

    with open_text(path, errors="replace") as stream:
        return sum(1 for _ in takewhile(lambda line: line.startswith(prefix), stream))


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


def read_delimited(path, **options):
    """Read delimited text, including a chunk iterator when requested."""
    options.setdefault("sep", "\t")
    if options.get("compression", "infer") == "infer" and str(path).lower().endswith((".bgz", ".bgzf")):
        options["compression"] = "gzip"
    return pd.read_csv(path, **options)


def write_delimited(table: pd.DataFrame, path=None, **options):
    """Write a delimited table with the caller's formatting and compression options."""
    options.setdefault("sep", "\t")
    if not isinstance(path, (str, PathLike)) or options.get("mode", "w") != "w":
        return table.to_csv(path, **options)
    with stage_output(path) as staged:
        return table.to_csv(staged, **options)


def read_polars_delimited(path, **options):
    """Decode delimited text directly as a Polars frame."""
    import polars as pl

    return pl.read_csv(path, **options)


def read_json_frame(path, **options):
    """Decode a JSON-encoded table with pandas' orientation options."""
    return pd.read_json(path, **options)


def write_json_frame(table, path, **options):
    """Atomically write a JSON-encoded table."""
    with stage_output(path) as staged:
        table.to_json(staged, **options)
