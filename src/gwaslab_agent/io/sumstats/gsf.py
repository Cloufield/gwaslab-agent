"""GWASLab Standard Format (GSF) - Efficient storage format for GWAS sumstats.
GSF uses Parquet format internally for optimal compression and performance.
"""

import pandas as pd
import pyarrow as pa
import pyarrow.dataset as ds
import pyarrow.compute as pc
import json
import operator
import os
from functools import reduce
from pathlib import Path
from typing import Optional, Dict, List, Tuple, Union

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.io.files import stage_output
from gwaslab_agent.io.formats.parquet import open_parquet, write_parquet
from gwaslab_agent.schema.headers import canonical_dtype, is_valid_dtype


def _optimize_dtypes_for_parquet(sumstats: pd.DataFrame) -> pd.DataFrame:
    """Store categoricals and string-typed reserved columns as strings; keep everything else.

    Column order and numeric dtypes (e.g. float32 statistics) are kept, so a GSF
    round-trip returns the same table (``_restore_canonical_dtypes`` rebuilds categoricals).
"""
    sumstats = sumstats.copy(deep=False)  # new frame object; CoW copies only the columns cast below
    for col in sumstats.columns:
        dtype = sumstats[col].dtype.name
        target = canonical_dtype(col) or ""
        if dtype == "category" or (target in ("string", "string[pyarrow]") and dtype not in ("string", "object")):
            sumstats[col] = sumstats[col].astype("string")
    return sumstats


def _json_default(value):
    """numpy scalars and paths in meta (e.g. ``min_minor_allele_freq``) become plain JSON values."""
    item = getattr(value, "item", None)
    if callable(item):
        return item()
    return str(value)


def _prepare_metadata(meta: Optional[Dict] = None) -> Dict[str, str]:
    """Prepare metadata for GSF file metadata.
"""
    parquet_meta = {
        "gwaslab_format": "gsf",
        "gwaslab_version": GSF_FORMAT_VERSION,
    }
    
    if meta is not None:
        if "gwaslab" in meta:
            gwaslab_meta = meta["gwaslab"]
            parquet_meta["gwaslab_study_name"] = str(gwaslab_meta.get("study_name", "Unknown"))
            parquet_meta["gwaslab_genome_build"] = str(gwaslab_meta.get("genome_build", "Unknown"))
            parquet_meta["gwaslab_species"] = str(gwaslab_meta.get("species", "Unknown"))
        
        try:
            parquet_meta["gwaslab_full_meta"] = json.dumps(meta, default=_json_default)
        except (TypeError, ValueError):
            parquet_meta["gwaslab_full_meta"] = json.dumps({"error": "metadata_not_serializable"})
    
    return parquet_meta


def write_gsf(
    sumstats: pd.DataFrame,
    *,
    path: Union[str, Path],
    meta: Optional[Dict] = None,
    partition_cols: Optional[List[str]] = None,
    compression: str = "zstd",
    log: Log
) -> str:
    """Save sumstats to GSF (GWASLab Standard Format) file.
    
Parameters
----------
sumstats : pd.DataFrame
    Summary statistics to write.
path : str or Path
    Output path (.gsf file or directory for partitioned)
meta : dict, optional
    GWASLab metadata dictionary
partition_cols : list of str, optional
    Columns to partition by (e.g., ["CHR"])
compression : str, default "zstd"
    Compression codec: "snappy", "gzip", "brotli", "zstd", "lz4"
log : Log
    Log object
Examples
--------
    >>> write_gsf(df, path="sumstats.gsf", log=Log())
    >>> write_gsf(df, path="sumstats_partitioned", partition_cols=["CHR"], log=Log())
        
Returns
-------
str
    Path to written file
"""
    path = Path(path)
    if partition_cols and path.suffix == ".gsf":
        path = path.with_suffix("")
    elif not partition_cols and path.suffix != ".gsf":
        path = path.with_suffix(".gsf")
    output_path = str(path)
    log.write(f" -[Save results] Writing {output_path}")
    log.write("Writing GSF format (Parquet-based)...")
    log.write(f"  -Input variants: {len(sumstats):,}")
    log.write(f"  -Input columns: {len(sumstats.columns)}")
    
    # Check for empty DataFrame
    if sumstats.empty:
        log.write("Warning: DataFrame is empty")
    
    log.write("  -Optimizing data types for Parquet...")
    sumstats = _optimize_dtypes_for_parquet(sumstats)
    log.write(f"  -Compression: {compression}")
    
    parquet_meta = _prepare_metadata(meta)
    if log.shows_info and meta:
        if "gwaslab" in meta:
            gwaslab_meta = meta.get("gwaslab", {})
            if "genome_build" in gwaslab_meta:
                log.write(f"  -Genome build: {gwaslab_meta['genome_build']}")
            if "study_name" in gwaslab_meta:
                log.write(f"  -Study: {gwaslab_meta['study_name']}")
        log.write("  -Metadata will be embedded in Parquet file")
    
    table = pa.Table.from_pandas(sumstats, preserve_index=False)
    
    metadata = {key.encode(): str(value).encode() for key, value in (parquet_meta or {}).items()}

    if partition_cols:
        log.write(f"  -Partitioning by: {', '.join(partition_cols)}")
    with stage_output(output_path, directory=bool(partition_cols)) as staged:
        write_parquet(table, staged, metadata=metadata, partition_cols=partition_cols,
                      compression=compression, write_statistics=True)

    if log.shows_info:
        # Calculate file size (handle both files and directories)
        if os.path.isdir(output_path):
            # For partitioned datasets, calculate total size
            parquet_files = []
            for dirpath, dirnames, filenames in os.walk(output_path):
                for filename in filenames:
                    if filename.endswith('.parquet'):
                        parquet_files.append(os.path.join(dirpath, filename))
            total_size = sum(os.path.getsize(f) for f in parquet_files) / (1024 * 1024)
            log.write(f"  -Partitioned dataset written: {len(parquet_files)} Parquet file(s)")
            log.write(f"Successfully wrote GSF partitioned dataset ({total_size:.2f} MB total)")
        else:
            file_size = os.path.getsize(output_path) / (1024 * 1024)
            log.write(f"Successfully wrote GSF file ({file_size:.2f} MB)")
    
    log.write(f" -[Save results] Saved {output_path}")
    return output_path


_COMPARISONS = {"==": operator.eq, "!=": operator.ne, "<": operator.lt,
                "<=": operator.le, ">": operator.gt, ">=": operator.ge}


def _split_filter(filter_str: str) -> List[List[str]]:
    """Split a filter string on top-level ``|`` into groups of ``&``-joined conditions.

    ``&`` binds tighter than ``|``, as in pandas ``query``: ``"A | B & C"`` is ``A | (B & C)``.
    Separators inside ``[...]`` (the list of ``in``) are kept.
"""
    groups: List[List[str]] = [[]]
    current = ""
    bracket_depth = 0
    for i, char in enumerate(filter_str):
        if char == "[":
            bracket_depth += 1
        elif char == "]":
            bracket_depth -= 1
        if bracket_depth == 0 and char in "&|" and (i == 0 or filter_str[i - 1] != char):
            if current.strip():
                groups[-1].append(current.strip())
            current = ""
            if char == "|":
                groups.append([])
            continue
        current += char
    if current.strip():
        groups[-1].append(current.strip())
    return [group for group in groups if group]


def _parse_number(value_str: str):
    """``(value, True)`` for an int or float literal, ``(value_str, False)`` otherwise."""
    try:
        if "e" in value_str.lower() or "." in value_str:
            return float(value_str), True
        return int(value_str), True
    except ValueError:
        return value_str, False


def _is_string_field(schema, col: str) -> bool:
    if schema is None or col not in schema.names:
        return False
    field_type = schema.field(col).type
    return pa.types.is_string(field_type) or pa.types.is_large_string(field_type)


def _parse_condition(condition: str, schema) -> Tuple[Optional[object], Dict[str, object]]:
    """One condition as ``(expression, casts)``; casts name string columns compared to numbers.

    With casts the expression is not used: the whole filter is applied after casting.
"""
    import re

    in_match = re.match(r'(\w+)\s+in\s+\[(.*?)\]', condition)
    if in_match:
        col = in_match.group(1)
        values = [v.strip().strip('"\'') for v in in_match.group(2).split(',') if v.strip()]
        parsed = [_parse_number(v) for v in values]
        if parsed and all(ok for _, ok in parsed):
            values = [v for v, _ in parsed]
            if _is_string_field(schema, col):
                integer = all(isinstance(v, int) or v.is_integer() for v in values)
                return None, {col: pa.int64() if integer else pa.float64()}
        return ds.field(col).isin(values), {}

    compare_match = re.match(r'(\w+)\s*(==|!=|<=|>=|<|>)\s*(.+)', condition)
    if not compare_match:
        raise ValueError(f"Could not parse filter condition: {condition}")
    col, op_str = compare_match.group(1), compare_match.group(2)
    value, is_numeric = _parse_number(compare_match.group(3).strip().strip('"\''))
    if is_numeric and _is_string_field(schema, col):
        return None, {col: pa.int64() if isinstance(value, int) else pa.float64()}
    return _COMPARISONS[op_str](ds.field(col), value), {}


def _parse_filter_string(filter_str: str, schema: pa.Schema = None):
    """Parse filter string to PyArrow Expression.

    Supports operators: ==, !=, <, <=, >, >=, in
    Supports logical operators: & (AND), | (OR); ``&`` binds tighter than ``|``.

Examples
        "P < 5e-8"
        "CHR == 1"
        "P < 5e-8 & CHR == 1"
        "CHR in [1, 2, 3]"
        "P < 5e-8 | P > 0.99"

Returns
-------
tuple
    ``(expression, False, {}, None)``, or ``(None, True, casts, filter_str)`` when a string
    column is compared to a number and the filter must be applied after casting.
"""
    groups = []
    cast_info: Dict[str, object] = {}
    for conditions in _split_filter(filter_str):
        expressions = []
        for condition in conditions:
            expr, casts = _parse_condition(condition, schema)
            cast_info.update(casts)
            expressions.append(expr)
        groups.append(expressions)
    if cast_info:
        return None, True, cast_info, filter_str
    if not groups:
        raise ValueError("No valid filter conditions found")
    return reduce(operator.or_, (reduce(operator.and_, group) for group in groups)), False, {}, None


def _restore_canonical_dtypes(sumstats: pd.DataFrame) -> pd.DataFrame:
    """Cast reserved columns outside their accepted dtypes back to the canonical dtype.

    Parquet stores categoricals as strings (see ``_optimize_dtypes_for_parquet``), so e.g.
    EA/NEA come back as strings and are cast to ``category`` (``schema/headers``). Study
    suffixes resolve (``STATUS_1``); a column whose values do not fit is kept as read.
"""
    casts = {}
    for col in sumstats.columns:
        target = canonical_dtype(col)
        series = sumstats[col]
        if target is None or is_valid_dtype(col, series.dtype):
            continue
        # Nullable float-to-integer casts can silently truncate publisher values
        # such as fractional GWAS-VCF sample sizes.
        if target == "Int64" and pd.api.types.is_float_dtype(series.dtype) and series.dropna().mod(1).ne(0).any():
            continue
        casts[col] = target
        if target == "category":  # labels as object, like the loader's categoricals
            sumstats[col] = series.astype(object)
    if not casts:
        return sumstats
    try:
        return sumstats.astype(casts)
    except (TypeError, ValueError):
        # cast column by column; keep a column as read when its values do not fit
        for col, target in casts.items():
            try:
                sumstats = sumstats.astype({col: target})
            except (TypeError, ValueError):
                pass
        return sumstats


#: GSF layout version this reader understands (``gwaslab_version`` in the parquet metadata).
GSF_FORMAT_VERSION = "1.0"


def _filter_after_cast(table, cast_info, filter_str, log) -> pd.DataFrame:
    """Cast string columns to numbers, then apply ``filter_str`` with pandas ``query``."""
    for col, target_type in cast_info.items():
        if col in table.column_names:
            table = table.set_column(table.schema.get_field_index(col), col, pc.cast(table[col], target_type))
    df = table.to_pandas()
    try:
        df = df.query(filter_str, engine="python").reset_index(drop=True)
    except (SyntaxError, NameError, TypeError, ValueError, KeyError) as e:  # user filter expression
        raise InputError(f"Could not apply GSF filter {filter_str!r} after type casting: {e}") from e
    log.write("  -Filter applied after type casting")
    return df


def _read_head(dataset, nrows: int, *, columns=None, filter_expr=None) -> pd.DataFrame:
    """The first ``nrows`` rows of ``dataset`` (in file order), reading batches only until enough rows are in."""
    scanner = dataset.scanner(columns=columns, filter=filter_expr, batch_size=max(1, min(nrows, 65536)),
                              batch_readahead=0, fragment_readahead=0, use_threads=False)
    batches, total = [], 0
    if nrows > 0:
        for batch in scanner.to_batches():
            batches.append(batch)
            total += batch.num_rows
            if total >= nrows:
                break
    return pa.Table.from_batches(batches, schema=scanner.projected_schema).slice(0, nrows).to_pandas()


def _version_tuple(version: str) -> Tuple[int, ...]:
    return tuple(int(part) for part in str(version).split("."))


def _check_format_version(schema_meta: Dict[str, str], log: Log) -> None:
    """Warn when the file was written in a newer GSF layout than this reader knows."""
    version = schema_meta.get("gwaslab_version")
    if schema_meta.get("gwaslab_format") != "gsf" or version is None:
        return
    try:
        newer = _version_tuple(version) > _version_tuple(GSF_FORMAT_VERSION)
    except ValueError:
        newer = True
    if newer:
        log.warning(f"GSF format version {version} is newer than this reader supports ({GSF_FORMAT_VERSION}); "
                    "columns or metadata may be read incompletely. Update GWASLab to read it fully.")


def _read_gsf_meta(schema_meta, log: Log) -> Optional[Dict]:
    """The stored GWASLab meta (``gwaslab_full_meta``) of the file schema, or None."""
    if not schema_meta:
        log.write("  -No metadata found in GSF file")
        return None
    decoded = {(k.decode() if isinstance(k, bytes) else k): (v.decode() if isinstance(v, bytes) else v)
               for k, v in schema_meta.items()}
    _check_format_version(decoded, log)
    if "gwaslab_full_meta" not in decoded:
        return None
    try:
        meta = json.loads(decoded["gwaslab_full_meta"])
    except (json.JSONDecodeError, TypeError):
        log.write("  -Warning: Could not parse metadata from GSF file")
        return None
    if log.shows_info:
        log.write("  -Metadata found in GSF file")
        gwaslab_meta = meta.get("gwaslab", {}) if isinstance(meta, dict) else {}
        for key, label in (("genome_build", "Genome build"), ("study_name", "Study"),
                           ("gwaslab_version", "GWASLab version")):
            if key in gwaslab_meta:
                log.write(f"    * {label}: {gwaslab_meta[key]}")
    return meta


def read_gsf(
    path: Union[str, Path],
    *,
    columns: Optional[List[str]] = None,
    filters: Optional[str] = None,
    nrows: Optional[int] = None,
    log: Log
) -> Tuple[pd.DataFrame, Optional[Dict]]:
    """Read the DataFrame and meta of a GSF (GWASLab Standard Format) file.
    
Parameters
----------
path : str or Path
    Path to .gsf file or directory (for partitioned)
columns : list of str, optional
    Columns to read (None = all columns)
filters : str, optional
    Filter string for predicate pushdown. Supports:
    - Operators: ==, !=, <, <=, >, >=, in
    - Logical operators: & (AND), | (OR)
    Examples
    "P < 5e-8"
    "CHR == 1"
    "P < 5e-8 & CHR == 1"
    "CHR in [1, 2, 3]"
    "P < 5e-8 | P > 0.99"
nrows : int, optional
    Keep only the first ``nrows`` rows (after ``filters``); row batches are read in file
    order and reading stops once ``nrows`` rows are collected.
log : Log
    Log object
Returns
-------
tuple of (pd.DataFrame, dict or None)
    Sumstats table with canonical dtypes (EA/NEA categorical) and the stored meta
    (None when the file has no meta).
"""
    path = Path(path)
    
    # Check if path exists
    if not path.exists():
        raise InputError(f"GSF file or directory not found: {path}")
    
    if log.shows_info:
        if path.is_dir():
            log.write(f"Loading GSF partitioned dataset: {path}")
        else:
            log.write(f"Loading GSF file (Parquet-based): {path}")
            file_size = os.path.getsize(path) / (1024 * 1024)
            log.write(f"  -File size: {file_size:.2f} MB")
    
    try:
        # Use PyArrow dataset API for better filtering and performance
        # This supports both files and directories, and provides efficient predicate pushdown
        dataset = open_parquet(path)
        
        # Get schema for type-aware filter parsing
        schema = dataset.schema
        
        if log.shows_info:
            log.write(f"  -Parquet schema: {len(schema)} columns")
            if path.is_dir():
                # Count parquet files in directory
                parquet_files = list(path.rglob("*.parquet"))
                if parquet_files:
                    log.write(f"  -Partitioned dataset: {len(parquet_files)} Parquet file(s)")
        
        # Parse filter string to PyArrow Expression
        filter_expr = None
        needs_type_cast = False
        cast_info = {}
        filter_str = None
        if filters is not None:
            log.write(f"  -Filter expression: {filters}")
            filter_expr, needs_type_cast, cast_info, filter_str = _parse_filter_string(filters, schema=schema)
            
            if needs_type_cast and log.shows_info:
                log.write(f"  -Type casting required for: {', '.join(cast_info.keys())}")
                for col, target_type in cast_info.items():
                    log.write(f"    * {col}: {schema.field(col).type} -> {target_type}")
        
        if columns is not None:
            log.write(f"  -Column selection: {len(columns)} column(s) specified")
        
        # A string column compared to a number: read, cast, then filter (no predicate pushdown)
        if needs_type_cast:
            log.write("  -Reading data with type casting (predicate pushdown limited)...")
            df = _filter_after_cast(dataset.to_table(columns=columns), cast_info, filter_str, log)
            if nrows is not None:
                df = df.head(int(nrows))
        elif nrows is not None:
            log.write(f"  -Reading the first {int(nrows):,} rows...")
            df = _read_head(dataset, int(nrows), columns=columns, filter_expr=filter_expr)
        else:
            if log.shows_info:
                if filter_expr is not None:
                    log.write("  -Using predicate pushdown for filtering...")
                elif columns is not None:
                    log.write("  -Using column pruning...")
            # Read with filters and column selection (predicate pushdown)
            df = dataset.to_table(columns=columns, filter=filter_expr).to_pandas()
    except InputError:
        raise
    except Exception as e:
        raise IOError(f"Failed to read GSF file: {e}") from e

    df = _restore_canonical_dtypes(df)
    log.write(f"  -Loaded {len(df):,} variants")
    log.write(f"  -Loaded {len(df.columns)} columns")
    meta = _read_gsf_meta(schema.metadata, log)

    log.write(f"Successfully loaded GSF file: {len(df):,} variants, {len(df.columns)} columns")
    
    return df, meta
