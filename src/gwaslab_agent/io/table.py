"""Public delimited and Parquet table I/O."""

from pathlib import Path

from gwaslab_agent.io.files import stage_output
from gwaslab_agent.io.formats.parquet import read_parquet_frame, write_parquet_frame
from gwaslab_agent.io.formats.tabular import read_delimited, write_delimited
from gwaslab_agent.io.registry import resolve_format


def read_table(path, *, format=None, **options):
    """Read CSV, TSV or Parquet using the specified or detected format."""
    format = resolve_format(path, "table", format)
    if format == "parquet":
        return read_parquet_frame(path, **options)
    if format in ("ldsc", "popcorn", "greml"):
        from gwaslab_agent.io.formats import ldsc_results

        reader = {"ldsc": ldsc_results.read_ldsc, "popcorn": ldsc_results.read_popcorn,
                  "greml": ldsc_results.read_greml}[format]
        files = [str(path)] if isinstance(path, (str, Path)) else [str(file) for file in (path or [])]
        return reader(files, **options)
    if format not in ("csv", "tsv"):
        from gwaslab_agent.io.formats import plink_tables

        reader = {
            "plink_bim": plink_tables.read_bim, "plink_fam": plink_tables.read_fam,
            "plink_pvar": plink_tables.read_pvar, "plink_psam": plink_tables.read_psam,
            "bgen_sample": plink_tables.read_bgen_sample,
        }[format]
        return reader(str(path), **options)
    options.setdefault("sep", "," if format == "csv" else "\t")
    from gwaslab_agent.io.files import require_input_file

    require_input_file(path, format.upper())
    return read_delimited(path, **options)


def _read_table_with_ids(path, *columns):
    """Preserve the literal spelling of identifier columns in text tables."""
    format = resolve_format(path, "table")
    options = {"converters": dict.fromkeys(columns, str)} if format in ("csv", "tsv") else {}
    return read_table(path, format=format, **options)


def write_table(data, path, *, format=None, log=None, **options):
    """Publish a CSV, TSV or Parquet file after encoding succeeds."""
    if path is None:
        return None
    format = resolve_format(path, "table", format, writing=True)
    options.setdefault("index", False)
    with stage_output(path) as target:
        if format == "parquet":
            write_parquet_frame(data, target, **options)
        else:
            options.setdefault("sep", "," if format == "csv" else "\t")
            write_delimited(data, target, **options)
    if log is not None:
        log.write(f" -Wrote {len(data)} rows to {path}")
    return Path(path)


def read_tool_output(path, *, table_only=False):
    """Decode R and other tool results according to their exchange format."""
    from gwaslab_agent.io.files import read_text

    name = str(path).lower()
    if name.endswith((".tsv", ".tsv.gz")):
        return read_table(path, format="tsv")
    if table_only or name.endswith((".csv", ".res", ".pipcs")):
        return read_table(path, format="csv")
    return read_text(path)
