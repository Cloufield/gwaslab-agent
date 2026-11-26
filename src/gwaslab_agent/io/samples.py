"""Read individual-level sample tables and publish related TSV outputs."""

from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.io.files import replace_fileset
from gwaslab_agent.io.formats.tabular import read_delimited
from gwaslab_agent.io.table import read_table, write_table

_ID_COLUMNS = ("FID", "IID", "#FID", "#IID", "TARGET_FID", "TARGET_IID")


def sample_table(source, *, id_columns=()):
    """Read a sample table, preserving literal ID strings including NA and leading zeros."""
    ids = (*_ID_COLUMNS, *id_columns)
    if isinstance(source, pd.DataFrame):
        frame = source.copy()
    elif ".parquet" in Path(source).suffixes:
        frame = read_table(source)
    else:
        from gwaslab_agent.io.files import require_input_file

        require_input_file(source, "Sample table")
        suffixes = Path(source).suffixes
        sep = r"\s+"
        if ".csv" in suffixes:
            sep = ","
        elif ".tsv" in suffixes:
            sep = "\t"
        frame = read_delimited(
            source, sep=sep, dtype=dict.fromkeys(ids, "string"), keep_default_na=False
        )
    if not frame.columns.is_unique or any(c in frame and "#" + c in frame for c in ("FID", "IID")):
        raise InputError("Sample table column names must be unique")
    for column in frame.columns.intersection(ids):
        frame[column] = frame[column].astype("string")
    return frame


def write_sample_tables(tables, out):
    """Publish a set of related tables as one fileset."""
    directory = Path(out)
    directory.mkdir(exist_ok=True, parents=True)
    paths = {name: directory / f"{name}.tsv" for name in tables}
    with TemporaryDirectory(dir=directory) as tmp:
        staged = [(write_table(tables[name], Path(tmp) / path.name), path) for name, path in paths.items()]
        replace_fileset(staged)
    return paths


def eigenvector_table(source):
    """Read headed PLINK 2 PCs or a headerless PLINK 1 FID IID PC1 ... file."""
    if isinstance(source, pd.DataFrame) or ".eigenvec" not in Path(source).suffixes:
        return sample_table(source)
    from gwaslab_agent.io.formats.compress import open_text

    with open_text(source) as stream:
        first = next((line.split() for line in stream if line.strip()), [])
    if "IID" in first[:2] or "#IID" in first[:2]:
        return sample_table(source)
    if len(first) < 3:
        raise InputError("Headerless eigenvec requires FID, IID and at least one PC")
    names = ["FID", "IID", *(f"PC{i}" for i in range(1, len(first) - 1))]
    return read_delimited(
        source,
        sep=r"\s+",
        names=names,
        header=None,
        dtype={"FID": "string", "IID": "string"},
        keep_default_na=False,
    )
