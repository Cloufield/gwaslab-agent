"""Formatbook-driven readers for tabular resource files (bim, fam, psam, pvar, bgen sample)."""
from typing import Any, Dict, Mapping, Union

import os

import pandas as pd
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.io.formats.compress import open_text

from gwaslab_agent.io.formats.tabular import (
    _merge_skiprows_into_readargs,
    _multiline_header_skiprows,
    apply_format_comment_readargs,
    build_path_skiprows,
    read_delimited,
)
from gwaslab_agent.io.formatbook import get_format_dict


def _pre_rename_dtype_map(
    meta_data: Mapping[str, Any], dtypes: Mapping[str, Any]
) -> Dict[Union[str, int], Any]:
    """Map formatbook ``format_datatype`` keys to labels pandas used before rename.
"""
    if "format_header" in meta_data:
        fh = meta_data["format_header"]
        if fh is None or fh is False:
            out: Dict[Union[str, int], Any] = {}
            for k, v in dtypes.items():
                try:
                    out[int(k)] = v
                except (TypeError, ValueError):
                    out[str(k)] = v
            return out
    return dict(dtypes)


def _read_tabular(path: str, fmt: str, **kwargs: Any) -> pd.DataFrame:
    _require_file(path, fmt)
    # default
    load_kwargs_dict = {"sep":"\t",
                      "header":None}
    
    # if specified by user
    if len(kwargs)>0:
        load_kwargs_dict = kwargs
    
    # load format
    meta_data, rename_dictionary = get_format_dict(fmt)
    
    if "format_separator" in meta_data and "sep" not in kwargs:
        load_kwargs_dict["sep"] = meta_data["format_separator"]
    
    apply_format_comment_readargs(meta_data, load_kwargs_dict, path, kwargs)
    if "skiprows" not in kwargs:
        fc_skip = build_path_skiprows(path, meta_data)
        if fc_skip:
            _merge_skiprows_into_readargs(load_kwargs_dict, fc_skip)

    if "format_header" in meta_data and "header" not in kwargs:
        if meta_data["format_header"] is True:
            load_kwargs_dict["header"] = "infer"
        elif meta_data["format_header"] is False:
            load_kwargs_dict["header"] = None
        else:
            load_kwargs_dict["header"] = meta_data["format_header"]

    if "format_na" in meta_data and "na_values" not in kwargs:
        if  meta_data["format_na"] is not None:    
            load_kwargs_dict["na_values"] = meta_data["format_na"]

    _multiline_header_skiprows(meta_data, load_kwargs_dict, kwargs)

    #######################################################################################
    try:
        df = read_delimited(path, **load_kwargs_dict)
    except pd.errors.EmptyDataError as exc:
        raise InputError(f"{fmt} file is empty: {path}") from exc
    #######################################################################################

    # format_datatype keys = on-disk names before rename; only cast columns that exist
    if "format_datatype" in meta_data:
        dtype_map = _pre_rename_dtype_map(meta_data, meta_data["format_datatype"])
        dtype_map = {k: v for k, v in dtype_map.items() if k in df.columns}
        if dtype_map:
            df = df.astype(dtype_map)

    # rename columns
    # False or None => no header row was read; pandas columns are 0,1,2,... and format_dict
    # keys are "0","1",... — convert to int so rename matches. True => file supplies names;
    # rename_dictionary keys match those header strings.
    if "format_header" in meta_data:
        fh = meta_data["format_header"]
        if fh is None or fh is False:
            num_to_name = {int(k): v for k, v in rename_dictionary.items()}
            df = df.rename(columns=num_to_name)
        else:
            df = df.rename(columns=rename_dictionary)
    else:
        df = df.rename(columns=rename_dictionary)

    return df

def _require_file(path, fmt: str) -> None:
    """Raise InputError naming ``path`` when a file path does not exist."""
    if isinstance(path, (str, os.PathLike)) and not os.path.exists(path):
        raise InputError(f"{fmt} file not found: {path}")


def _plink_header(path: str, header_starts: tuple[str, ...]) -> tuple[int, list[str]]:
    """Find the header or first data row, including in compressed PVAR files."""
    _require_file(path, "PLINK")
    with open_text(path) as stream:
        for index, line in enumerate(stream):
            fields = line.split()
            if fields and (fields[0] in header_starts or not fields[0].startswith("#")):
                return index, fields
    raise InputError(f"No PLINK metadata in {path}")


def read_bim(path: str) -> pd.DataFrame:
    """Read a PLINK 1 variant table in file order."""
    return _read_tabular(path, fmt="plink_bim", sep=r"\s+", keep_default_na=False,
                         dtype={1: "string", 4: "string", 5: "string"})


def read_fam(path: str) -> pd.DataFrame:
    """Read a PLINK 1 sample table in file order."""
    return _read_plink_fam(path, skiprows=0)


def _read_plink_fam(path: str, *, skiprows: int) -> pd.DataFrame:
    return _read_tabular(path, fmt="plink_fam", sep=r"\s+", keep_default_na=False,
                         dtype=dict.fromkeys(range(4), "string"), skiprows=skiprows,
                         na_values={4: "NA", 5: "NA"})


def read_psam(path: str) -> pd.DataFrame:
    """Read a PLINK 2 sample table in file order."""
    skiprows, fields = _plink_header(path, ("#FID", "#IID"))
    if fields[0] not in ("#FID", "#IID"):
        return _read_plink_fam(path, skiprows=skiprows)
    ids = {"#FID", "FID", "#IID", "IID", "SID", "PAT", "MAT"}
    return _read_tabular(path, fmt="plink_psam", sep=r"\s+", keep_default_na=False,
                         dtype=dict.fromkeys(ids.intersection(fields), "string"),
                         na_values=dict.fromkeys(set(fields) - ids, "NA"), skiprows=skiprows)


def read_pvar(path: str) -> pd.DataFrame:
    """Read a PLINK 2 variant table in file order."""
    skiprows, fields = _plink_header(path, ("#CHROM",))
    if fields[0] == "#CHROM":
        return _read_tabular(path, fmt="plink_pvar", sep=r"\s+", keep_default_na=False,
                             dtype=dict.fromkeys(("ID", "REF", "ALT"), "string"),
                             na_values=dict.fromkeys(("REF", "ALT", "QUAL", "FILTER", "INFO"), "."),
                             skiprows=skiprows)
    names = [0, 1, 3, 4, 5] if len(fields) == 5 else [0, 1, 2, 3, 4, 5]
    df = _read_tabular(path, fmt="plink_bim", sep=r"\s+", keep_default_na=False,
                       dtype={1: "string", 4: "string", 5: "string"},
                       names=names, skiprows=skiprows)
    return df.rename(columns={"EA": "ALT", "NEA": "REF"})

def read_bgen_sample(path: str) -> pd.DataFrame:
    """Read Oxford sample metadata while preserving IDs literally."""
    return _read_tabular(
        path, fmt="bgen_sample", sep=r"\s+",
        converters={"ID_1": str, "ID_2": str},
    )
