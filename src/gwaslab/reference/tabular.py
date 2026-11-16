"""Formatbook-driven readers for tabular resource files (bim, fam, psam, pvar, bgen sample)."""
from typing import Any, Dict, Mapping, Union

import pandas as pd
from gwaslab.reference.common_data import get_format_dict
from gwaslab.io.formats.tabular import (
    apply_format_comment_readargs,
    build_path_skiprows,
    _merge_skiprows_into_readargs,
    _multiline_header_skiprows,
)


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
    fc_skip = build_path_skiprows(path, meta_data)
    if fc_skip and "skiprows" not in kwargs:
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
    df = pd.read_csv(path, **load_kwargs_dict)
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

def read_bim(path: str) -> pd.DataFrame:
    df = _read_tabular(path,fmt="plink_bim")
    return df

def read_fam(path: str) -> pd.DataFrame:
    df = _read_tabular(path,fmt="plink_fam")
    return df

def read_psam(path: str) -> pd.DataFrame:
    df = _read_tabular(path,fmt="plink_psam")
    return df

def read_pvar(path: str) -> pd.DataFrame:
    df = _read_tabular(path,fmt="plink_pvar")
    return df

def read_bgen_sample(path: str) -> pd.DataFrame:
    df = _read_tabular(path,fmt="bgen_sample")
    return df