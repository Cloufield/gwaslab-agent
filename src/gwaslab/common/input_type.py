"""L0 common: variant-ID column selection for a DataFrame or an object holding one in ``.data``."""

from typing import Any
import pandas as pd


def _get_id_column(sumstats_or_dataframe: Any) -> str:
    """Internal helper function to select the appropriate ID column (SNPID or rsID).
    
Parameters
----------
sumstats_or_dataframe : pd.DataFrame or object
    DataFrame, or an object holding one in ``.data``.
Returns
-------
str
    Column name to use: "SNPID" if available, otherwise "rsID".
"""
    # Extract DataFrame if Sumstats object
    if isinstance(sumstats_or_dataframe, pd.DataFrame):
        data = sumstats_or_dataframe
    else:
        # An object holding the table in .data
        try:
            data = sumstats_or_dataframe.data
        except AttributeError:
            # No .data attribute, use as-is
            data = sumstats_or_dataframe
    
    if "SNPID" in data.columns:
        return "SNPID"
    else:
        return "rsID"
