from typing import Optional
import pandas as pd


def _view_sumstats(sumstats: pd.DataFrame, expr: Optional[str] = None) -> pd.DataFrame:
    """View the sumstats dataframe, optionally filtering by an expression.

Parameters
----------
sumstats : pd.DataFrame
    Sumstats table to view.
expr : str, optional
    A query expression string to filter the dataframe (e.g., 'P < 5e-8').
    If None, returns the original dataframe.
Returns
-------
pandas.DataFrame
    The filtered or original dataframe.
"""
    if expr:
        return sumstats.query(expr)
    return sumstats
