"""Column presence and required-argument checks."""
from typing import Any, List, Optional, Tuple, Union
from gwaslab.common.log import Log


def check_col(
    df_col_names: Any,
    verbose: bool = True,
    log: Optional[Log] = None,
    cols: Optional[List[Union[str, Tuple[str, ...], List[str]]]] = None,
    function: Optional[str] = None
) -> bool:
    """Verify presence of required columns prior to executing a processing step.

Parameters
----------
df_col_names : Iterable[str]
    Column names of the input DataFrame.
verbose : bool, default True
    Whether to print log messages to stdout.
log : gwaslab.g_Log.Log
    Logger used for messages and warnings.
cols : list
    Required columns (strings) or tuples/lists to check as pairs/groups.
function : str or None
    Function label used for contextual logging.
Returns
-------
bool
    True when all required columns are present, False otherwise.
"""
    if log is None:
        log = Log()
    if not cols:
        return True
    
    not_in_df = []
    for col_spec in cols:
        if isinstance(col_spec, str):
            # Single column check
            if col_spec not in df_col_names:
                not_in_df.append(col_spec)
        else:
            # Paired/group check - all columns in group must be present
            for col in col_spec:
                if col not in df_col_names:
                    not_in_df.append(col)

    if not_in_df:
        function_label = f" for {function} " if function else " "
        log.warning(
            f"Necessary columns{function_label}were not detected: {','.join(not_in_df)}",
            verbose=verbose
        )
        return False
    
    return True

def check_arg(
    log: Log,
    verbose: bool,
    key: str,
    value: Any,
    start_function: str
) -> bool:
    if value is None:
        log.warning("{} requires non-None argument: {}".format(start_function, key), verbose=verbose)
        return False
    if isinstance(value, (str, bytes)) and str(value).strip() == "":
        log.warning("{} requires non-empty argument: {}".format(start_function, key), verbose=verbose)
        return False
    return True
