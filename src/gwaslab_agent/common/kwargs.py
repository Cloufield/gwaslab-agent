from typing import Callable, Any, Dict, List, Optional, Iterable
import pandas as pd


    


from functools import wraps
import inspect


def remove_overlapping_kwargs(
    kwargs_dict: Dict[str, Any],
    protected_keys: Iterable[str]
) -> Dict[str, Any]:
    """Return a new dict with keys in `protected_keys` removed.

Parameters
----------
kwargs_dict : dict
    Original kwargs dictionary.
protected_keys : Iterable[str]
    Keys that should NOT appear in the returned dict.
Returns
-------
dict
    A cleaned dictionary with protected_keys removed.
"""
    return {k: v for k, v in kwargs_dict.items() if k not in protected_keys}


def normalize_series_inputs(keys: Optional[List[str]] = None) -> Callable[[Callable[..., Any]], Callable[..., Any]]:
    def decorator(func):
        @wraps(func)
        def wrapper(*args, **kwargs):
            sig = inspect.signature(func)
            bound = sig.bind_partial(*args, **kwargs)
            bound.apply_defaults()
            for name, value in list(bound.arguments.items()):
                if (keys is None or name in keys) and isinstance(value, pd.Series):
                    bound.arguments[name] = value.tolist()
            # Call function with all arguments as keyword arguments
            # This preserves the original behavior while allowing Series conversion
            return func(**bound.arguments)
        return wrapper
    return decorator
