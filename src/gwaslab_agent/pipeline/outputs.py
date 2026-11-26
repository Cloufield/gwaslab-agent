"""Write an op's result to disk by its output kind (ARCHITECTURE.md §4.1 output table).

Shared by the CLI (one op per call) and the pipeline runner (many ops in memory).
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.io import write_table


def jsonable(value: Any) -> Any:
    """Convert a value to strict JSON: non-finite floats and missing values become ``None`` (§4.5)."""
    if value is None or isinstance(value, (bool, int, str)):
        return value
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        return {str(jsonable(k)): jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [jsonable(v) for v in value]
    to_dict = getattr(value, "to_dict", None)
    if callable(to_dict):
        try:
            return jsonable(to_dict(orient="records"))
        except TypeError:
            return jsonable(to_dict())
    tolist = getattr(value, "tolist", None)
    if callable(tolist) and getattr(value, "ndim", 0) > 0:
        return jsonable(tolist())  # arrays: .item() fails when size > 1
    if _is_missing(value):
        return None
    item = getattr(value, "item", None)
    if callable(item):
        return jsonable(item())
    return str(value)


def _is_missing(value: Any) -> bool:
    """``pd.NA``, ``pd.NaT`` and NumPy NaN/NaT scalars, without importing pandas for other values."""
    import sys

    pd = sys.modules.get("pandas")
    if pd is None:
        return False
    try:
        return bool(pd.isna(value))
    except (TypeError, ValueError):
        return False


def preview_table(table: Any) -> Any:
    if table is None:
        return None
    return {"rows": int(len(table)), "columns": [str(c) for c in getattr(table, "columns", [])]}


def save_output(entry: dict[str, Any], obj: Any, result: Any, out: str | None,
                outputs: dict[str, str], *, require_sumstats_out: bool = True, verbose: bool = True) -> Any:
    """Save ``result`` of the op described by ``entry``; fill ``outputs``; return the JSON value.

    ``obj`` is the object the op ran on (``None`` for ``input="none"``). For ``sumstats``
    output the GSF is written to ``out``; in a pipeline the object stays in memory and
    ``require_sumstats_out=False`` skips writing when ``out`` is not given.
    """
    kind = entry["output"]
    has_out_param = any(p["name"] == "out" for p in entry["params"])
    if kind == "sumstats":
        if isinstance(result, tuple) and result and hasattr(result[0], "data"):
            result = result[0]  # transitional: v4 functions returning (Sumstats, extras)
        target = result if result is not None and hasattr(result, "data") else obj
        if out is None:
            if require_sumstats_out:
                raise UsageError(f"{entry['id']} writes sumstats; --out is required")
            return None
        files = target.save(fmt="gsf", out=out, verbose=verbose)
        outputs["out"] = str(files["sumstats"])  # the file written (save names it ``.gsf``)
        return None
    if kind == "multi":
        target = result if result is not None and hasattr(result, "studies") else obj
        if out is None:
            if require_sumstats_out:
                raise UsageError(f"{entry['id']} writes a multi-study object; --out is required (a multi GSF)")
            return None
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        written = target.to_gsf(out, verbose=False)
        outputs["out"] = str(written if written is not None else out)
        return None
    if kind == "table":
        if out is not None and not has_out_param and result is not None:
            tables = list(result) if isinstance(result, tuple) else [result]
            for i, table in enumerate(t for t in tables if hasattr(t, "to_csv")):
                path = out if i == 0 else str(Path(out).with_name(f"{Path(out).stem}.{i + 1}{Path(out).suffix}"))
                write_table(table, path)
                outputs["out" if i == 0 else f"out_{i + 1}"] = path
            return None
        if out is not None:
            outputs["out"] = str(out)
            return None
        return preview_table(result)
    if kind == "figure":
        fig = result[0] if isinstance(result, tuple) else result
        if out is not None and not has_out_param and hasattr(fig, "savefig"):
            Path(out).parent.mkdir(parents=True, exist_ok=True)
            fig.savefig(out, bbox_inches="tight")
        if out is not None:
            outputs["out"] = str(out)
        if hasattr(fig, "savefig"):
            import matplotlib.pyplot as plt

            plt.close(fig)
        return None
    if kind == "files":
        if isinstance(result, dict):
            outputs.update({k: str(v) for k, v in result.items()})
        elif out is not None:
            outputs["out"] = str(out)
        return None
    return jsonable(result)


def table_checksum(obj: Any) -> str | None:
    """blake2b over ``obj.data`` (§4.9: compare replayed outputs).

    Content-based: columns in sorted order, string-like columns (object, string,
    categorical) compared as text, so a GSF round-trip keeps the checksum.
    """
    data = getattr(obj, "data", None)
    if data is None:
        return None
    import hashlib

    import pandas as pd

    h = hashlib.blake2b(digest_size=16)
    for col in sorted(map(str, data.columns)):
        series = data[col]
        if isinstance(series.dtype, (pd.CategoricalDtype, pd.StringDtype)) or series.dtype == object:
            series = series.astype(object).where(series.notna(), None).astype(str)
        h.update(col.encode())
        h.update(pd.util.hash_pandas_object(series, index=False).values.tobytes())
    return h.hexdigest()
