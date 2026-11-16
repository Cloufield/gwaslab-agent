"""Write an op's result to disk by its output kind (ARCHITECTURE.md §4.1 output table).

Shared by the CLI (one op per call) and the pipeline runner (many ops in memory).
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from gwaslab.common.errors import UsageError


def write_table(table: Any, out: str) -> None:
    """Write a DataFrame as TSV (``.tsv``, ``.tsv.gz``) or parquet by extension."""
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    if str(out).endswith(".parquet"):
        table.to_parquet(out, index=False)
    else:
        table.to_csv(out, sep="\t", index=False)


def jsonable(value: Any) -> Any:
    """Convert a value to something ``json.dumps`` accepts."""
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        return {str(k): jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [jsonable(v) for v in value]
    to_dict = getattr(value, "to_dict", None)
    if callable(to_dict):
        try:
            return jsonable(to_dict(orient="records"))
        except TypeError:
            return jsonable(to_dict())
    item = getattr(value, "item", None)
    if callable(item):
        return item()
    return str(value)


def preview_table(table: Any) -> Any:
    if table is None:
        return None
    return {"rows": int(len(table)), "columns": [str(c) for c in getattr(table, "columns", [])]}


def save_output(entry: dict[str, Any], obj: Any, result: Any, out: str | None,
                outputs: dict[str, str], *, require_sumstats_out: bool = True) -> Any:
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
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        target.to_gsf(out, verbose=False)
        outputs["out"] = str(out)
        return None
    if kind == "multi":
        target = result if result is not None and hasattr(result, "studies") else obj
        if out is None:
            if require_sumstats_out:
                raise UsageError(f"{entry['id']} writes a multi-study object; --out is required (a multi GSF)")
            return None
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        target.to_gsf(out, verbose=False)
        outputs["out"] = str(out)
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
