"""Golden outputs (ARCHITECTURE.md §5.7 "Golden outputs").

A golden is a structured summary of a result, not a file copy and not log text:
``test/golden/<name>/table.tsv`` (the chosen columns, sorted on the variant key; STATUS per
row when the table has it) and ``test/golden/<name>/meta.json`` (row count, columns, dtypes,
STATUS counts per field, and where the expected values come from). A golden written before
STATUS was stored per row is compared on its STATUS counts only, until it is regenerated.

    assert_matches_golden(out, "pipeline/qc_basic", source={"tool": "gwaslab"})
    assert_matches_golden(out, "algorithm/gc_lambda", source=R_SOURCE, overrides={"P": (1e-4, 0)})

Plain test runs only read goldens. ``scripts/update_golden.py`` sets ``GWASLAB_AGENT_UPDATE_GOLDEN=1``
for the tests it is given; only then does this module write, and the diff is reviewed in the
same commit.
"""

from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path
from typing import Any, Mapping, Optional, Sequence

import pandas as pd
import pytest

from _support.compare import Tol, assert_stats_close

GOLDEN_DIR = Path(__file__).resolve().parents[1] / "golden"
UPDATE_ENV = "GWASLAB_AGENT_UPDATE_GOLDEN"
DEFAULT_KEY = ("CHR", "POS", "NEA", "EA", "SNPID", "rsID")
_NA = "<NA>"  # "NA" is a legal allele/ID string in dirty inputs


def updating() -> bool:
    return os.environ.get(UPDATE_ENV, "") not in ("", "0")


def _status_counts(df: pd.DataFrame) -> dict[str, dict[str, int]]:
    if "STATUS" not in df.columns:
        return {}
    from gwaslab_agent.schema.status import decode_status

    decoded = decode_status(df["STATUS"])
    out = {}
    for field in decoded.columns:
        counts = decoded[field].astype(object).fillna(_NA).value_counts()
        out[field] = {str(k): int(v) for k, v in sorted(counts.items(), key=lambda kv: str(kv[0]))}
    return out


def summarize(df: pd.DataFrame, columns: Optional[Sequence[str]] = None,
              key: Sequence[str] = DEFAULT_KEY) -> tuple[pd.DataFrame, dict[str, Any]]:
    """The table and meta a golden stores for ``df`` (all columns by default, STATUS included)."""
    columns = list(columns) if columns is not None else list(df.columns)
    sort_key = [c for c in key if c in columns]
    table = df[columns].reset_index(drop=True)
    if len(table.columns):
        # Sort on values, not category order (which depends on how categories were built),
        # and break ties on every other column so the order never depends on the input order.
        order = sort_key + [c for c in columns if c not in sort_key]
        keys = pd.DataFrame({c: table[c] if pd.api.types.is_numeric_dtype(table[c])
                             else table[c].astype(object).astype(str) for c in order})
        table = table.loc[keys.sort_values(order, kind="stable", na_position="last").index]
        table = table.reset_index(drop=True)
    meta = {
        "n_rows": int(len(df)),
        "columns": list(df.columns),
        "dtypes": {c: str(df[c].dtype) for c in df.columns},
        "status_counts": _status_counts(df),
        "sort_key": sort_key,
    }
    return table, meta


def _git_rev() -> str:
    try:
        return subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                              cwd=GOLDEN_DIR, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def _write(path: Path, table: pd.DataFrame, meta: dict, source: Mapping[str, Any]) -> None:
    path.mkdir(parents=True, exist_ok=True)
    table.to_csv(path / "table.tsv", sep="\t", index=False, na_rep=_NA, float_format="%.17g")
    src = dict(source)
    if src.get("tool") == "gwaslab":
        import gwaslab_agent

        src.setdefault("version", gwaslab_agent.__version__)
        src.setdefault("commit", _git_rev())
    meta = {"source": src, **meta}
    (path / "meta.json").write_text(json.dumps(meta, indent=2, sort_keys=False) + "\n", encoding="utf-8")


def _read(path: Path) -> tuple[pd.DataFrame, dict]:
    meta = json.loads((path / "meta.json").read_text(encoding="utf-8"))
    raw = pd.read_csv(path / "table.tsv", sep="\t", dtype=str, keep_default_na=False, na_values=[_NA])
    table = pd.DataFrame(index=raw.index)
    for col in raw.columns:
        dtype = meta["dtypes"].get(col, "object")
        s = raw[col]
        if dtype in ("bool", "boolean"):
            # astype(bool) on text is truthiness: "False" would become True
            s = s.map({"True": True, "False": False})
        elif "float" in dtype or dtype.startswith("Int") or dtype.startswith("int"):
            s = pd.to_numeric(s)
        table[col] = s.astype(dtype)
    return table, meta


def assert_matches_golden(
    df: pd.DataFrame,
    name: str,
    *,
    source: Mapping[str, Any],
    columns: Optional[Sequence[str]] = None,
    key: Sequence[str] = DEFAULT_KEY,
    overrides: Optional[Mapping[str, Tol]] = None,
) -> None:
    """``df`` matches ``test/golden/<name>``.

    source: where the expected values come from, recorded when the golden is written:
            ``{"tool": "gwaslab"}`` (version and commit filled in) or e.g.
            ``{"tool": "METAL", "version": "2020-05-05", "command": "..."}``.
    """
    path = GOLDEN_DIR / name
    table, meta = summarize(df, columns, key)
    if updating():
        assert source.get("tool"), "a golden needs source['tool']"
        _write(path, table, meta, source)
        return
    if not (path / "meta.json").exists():
        pytest.fail(f"golden {name!r} is missing; create it with scripts/update_golden.py <test node id>")
    want_table, want_meta = _read(path)
    for field in ("n_rows", "columns", "dtypes", "status_counts"):
        assert meta[field] == want_meta[field], (
            f"golden {name}: {field} differs\n  actual={meta[field]}\n  expected={want_meta[field]}"
        )
    if "STATUS" in table.columns and "STATUS" not in want_table.columns:
        table = table.drop(columns="STATUS")  # older golden: STATUS counts only (checked above)
    elif "STATUS" in want_table.columns:
        got, want = table["STATUS"].astype("Int64"), want_table["STATUS"].astype("Int64")
        differ = (got != want).fillna(got.isna() != want.isna())
        assert not differ.any(), (f"golden {name}: STATUS differs in {int(differ.sum())} rows, first:\n"
                                  + pd.concat([table[differ], want_table.loc[differ, ["STATUS"]]
                                               .rename(columns={"STATUS": "STATUS_expected"})], axis=1)
                                  .head().to_string())
    assert_stats_close(table, want_table, check_dtype=False, overrides=overrides)
