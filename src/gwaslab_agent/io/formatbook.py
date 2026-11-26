"""Local formatbook decoding shared by study and reference adapters."""

import json
from pathlib import Path

from gwaslab_agent.common.package_data import DATA_DIR
from gwaslab_agent.common.settings import options


def formatbook_path(path=None):
    """Use the configured local book or the bundled default."""
    if path is not None:
        return Path(path)
    configured = Path(options.paths["formatbook"])
    return configured if configured.is_file() else DATA_DIR / "formatbook.json"


def _read_formatbook_entry(fmt: str) -> dict:
    """Load one format spec object from the formatbook JSON.
"""
    with formatbook_path().open(encoding="utf-8") as handle:
        return json.load(handle)[fmt]


def _known_format_entry(fmt: str) -> dict:
    """The formatbook entry of ``fmt``; ``UsageError`` for a name the book does not have."""
    try:
        return _read_formatbook_entry(fmt)
    except (KeyError, TypeError):
        from gwaslab_agent.common.errors import UsageError

        raise UsageError(f"unknown format {fmt!r}; run `gwaslab-agent list formats` for the available names",
                         hint_command="gwaslab-agent list formats") from None


def _format_dict_mapped_entries(dic_dict: dict) -> dict:
    """Keep only raw→canonical pairs with a real canonical name (exclude JSON ``null`` / non-strings).
"""
    return {k: v for k, v in dic_dict.items() if isinstance(v, str)}


def get_format_dict(fmt: str, inverse: bool = False) -> tuple:
    """Retrieve format dictionary and metadata for a specified format.

Parameters
    fmt (str): Format name to look up in the format book
    inverse (bool): If True, return inverted dictionary with value-key mapping

Returns
    tuple:
    - dict: Metadata associated with the format
    - dict: Format dictionary mapping fields, or inverted mapping if specified
"""
    entry = _known_format_entry(fmt)
    dic_meta = entry["meta_data"]
    mapped = _format_dict_mapped_entries(entry["format_dict"])
    if inverse is True:
        inv_dic = {v: k for k, v in mapped.items()}
        return dic_meta, inv_dic
    return dic_meta, mapped


def get_format_inverse_for_export(fmt: str) -> tuple:
    """Canonical→raw rename map plus ``format_dict_2`` coalesce rules for GWASLab→target export.

Returns
    tuple:
    - dict: format ``meta_data``
    - dict: inverse rename map (canonical→raw) excluding canonicals merged via coalesce
    - list: ``[{"raw": str, "canon_order": [primary, secondary, ...]}, ...]``
"""
    entry = _known_format_entry(fmt)
    dic_meta = entry["meta_data"]
    dic_dict = entry["format_dict"]
    mapped = _format_dict_mapped_entries(dic_dict)
    fd2 = entry.get("format_dict_2") or {}
    coalesce_groups = []
    coalesce_canons = set()
    if isinstance(fd2, dict):
        for raw, sec in fd2.items():
            if not isinstance(sec, str) or not sec:
                continue
            pri = dic_dict.get(raw)
            if pri is None or not isinstance(pri, str) or pri == sec:
                continue
            coalesce_groups.append({"raw": raw, "canon_order": [pri, sec]})
            coalesce_canons.add(pri)
            coalesce_canons.add(sec)
    inv_dic = {}
    for k, v in mapped.items():
        if v in coalesce_canons:
            continue
        inv_dic[v] = k
    return dic_meta, inv_dic, coalesce_groups
def get_formats_list() -> list[str]:
    """Retrieve a list of available format names from the format book.
    
Returns
    list: Format names available in the format book
"""
    with formatbook_path().open(encoding="utf-8") as handle:
        return list(json.load(handle))
