"""Build ``gwaslab_agent/data/formatbook.json`` from the per-format sources under ``formatbook/``.

The sources came from the FormatBook repository (github.com/Cloufield/FormatBook). Each format is one
file, ``formatbook/formats/<name>.json``, and ``formatbook/index.json`` fixes the order of the built
book, which format detection follows. The checks port FormatBook's ``check_format_jsons.py --strict``
(every format except the auto presets and the template), ``check_auto_assumption_dict.py`` and the
merge rule of ``sync_auto_from_raw.py``.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

SOURCES = Path("formatbook")
FORMATS = SOURCES / "formats"
INDEX = SOURCES / "index.json"
ASSUMPTION_KEYS = SOURCES / "keys" / "auto_assumption_keys.json"
AUTO_RAW = "auto_raw"

_TOP_LEVEL = {"meta_data", "format_dict", "format_dict_2", "header_description", "companion_meta", "phenotype_types"}
_META_REQUIRED = {"format_name", "format_source", "format_version"}
_META_OPTIONAL = {
    "format_cite_name", "format_citation", "format_description", "format_separator", "format_na",
    "format_comment", "format_header", "format_col_order", "format_datatype", "format_fixed_header",
    "format_fixed", "format_format", "format_assumption", "format_notes", "last_check_date",
    "software_license", "format_header_lines", "format_header_line2_description", "format_contig_19",
    "format_contig_38", "study_type",
}
_EXTRA_SOURCE = re.compile(r"format_source_(\d+)")
_COMPANION = {"meta_file_required", "meta_file_format", "meta_to_canonical"}

#: Auto preset -> (index of the effect allele among A0-A2, REF is EA, a generic frequency is NEAF).
_AUTO_PRESETS = {
    "auto": (1, False, False), "auto_0": (0, False, False), "auto_2": (2, False, False),
    "auto_neaf": (1, False, True), "auto_0_neaf": (0, False, True), "auto_2_neaf": (2, False, True),
    "auto_ref": (1, True, False), "auto_0_ref": (0, True, False), "auto_1_ref": (1, True, False),
    "auto_2_ref": (2, True, False), "auto_ref_neaf": (1, True, True), "auto_0_ref_neaf": (0, True, True),
    "auto_1_ref_neaf": (1, True, True), "auto_2_ref_neaf": (2, True, True),
}


def _text(value: Any) -> bool:
    return isinstance(value, str) and value.strip() != ""


def _strings(value: Any) -> bool:
    return isinstance(value, list) and all(isinstance(v, str) for v in value)


def _read(path: Path) -> tuple[Any, list[str]]:
    """Parse ``path`` and list keys that appear twice in one object."""
    duplicates: list[str] = []

    def pairs(items: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for key, value in items:
            if key in out:
                duplicates.append(key)
            out[key] = value
        return out

    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=pairs), duplicates


def _check_meta(meta: dict[str, Any]) -> list[str]:
    problems = [f"meta_data is missing {key}" for key in sorted(_META_REQUIRED - meta.keys())]
    for key in ("format_name", "format_source"):
        if key in meta and not _text(meta[key]):
            problems.append(f"meta_data.{key} must be a non-empty string")
    if "format_version" in meta and not (isinstance(meta["format_version"], (int, float))
                                         or _text(meta["format_version"])):
        problems.append("meta_data.format_version must be a number or a non-empty string")
    unknown = sorted(k for k in meta if k not in _META_REQUIRED | _META_OPTIONAL
                     and not ((m := _EXTRA_SOURCE.fullmatch(k)) and int(m[1]) >= 2))
    if unknown:
        problems.append(f"unknown meta_data fields {unknown}")
    for key in sorted(meta):
        if _EXTRA_SOURCE.fullmatch(key) and key in meta and not _text(meta[key]):
            problems.append(f"meta_data.{key} must be a non-empty string")
    if meta.get("format_header") is not None and not isinstance(meta["format_header"], bool):
        problems.append("meta_data.format_header must be true, false or null")
    if "study_type" in meta and not _text(meta["study_type"]):
        problems.append("meta_data.study_type must be a non-empty string")
    for key in ("format_col_order", "format_notes"):
        if meta.get(key) is not None and not _strings(meta[key]):
            problems.append(f"meta_data.{key} must be a list of strings or null")
    fixed = meta.get("format_fixed_header")
    if fixed is not None and not (isinstance(fixed, str) or _strings(fixed)):
        problems.append("meta_data.format_fixed_header must be a string, a list of strings or null")
    na = meta.get("format_na")
    if na is not None and not (isinstance(na, str)
                               or (isinstance(na, list) and all(v is None or isinstance(v, str) for v in na))):
        problems.append("meta_data.format_na must be a string, null, or a list of strings and nulls")
    if meta.get("format_datatype") is not None and not isinstance(meta["format_datatype"], dict):
        problems.append("meta_data.format_datatype must be an object or null")
    return problems


def _check_format(entry: Any, reserved: set[str]) -> list[str]:
    """FormatBook's strict format check: shape, metadata and canonical headers."""
    if not isinstance(entry, dict):
        return ["a format must be a JSON object"]
    problems = []
    if entry.keys() - _TOP_LEVEL:
        problems.append(f"unknown top-level keys {sorted(entry.keys() - _TOP_LEVEL)}")
    meta, fmt = entry.get("meta_data"), entry.get("format_dict")
    if not isinstance(meta, dict):
        problems.append("meta_data must be an object")
        meta = None
    if not isinstance(fmt, dict) or not fmt:
        return problems + ["format_dict must be a non-empty object"]
    if meta is not None:
        problems += _check_meta(meta)
    for raw, canonical in fmt.items():
        if not _text(raw):
            problems.append("format_dict has an empty key")
        if canonical is not None and not _text(canonical):
            problems.append(f"format_dict[{raw!r}] must be a header name or null")
        elif canonical is not None and canonical not in reserved:
            problems.append(f"format_dict[{raw!r}] maps to unknown header {canonical!r}")
    second = entry.get("format_dict_2")
    if second is not None and not isinstance(second, dict):
        problems.append("format_dict_2 must be an object")
    for raw, canonical in (second or {}).items():
        primary = fmt.get(raw)
        if raw not in fmt or not _text(primary):
            problems.append(f"format_dict_2[{raw!r}] needs a mapped format_dict[{raw!r}]")
        elif not _text(canonical) or canonical == primary:
            problems.append(f"format_dict_2[{raw!r}] must name a header other than {primary!r}")
        elif canonical not in reserved:
            problems.append(f"format_dict_2[{raw!r}] maps to unknown header {canonical!r}")
    companion = entry.get("companion_meta")
    if companion is not None and not isinstance(companion, dict):
        problems.append("companion_meta must be an object")
    if isinstance(companion, dict):
        if companion.keys() - _COMPANION:
            problems.append(f"unknown companion_meta fields {sorted(companion.keys() - _COMPANION)}")
        if companion.get("meta_file_required") is not None and not isinstance(companion["meta_file_required"], bool):
            problems.append("companion_meta.meta_file_required must be true, false or null")
        if companion.get("meta_file_format") is not None and not isinstance(companion["meta_file_format"], str):
            problems.append("companion_meta.meta_file_format must be a string or null")
        mapping = companion.get("meta_to_canonical")
        if mapping is not None and not isinstance(mapping, dict):
            problems.append("companion_meta.meta_to_canonical must be an object or null")
        for key, canonical in (mapping or {}).items():
            if not _text(key) or not _text(canonical) or canonical not in reserved:
                problems.append(f"companion_meta.meta_to_canonical[{key!r}] must map to a known header")
    if meta is not None and _strings(meta.get("format_col_order")):
        missing = [c for c in meta["format_col_order"] if c not in fmt]
        if missing:
            problems.append(f"meta_data.format_col_order lists columns missing from format_dict: {missing}")
    described = entry.get("header_description")
    if described is not None and (not isinstance(described, dict) or not described.keys() <= fmt.keys()):
        problems.append("header_description must be an object keyed by format_dict keys")
    return problems


def _check_auto(name: str, fmt: dict[str, Any]) -> list[str]:
    """An auto preset's allele and frequency columns agree with the convention its name states."""
    if name not in _AUTO_PRESETS:
        return [f"unknown auto preset {name!r}"]
    effect, ref_is_ea, generic_neaf = _AUTO_PRESETS[name]
    problems = []
    if "REF" in fmt and "ALT" in fmt:
        expected = ("EA", "NEA") if ref_is_ea else ("NEA", "EA")
        if (fmt["REF"], fmt["ALT"]) != expected:
            problems.append(f"REF/ALT must map to {expected[0]}/{expected[1]}")
    for i in range(3):
        role = "EA" if i == effect else "NEA"
        if f"A{i}" in fmt and fmt[f"A{i}"] != role:
            problems.append(f"A{i} must map to {role}")
    generic = "NEAF" if generic_neaf else "EAF"
    for key in ("Frq", "FREQ", "Freq", "FRQ", "frq", "Frequency"):
        if key in fmt and fmt[key] != generic:
            problems.append(f"{key} must map to {generic}")
    for i in range(3):
        if f"A{i}" in fmt:
            frequency = "EAF" if fmt[f"A{i}"] == "EA" else "NEAF"
            for key in (f"A{i}FREQ", f"Freq{i}"):
                if key in fmt and fmt[key] != frequency:
                    problems.append(f"{key} must map to {frequency} because A{i} is {fmt[f'A{i}']}")
    return problems


def synced_auto(raw: dict[str, Any], preset: dict[str, Any], assumption_keys: set[str]) -> dict[str, Any]:
    """``preset``'s format_dict after merging the shared aliases of ``auto_raw``.

    Every alias comes from ``auto_raw`` except the assumption keys, which keep the preset's own
    mapping; aliases only the preset has are kept after them.
    """
    merged = dict(raw)
    merged.update({key: preset[key] for key in sorted(assumption_keys) if key in preset})
    merged.update({key: value for key, value in preset.items() if key not in merged})
    return merged


def _reserved_headers() -> set[str]:
    from gwaslab_agent.schema.headers import REGISTRY

    return set(REGISTRY.headers) | REGISTRY.passthrough


def read_sources(root: Path) -> tuple[dict[str, Any], list[str]]:
    """The formats in book order and every problem the checks find."""
    order = json.loads((root / INDEX).read_text(encoding="utf-8"))["order"]
    files = {path.stem: path for path in sorted((root / FORMATS).glob("*.json"))}
    problems = []
    if len(order) != len(set(order)) or set(order) != files.keys():
        missing, extra = sorted(files.keys() - set(order)), sorted(set(order) - files.keys())
        problems.append(f"{INDEX} must list every format file once (unlisted {missing}, without a file {extra})")
    reserved = _reserved_headers()
    keys = set(json.loads((root / ASSUMPTION_KEYS).read_text(encoding="utf-8"))["keys"])
    book: dict[str, Any] = {}
    for name in [n for n in order if n in files]:
        entry, duplicates = _read(files[name])
        found = [f"key {key!r} appears twice" for key in duplicates]
        if name.startswith("auto") and name != AUTO_RAW:
            found += _check_auto(name, entry["format_dict"])
        elif not name.startswith("auto") and name != "template":
            found += _check_format(entry, reserved)
        problems += [f"{FORMATS / files[name].name}: {problem}" for problem in found]
        book[name] = entry
    raw = book.get(AUTO_RAW, {}).get("format_dict", {})
    for name, entry in book.items():
        if name.startswith("auto") and name != AUTO_RAW and synced_auto(raw, entry["format_dict"], keys) != entry["format_dict"]:
            problems.append(f"{FORMATS / (name + '.json')}: aliases differ from {AUTO_RAW}.json; "
                            "run `gwaslab-agent dev formatbook`")
    return book, problems


def render_formatbook(book: dict[str, Any]) -> str:
    return json.dumps(book, indent=4) + "\n"


def cmd_formatbook(check: bool, root: Path) -> dict[str, Any]:
    """Check the sources and write (or compare with) the bundled ``formatbook.json``.

    Writing also merges the shared aliases of ``auto_raw.json`` into the other auto presets.
    """
    from gwaslab_agent_cli.build_parser import CliUsageError
    from gwaslab_agent_cli.dev import data_dir

    book, problems = read_sources(root)
    synced = [p for p in problems if p.endswith("run `gwaslab-agent dev formatbook`")]
    if not check and synced:
        keys = set(json.loads((root / ASSUMPTION_KEYS).read_text(encoding="utf-8"))["keys"])
        raw = book[AUTO_RAW]["format_dict"]
        for name, entry in book.items():
            if name.startswith("auto") and name != AUTO_RAW:
                entry["format_dict"] = synced_auto(raw, entry["format_dict"], keys)
                (root / FORMATS / f"{name}.json").write_text(
                    json.dumps(entry, indent=4, ensure_ascii=False) + "\n", encoding="utf-8")
        book, problems = read_sources(root)
    if problems:
        raise CliUsageError("formatbook sources fail the checks:\n  " + "\n  ".join(problems))
    path = data_dir(root) / "formatbook.json"
    text = render_formatbook(book)
    if check:
        if not path.exists() or path.read_text(encoding="utf-8") != text:
            raise CliUsageError(f"{path} is out of date; run `gwaslab-agent dev formatbook`",
                                hint_command="gwaslab-agent dev formatbook")
        return {"op": "dev.formatbook", "status": "ok", "outputs": {}, "value": {"formats": len(book)}, "warnings": []}
    path.write_text(text, encoding="utf-8")
    return {"op": "dev.formatbook", "status": "ok", "outputs": {"out": str(path)},
            "value": {"formats": len(book), "synced": len(synced)}, "warnings": []}
