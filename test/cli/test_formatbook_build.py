"""The bundled formatbook is built from formatbook/ and checked like the FormatBook repository."""

import json
import shutil
from pathlib import Path

import pytest

from gwaslab_agent_cli.build_parser import CliUsageError
from gwaslab_agent_cli.formatbook_build import (
    FORMATS,
    INDEX,
    SOURCES,
    _check_auto,
    _check_format,
    cmd_formatbook,
    read_sources,
    render_formatbook,
    synced_auto,
)

ROOT = Path(__file__).resolve().parents[2]
RESERVED = {"SNPID", "CHR", "POS", "EA", "NEA", "EAF", "P"}


def test_bundled_book_matches_its_sources():
    book, problems = read_sources(ROOT)
    assert problems == []
    bundled = (ROOT / "src/gwaslab_agent/data/formatbook.json").read_text(encoding="utf-8")
    assert render_formatbook(book) == bundled
    assert list(json.loads(bundled)) == json.loads((ROOT / INDEX).read_text(encoding="utf-8"))["order"]
    assert cmd_formatbook(True, ROOT)["value"]["formats"] == len(book)


def _format(**changes):
    entry = {"meta_data": {"format_name": "demo", "format_source": "https://example.org", "format_version": 1,
                           "format_col_order": ["rsid", "pval"]},
             "format_dict": {"rsid": "SNPID", "pval": "P"}}
    entry.update(changes)
    return entry


@pytest.mark.parametrize(("entry", "message"), [
    (_format(), None),
    (_format(extra={}), "unknown top-level keys"),
    (_format(meta_data={"format_name": "demo", "format_version": 1}), "missing format_source"),
    (_format(meta_data={"format_name": "demo", "format_source": "x", "format_version": 1, "colour": 1}),
     "unknown meta_data fields"),
    (_format(format_dict={}), "non-empty object"),
    (_format(format_dict={"rsid": "SNPID", "pval": "PVALUE"}), "unknown header 'PVALUE'"),
    (_format(format_dict_2={"rsid": "SNPID"}), "other than 'SNPID'"),
    (_format(format_dict_2={"chr": "CHR"}), "needs a mapped format_dict"),
    (_format(meta_data={"format_name": "demo", "format_source": "x", "format_version": 1,
                        "format_col_order": ["rsid", "beta"]}), "missing from format_dict"),
    (_format(header_description={"beta": "effect"}), "keyed by format_dict keys"),
])
def test_format_check(entry, message):
    problems = _check_format(entry, RESERVED)
    assert problems == [] if message is None else any(message in p for p in problems), problems


def test_auto_presets_follow_their_names():
    assert _check_auto("auto", {"REF": "NEA", "ALT": "EA", "A1": "EA", "A0": "NEA", "Frq": "EAF", "A1FREQ": "EAF"}) == []
    assert _check_auto("auto_ref", {"REF": "NEA", "ALT": "EA"}) == ["REF/ALT must map to EA/NEA"]
    assert _check_auto("auto_0_neaf", {"A0": "EA", "Frq": "EAF"}) == ["Frq must map to NEAF"]
    assert _check_auto("auto", {"A1": "EA", "Freq1": "NEAF"}) == ["Freq1 must map to EAF because A1 is EA"]
    assert _check_auto("auto_9", {}) == ["unknown auto preset 'auto_9'"]


def test_auto_sync_keeps_assumption_keys_and_own_aliases():
    raw = {"pos": "POS", "pval": "P"}
    preset = {"pval": "MLOG10P", "REF": "EA", "own": "SNPID"}
    assert synced_auto(raw, preset, {"REF"}) == {"pos": "POS", "pval": "P", "REF": "EA", "own": "SNPID"}


def _copy_sources(tmp_path):
    shutil.copytree(ROOT / SOURCES, tmp_path / SOURCES)
    data = tmp_path / "src/gwaslab_agent/data"
    data.mkdir(parents=True)
    shutil.copy(ROOT / "src/gwaslab_agent/data/formatbook.json", data)
    return tmp_path


def test_check_rejects_unlisted_and_stale_sources(tmp_path):
    root = _copy_sources(tmp_path)
    (root / FORMATS / "new.json").write_text(json.dumps(_format()), encoding="utf-8")
    with pytest.raises(CliUsageError, match=r"unlisted \['new'\]"):
        cmd_formatbook(True, root)
    index = json.loads((root / INDEX).read_text(encoding="utf-8"))
    (root / INDEX).write_text(json.dumps({"order": [*index["order"], "new"]}), encoding="utf-8")
    with pytest.raises(CliUsageError, match="out of date"):
        cmd_formatbook(True, root)
    assert cmd_formatbook(False, root)["value"]["formats"] == len(index["order"]) + 1
    assert list(json.loads((root / "src/gwaslab_agent/data/formatbook.json").read_text()))[-1] == "new"


def test_write_merges_auto_raw_into_the_presets(tmp_path):
    root = _copy_sources(tmp_path)
    raw_path = root / FORMATS / "auto_raw.json"
    raw = json.loads(raw_path.read_text(encoding="utf-8"))
    raw["format_dict"]["new_alias_for_p"] = "P"
    raw_path.write_text(json.dumps(raw), encoding="utf-8")
    with pytest.raises(CliUsageError, match="aliases differ from auto_raw.json"):
        cmd_formatbook(True, root)
    assert cmd_formatbook(False, root)["value"]["synced"] == 14
    book = json.loads((root / "src/gwaslab_agent/data/formatbook.json").read_text(encoding="utf-8"))
    assert book["auto_ref"]["format_dict"]["new_alias_for_p"] == "P"
    assert cmd_formatbook(True, root)["status"] == "ok"
