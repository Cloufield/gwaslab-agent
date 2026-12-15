"""Offline tests for the reference-file registry in ``gwaslab_agent.reference.download``.

Every config/data path is redirected to ``tmp_path``; ``stream_download`` is replaced by a
fake that writes a small file, so no network is used. Not duplicated here: md5sum key lookup
(test/reference/test_download_md5.py), kind inference / filtering / basic scan
(test/common/test_registry_management.py).
"""

from __future__ import annotations

import gzip
import json
import os
import stat
from pathlib import Path

import pytest

import gwaslab_agent.common.settings as settings
import gwaslab_agent.reference.download as dl
from gwaslab_agent.common.errors import DependencyError
from gwaslab_agent.common.log import Log

MD5_ABC = "900150983cd24fb0d6963f7d28e17f72"  # md5(b"abc")

# The user's real files, captured before any test redirects the paths.
_REAL_FILES = [
    Path(settings.options.paths["config"]),
    Path(os.path.expanduser("~/.gwaslab_agent/settings.json")),
]


def _mtimes():
    return {p: (p.stat().st_mtime_ns if p.exists() else None) for p in _REAL_FILES}


@pytest.fixture
def reg(tmp_path, monkeypatch):
    """Isolated registry: config, catalog, formatbook and data dir all under tmp_path."""
    before = _mtimes()
    data_dir = tmp_path / "data"
    data_dir.mkdir()
    config = tmp_path / "config.json"
    reference = tmp_path / "reference.json"
    formatbook = tmp_path / "formatbook.json"
    for key, value in {
        "config": str(config),
        "reference": str(reference),
        "formatbook": str(formatbook),
        "data_directory": str(data_dir) + "/",
    }.items():
        monkeypatch.setitem(settings.options.paths, key, value)
    monkeypatch.setattr(settings, "_default_data_directory", lambda: str(tmp_path / "home") + "/")

    calls = []

    def fake_stream_download(url, output_path, timeout=None, overwrite=True, **kw):
        calls.append((url, output_path))
        payload = FAKE_CONTENT.get(url, b"abc")
        Path(output_path).parent.mkdir(parents=True, exist_ok=True)
        Path(output_path).write_bytes(payload)
        return output_path

    monkeypatch.setattr(dl, "stream_download", fake_stream_download)

    class R:
        pass

    r = R()
    r.tmp = tmp_path
    r.data = data_dir
    r.config = config
    r.reference = reference
    r.formatbook = formatbook
    r.calls = calls
    r.log = Log()
    r.log.verbose = False

    def cfg():
        return json.loads(config.read_text(encoding="utf-8"))

    def set_catalog(d):
        reference.write_text(json.dumps(d), encoding="utf-8")

    r.cfg = cfg
    r.set_catalog = set_catalog
    yield r
    assert _mtimes() == before, "a real user config/settings file was modified"


FAKE_CONTENT = {
    "http://x.org/ref/fa_demo.fa.gz": gzip.compress(b">chr1\nACGT\n"),
}


# ---------------------------------------------------------------- config init / update


def test_initiate_config_writes_empty_registry(reg):
    dl.initiate_config(log=reg.log)
    assert reg.cfg() == {"downloaded": {}}


def test_update_config_creates_missing_file(reg):
    assert not reg.config.exists()
    assert dl.update_config(log=reg.log) == {}
    assert reg.cfg() == {"downloaded": {}}


def test_update_config_prunes_missing_and_invalid_records(reg):
    present = reg.data / "a.vcf.gz"
    present.write_bytes(b"x")
    reg.config.write_text(json.dumps({"downloaded": {
        "keep": {"local_path": str(present)},
        "gone": {"local_path": str(reg.data / "deleted.vcf.gz")},
        "no_path": {"description": "x"},
        "not_dict": "/some/path",
    }}))
    out = dl.update_config(log=reg.log)
    assert out == {"keep": {"local_path": str(present), "kind": "ref"}}
    # pruned records are dropped from disk too, and kind is backfilled
    assert reg.cfg() == {"downloaded": {"keep": {"local_path": str(present), "kind": "ref"}}}


def test_update_config_show_all_and_gcst_kind(reg):
    f = reg.data / "GCST1.tsv"
    f.write_bytes(b"x")
    reg.config.write_text(json.dumps({"downloaded": {"GCST1": {"local_path": str(f)}}}))
    out = dl.update_config(log=reg.log, show_all=True)
    assert out == {"GCST1": {"local_path": str(f), "kind": "sumstats"}}


def test_update_config_recovers_from_corrupt_file(reg):
    reg.config.write_text("{not json", encoding="utf-8")
    assert dl.update_config(log=reg.log) == {}
    backup = reg.config.with_name(reg.config.name + ".invalid")
    assert backup.read_text(encoding="utf-8") == "{not json"  # kept for the user, not discarded
    assert reg.cfg() == {"downloaded": {}}


def test_check_downloaded_ref_missing_and_existing(reg):
    assert dl.check_downloaded_ref(log=reg.log) == {}
    assert reg.cfg() == {"downloaded": {}}
    f = reg.data / "b.txt"
    f.write_bytes(b"x")
    dl.update_record("downloaded", "b", "local_path", value=str(f), log=reg.log)
    assert dl.check_downloaded_ref(log=reg.log) == {"b": {"local_path": str(f), "kind": "ref"}}


# ---------------------------------------------------------------- default directory


def test_set_and_get_default_directory_not_persisted(reg):
    target = reg.tmp / "newdir"
    dl.set_default_directory(str(target), persist=False)
    assert dl.get_default_directory() == str(target) + "/"
    assert target.is_dir()
    assert not (reg.tmp / "home" / "settings.json").exists()


def test_set_default_directory_persists_inside_tmp(reg):
    target = reg.tmp / "persisted/"
    dl.set_default_directory(str(target) + "/", persist=True)
    assert dl.get_default_directory() == str(target) + "/"
    saved = json.loads((reg.tmp / "home" / "settings.json").read_text())
    assert saved == {"data_directory": str(target) + "/"}


# ---------------------------------------------------------------- catalog


def test_check_available_ref_filters_fields(reg):
    reg.set_catalog({
        "r1": {"url": "http://x.org/r1.vcf.gz", "description": "D", "suggested_use": "S", "md5sum": "m"},
        "r2": {"url": "http://x.org/r2.vcf.gz"},
    })
    assert dl.check_available_ref(log=reg.log) == {"r1": {"description": "D", "suggested_use": "S"}, "r2": {}}
    full = dl.check_available_ref(log=reg.log, show_all=True)
    assert full["r1"]["md5sum"] == "m"


def test_check_available_ref_null_catalog(reg):
    reg.reference.write_text("null")
    assert dl.check_available_ref(log=reg.log) == {}


def test_check_available_ref_fetches_missing_catalog(reg, monkeypatch):
    monkeypatch.setattr(dl, "update_available_ref",
                        lambda log=None: reg.set_catalog({"k1": {"url": "u", "description": "d1"}}))
    assert dl.check_available_ref(log=reg.log) == {"k1": {"description": "d1"}}


def test_update_available_ref_writes_catalog_path(reg):
    dl.update_available_ref(log=reg.log)
    assert reg.calls[0][1] == str(reg.reference)
    assert reg.calls[0][0].endswith("/data/reference.json")


# ---------------------------------------------------------------- get_path


def test_get_path_found_and_missing_on_disk(reg):
    f = reg.data / "c.txt"
    f.write_bytes(b"x")
    dl.update_record("downloaded", "c", "local_path", value=str(f), log=reg.log)
    assert dl.get_path("c", log=reg.log) == str(f)
    f.unlink()
    assert dl.get_path("c", log=reg.log) is False
    # a missing file is not a missing record: no KeyError
    assert dl.get_path("c", log=reg.log, raise_on_missing=True) is False


def test_get_path_reads_only_and_handles_bad_entries(reg):
    assert dl.get_path("x", log=reg.log) is False
    assert not reg.config.exists()  # a lookup does not write the registry
    reg.config.write_text(json.dumps({"downloaded": {"s": "str", "e": {"description": "no path"}}}))
    for key in ("s", "e"):
        assert dl.get_path(key, log=reg.log) is False
        with pytest.raises(KeyError):
            dl.get_path(key, log=reg.log, raise_on_missing=True)


def test_get_path_corrupt_config(reg):
    reg.config.write_text("{oops")
    assert dl.get_path("x", log=reg.log) is False
    with pytest.raises(json.JSONDecodeError):
        dl.get_path("x", log=reg.log, raise_on_missing=True)


# ---------------------------------------------------------------- download_ref


def test_download_ref_unknown_keyword(reg):
    reg.set_catalog({"r1": {"url": "http://x.org/r1.txt"}})
    assert dl.download_ref("nope", log=reg.log) is None
    assert reg.calls == []
    assert not reg.config.exists()


def test_download_ref_default_dir_md5_ok_and_record(reg):
    reg.set_catalog({"r1": {"url": "http://x.org/dir/r1.txt", "md5sum": MD5_ABC, "description": "D"}})
    out = dl.download_ref("r1", log=reg.log)
    expected = os.path.join(str(reg.data) + "/", "r1.txt")
    assert out == expected
    assert Path(expected).read_bytes() == b"abc"
    assert reg.calls == [("http://x.org/dir/r1.txt", expected)]
    assert reg.cfg()["downloaded"]["r1"] == {
        "local_path": expected,
        "url": "http://x.org/dir/r1.txt",
        "md5sum": MD5_ABC,
        "description": "D",
        "source": "catalog",
        "kind": "ref",
    }


def test_download_ref_creates_missing_default_dir(reg):
    newdir = reg.tmp / "fresh"
    settings.options.paths["data_directory"] = str(newdir) + "/"
    reg.set_catalog({"r1": {"url": "http://x.org/r1.txt"}})
    assert dl.download_ref("r1", log=reg.log) == str(newdir / "r1.txt")
    assert newdir.is_dir()


def test_download_ref_md5_mismatch_leaves_no_record(reg):
    reg.set_catalog({"r1": {"url": "http://x.org/r1.txt", "md5": "0" * 32}})
    assert dl.download_ref("r1", directory=str(reg.data), log=reg.log) is None
    # the bad file is moved aside, so a scan cannot register it and a retry downloads again
    assert not (reg.data / "r1.txt").exists()
    assert (reg.data / "r1.txt.md5_failed").read_bytes() == b"abc"
    assert not reg.config.exists() or "r1" not in reg.cfg().get("downloaded", {})
    dl.scan_downloaded_files(log=reg.log, directory=str(reg.data))
    assert "r1" not in reg.cfg().get("downloaded", {})


def test_download_ref_md5_failure_then_good_retry(reg):
    import hashlib
    reg.set_catalog({"r1": {"url": "http://x.org/r1.txt", "md5": "0" * 32}})
    assert dl.download_ref("r1", directory=str(reg.data), log=reg.log) is None
    reg.set_catalog({"r1": {"url": "http://x.org/r1.txt", "md5": hashlib.md5(b"abc").hexdigest()}})
    assert dl.download_ref("r1", directory=str(reg.data), log=reg.log) == str(reg.data / "r1.txt")
    assert len(reg.calls) == 2  # the retry fetched the file again instead of re-checking the bad one


def test_download_ref_catalog_local_filename_keeps_builds_apart(reg):
    url = "http://x.org/b{}/00-All.vcf.gz"
    reg.set_catalog({f"db{b}": {"url": url.format(b), "local_filename": f"00-All.hg{b}.vcf.gz"} for b in (19, 38)})
    p19 = dl.download_ref("db19", directory=str(reg.data), log=reg.log)
    p38 = dl.download_ref("db38", directory=str(reg.data), log=reg.log)
    assert (p19, p38) == (str(reg.data / "00-All.hg19.vcf.gz"), str(reg.data / "00-All.hg38.vcf.gz"))
    assert len(reg.calls) == 2


def test_shipped_catalog_local_filenames_are_unique():
    import json
    from importlib.resources import files
    catalog = json.loads(files("gwaslab_agent").joinpath("data/reference.json").read_text(encoding="utf-8"))
    names = [r.get("local_filename") or dl.url_to_local_file_name(None, r["url"], 0)[0]
             for r in catalog.values() if isinstance(r, dict) and r.get("url")]
    dup = {n for n in names if names.count(n) > 1}
    assert not dup, dup


def test_download_ref_tbi_for_vcf_not_named_vcf_gz(reg):
    reg.set_catalog({"g": {"url": "http://x.org/GCF_1.25.gz", "tbi": {"url": "http://x.org/GCF_1.25.gz.tbi"}}})
    out = dl.download_ref("g", directory=str(reg.data), log=reg.log)
    assert (reg.data / "GCF_1.25.gz.tbi").exists()
    assert reg.cfg()["downloaded"]["g"]["tbi"]["local_path"] == out + ".tbi"


def test_download_ref_existing_file_and_overwrite(reg):
    reg.set_catalog({"r1": {"url": "http://x.org/r1.txt"}})
    (reg.data / "r1.txt").write_bytes(b"old")
    dl.download_ref("r1", directory=str(reg.data), log=reg.log)
    assert reg.calls == []
    assert (reg.data / "r1.txt").read_bytes() == b"old"
    dl.download_ref("r1", directory=str(reg.data), overwrite=True, log=reg.log)
    assert len(reg.calls) == 1
    assert (reg.data / "r1.txt").read_bytes() == b"abc"


def test_download_ref_custom_local_filename(reg):
    reg.set_catalog({"r1": {"url": "http://x.org/r1.txt"}})
    out = dl.download_ref("r1", directory=str(reg.data), local_filename="mine.txt", log=reg.log)
    assert out == str(reg.data / "mine.txt")
    assert reg.cfg()["downloaded"]["r1"]["local_path"] == out


def test_download_ref_vcf_with_tbi(reg):
    reg.set_catalog({"v": {"url": "http://x.org/v.vcf.gz", "tbi": {"url": "http://x.org/v.vcf.gz.tbi"}}})
    out = dl.download_ref("v", directory=str(reg.data), log=reg.log)
    assert out == str(reg.data / "v.vcf.gz")
    rec = reg.cfg()["downloaded"]["v"]
    assert rec["tbi"] == {"local_path": out + ".tbi", "url": "http://x.org/v.vcf.gz.tbi"}
    assert (reg.data / "v.vcf.gz.tbi").exists()
    # second call with overwrite: both files fetched again
    reg.calls.clear()
    dl.download_ref("v", directory=str(reg.data), overwrite=True, log=reg.log)
    assert [c[1] for c in reg.calls] == [out, out + ".tbi"]
    # existing files without overwrite: nothing fetched
    reg.calls.clear()
    dl.download_ref("v", directory=str(reg.data), log=reg.log)
    assert reg.calls == []


def test_download_ref_tbi_failure_is_tolerated(reg, monkeypatch):
    reg.set_catalog({"v": {"url": "http://x.org/v.vcf.gz", "tbi": {"url": "http://x.org/v.vcf.gz.tbi"}}})
    real = dl.stream_download

    def flaky(url, output_path, **kw):
        if url.endswith(".tbi"):
            raise OSError("network down")
        return real(url, output_path, **kw)

    monkeypatch.setattr(dl, "stream_download", flaky)
    out = dl.download_ref("v", directory=str(reg.data), log=reg.log)
    assert out == str(reg.data / "v.vcf.gz")
    assert "local_path" not in reg.cfg()["downloaded"]["v"]["tbi"]


def test_download_ref_fasta_gz_is_decompressed(reg):
    reg.set_catalog({"fa": {"url": "http://x.org/ref/fa_demo.fa.gz"}})
    out = dl.download_ref("fa", directory=str(reg.data), log=reg.log)
    assert out == str(reg.data / "fa_demo.fa")  # the same path the registry and later calls give
    assert (reg.data / "fa_demo.fa").read_bytes() == b">chr1\nACGT\n"
    # the registry points at the decompressed file
    assert reg.cfg()["downloaded"]["fa"]["local_path"] == str(reg.data / "fa_demo.fa")


def test_download_ref_bad_gzip_keeps_gz_record(reg):
    reg.set_catalog({"fa": {"url": "http://x.org/bad.fasta.gz"}})  # fake writes b"abc", not gzip
    out = dl.download_ref("fa", directory=str(reg.data), log=reg.log)
    assert reg.cfg()["downloaded"]["fa"]["local_path"] == out == str(reg.data / "bad.fasta.gz")


# ---------------------------------------------------------------- md5 helper


def test_check_file_integrity(reg):
    f = reg.data / "m.txt"
    f.write_bytes(b"abc")
    assert dl.check_file_integrity(str(f), MD5_ABC, reg.log) == 1
    assert dl.check_file_integrity(str(f), MD5_ABC.upper(), reg.log) == 0
    assert dl.check_file_integrity(str(f), "d41d8cd98f00b204e9800998ecf8427e", reg.log) == 0


# ---------------------------------------------------------------- update_record


def test_update_record_nested_and_overwrites_non_dict(reg):
    dl.update_record("downloaded", "k", "tbi", "local_path", value="/p.tbi", log=reg.log)
    assert reg.cfg() == {"downloaded": {"k": {"tbi": {"local_path": "/p.tbi"}}}}
    dl.update_record("downloaded", "k", "local_path", value="/p", log=reg.log)
    assert reg.cfg()["downloaded"]["k"] == {"tbi": {"local_path": "/p.tbi"}, "local_path": "/p"}
    # a non-dict intermediate is replaced by a dict
    dl.update_record("downloaded", "k", "tbi", "x", value=1, log=reg.log)
    dl.update_record("downloaded", "k", "local_path", "y", value=2, log=reg.log)
    assert reg.cfg()["downloaded"]["k"]["local_path"] == {"y": 2}
    assert reg.cfg()["downloaded"]["k"]["tbi"] == {"local_path": "/p.tbi", "x": 1}


def test_update_record_on_corrupt_config_restarts(reg):
    reg.config.write_text("garbage")
    dl.update_record("downloaded", "k", "local_path", value="/p")
    assert reg.cfg() == {"downloaded": {"k": {"local_path": "/p"}}}


# ---------------------------------------------------------------- add / remove local data


def test_add_local_data_full_record(reg):
    f = reg.data / "my.vcf.gz"
    f.write_bytes(b"x")
    tbi = reg.data / "my.vcf.gz.tbi"
    tbi.write_bytes(b"i")
    csi = reg.data / "my.vcf.gz.csi"
    csi.write_bytes(b"c")
    ok = dl.add_local_data("mine", str(f), format="vcf", description="D", md5sum="m",
                           suggested_use="S", tbi=str(tbi), csi=str(csi), log=reg.log)
    assert ok is True
    assert reg.cfg()["downloaded"]["mine"] == {
        "local_path": str(f),
        "description": "D",
        "suggested_use": "S",
        "md5sum": "m",
        "format": "vcf",
        "source": "local",
        "kind": "ref",
        "tbi": {"local_path": str(tbi)},
        "csi": {"local_path": str(csi)},
    }
    assert dl.get_path("mine", log=reg.log) == str(f)


def test_add_local_data_missing_file_and_missing_index(reg):
    assert dl.add_local_data("x", str(reg.data / "nope.txt"), log=reg.log) is False
    assert not reg.config.exists()
    f = reg.data / "y.txt"
    f.write_bytes(b"x")
    assert dl.add_local_data("y", str(f), tbi=str(reg.data / "no.tbi"), log=reg.log) is True
    assert "tbi" not in reg.cfg()["downloaded"]["y"]


def test_add_local_data_relative_path_made_absolute(reg, monkeypatch):
    (reg.data / "rel.txt").write_bytes(b"x")
    monkeypatch.chdir(reg.data)
    dl.add_local_data("rel", "rel.txt", log=reg.log)
    assert reg.cfg()["downloaded"]["rel"]["local_path"] == str((reg.data / "rel.txt").resolve())


def test_add_local_data_same_keyword_merges(reg):
    a = reg.data / "a.txt"
    a.write_bytes(b"x")
    b = reg.data / "b.txt"
    b.write_bytes(b"x")
    tbi = reg.data / "a.tbi"
    tbi.write_bytes(b"i")
    dl.add_local_data("k", str(a), description="first", tbi=str(tbi), log=reg.log)
    dl.add_local_data("k", str(b), log=reg.log)
    rec = reg.cfg()["downloaded"]["k"]
    # collision: the second call wins for local_path and overwrites description with None,
    # while the old tbi sidecar is kept by the deep merge
    assert rec["local_path"] == str(b)
    assert rec["description"] is None
    assert rec["tbi"] == {"local_path": str(tbi)}


def test_remove_local_record_keeps_file_by_default(reg):
    f = reg.data / "a.txt"
    f.write_bytes(b"x")
    dl.add_local_data("a", str(f), log=reg.log)
    assert dl.remove_local_record("a", log=reg.log) is True
    assert reg.cfg() == {"downloaded": {}}
    assert f.exists()


def test_remove_local_record_delete_file_and_tbi(reg):
    f = reg.data / "a.vcf.gz"
    f.write_bytes(b"x")
    tbi = reg.data / "a.vcf.gz.tbi"
    tbi.write_bytes(b"i")
    other = reg.data / "o.txt"
    other.write_bytes(b"x")
    dl.add_local_data("a", str(f), tbi=str(tbi), log=reg.log)
    dl.add_local_data("o", str(other), log=reg.log)
    dl.remove_file("a", log=reg.log)
    assert not f.exists() and not tbi.exists()
    assert list(reg.cfg()["downloaded"]) == ["o"]
    assert other.exists()


def test_remove_local_record_delete_when_file_already_gone(reg):
    f = reg.data / "a.txt"
    f.write_bytes(b"x")
    dl.add_local_data("a", str(f), log=reg.log)
    f.unlink()
    assert dl.remove_local_record("a", delete_file=True, log=reg.log) is True
    assert reg.cfg() == {"downloaded": {}}


def test_remove_local_record_errors(reg):
    assert dl.remove_local_record("x", log=reg.log) is False  # no config
    reg.config.write_text(json.dumps({"downloaded": {}}))
    assert dl.remove_local_record("x", log=reg.log) is False  # unknown keyword
    reg.config.write_text(json.dumps({}))
    assert dl.remove_local_record("x", log=reg.log) is False  # no "downloaded"


def test_remove_local_record_write_failure(reg, monkeypatch):
    reg.config.write_text(json.dumps({"downloaded": {"a": {"local_path": "/p"}}}))

    def bad_dump(*a, **k):
        raise TypeError("cannot serialise")

    monkeypatch.setattr(dl.json, "dump", bad_dump)
    assert dl.remove_local_record("a", log=reg.log) is False


# ---------------------------------------------------------------- scan


def _scan_catalog(reg):
    reg.set_catalog({
        "top": {"url": "http://x.org/top.vcf.gz", "description": "T"},
        "deep": {"url": "http://x.org/deep.vcf.gz?dl=1"},  # basename includes the query
        "nested": {"url": "http://x.org/n/nested.txt"},
        "known": {"url": "http://x.org/known.txt"},
    })


def test_scan_non_recursive_registers_only_top_level(reg):
    _scan_catalog(reg)
    (reg.data / "top.vcf.gz").write_bytes(b"x")
    (reg.data / "unmatched.bin").write_bytes(b"x")
    sub = reg.data / "sub" / "deeper"
    sub.mkdir(parents=True)
    (sub / "nested.txt").write_bytes(b"x")
    assert dl.scan_downloaded_files(log=reg.log) is True
    recs = reg.cfg()["downloaded"]
    assert sorted(recs) == ["top"]
    assert recs["top"] == {"url": "http://x.org/top.vcf.gz", "description": "T",
                           "local_path": str(reg.data / "top.vcf.gz"),
                           "source": "catalog", "kind": "ref"}


def test_scan_recursive_finds_nested_and_skips_registered(reg):
    _scan_catalog(reg)
    sub = reg.data / "sub" / "deeper"
    sub.mkdir(parents=True)
    (sub / "nested.txt").write_bytes(b"x")
    known = reg.data / "known.txt"
    known.write_bytes(b"x")
    dl.add_local_data("my_known", str(known), log=reg.log)
    assert dl.scan_downloaded_files(log=reg.log, directory=str(reg.data), recursive=True) is True
    recs = reg.cfg()["downloaded"]
    assert sorted(recs) == ["my_known", "nested"]
    assert recs["nested"]["local_path"] == str(sub / "nested.txt")


def test_scan_skips_registered_tbi_basename(reg):
    reg.set_catalog({"idx": {"url": "http://x.org/a.vcf.gz.tbi"}})
    f = reg.data / "a.vcf.gz"
    f.write_bytes(b"x")
    tbi = reg.data / "a.vcf.gz.tbi"
    tbi.write_bytes(b"i")
    dl.add_local_data("a", str(f), tbi=str(tbi), log=reg.log)
    dl.scan_downloaded_files(log=reg.log)
    assert sorted(reg.cfg()["downloaded"]) == ["a"]


def test_scan_missing_directory_and_listdir_error(reg, monkeypatch):
    assert dl.scan_downloaded_files(log=reg.log, directory=str(reg.tmp / "nope")) is False

    def boom(*a, **k):
        raise PermissionError("denied")

    monkeypatch.setattr(dl, "_iter_scan_files", boom)
    assert dl.scan_downloaded_files(log=reg.log) is False


def test_scan_update_error_is_logged_not_raised(reg, monkeypatch):
    _scan_catalog(reg)
    (reg.data / "top.vcf.gz").write_bytes(b"x")

    def bad(*a, **k):
        raise ValueError("bad")

    monkeypatch.setattr(dl, "update_description", bad)
    assert dl.scan_downloaded_files(log=reg.log) is True


# ---------------------------------------------------------------- url -> filename


@pytest.mark.parametrize("url,expected", [
    ("http://x.org/a/b/file.vcf.gz", ("file.vcf.gz", 0)),
    ("https://www.dropbox.com/s/abc/file.vcf.gz?dl=1", ("file.vcf.gz", 1)),
    ("https://www.dropbox.com/scl/fi/abc/file.vcf.gz?rlkey=k1z9&dl=1", ("file.vcf.gz", 1)),
])
def test_url_to_local_file_name(url, expected):
    assert dl.url_to_local_file_name(None, url, 0) == expected


def test_url_to_local_file_name_custom_name():
    assert dl.url_to_local_file_name("mine.txt", "http://x.org/other.txt", 0) == ("mine.txt", 0)


@pytest.mark.parametrize("query", ["?rlkey=k1&st=xyz&dl=1", "?dl=1", "?rlkey=k1&dl=1", "?dl=1&st=xyz"])
def test_url_to_local_file_name_dropbox_st_param(query):
    url = "https://www.dropbox.com/scl/fi/abc/file.vcf.gz" + query
    assert dl.url_to_local_file_name(None, url, 0) == ("file.vcf.gz", 1)
    assert dl.url_to_local_file_name(None, "https://x.org/a/file.vcf.gz", 0) == ("file.vcf.gz", 0)


def test_download_file_without_path_returns_none(reg):
    assert dl.download_file("http://x.org/a.txt") is None
    assert reg.calls == []


def test_search_local(reg):
    assert dl.search_local(str(reg.data)) is True
    assert dl.search_local(str(reg.data / "nope")) is False


# ---------------------------------------------------------------- check_and_download


def test_check_and_download_uses_existing_record(reg):
    f = reg.data / "e.txt"
    f.write_bytes(b"x")
    dl.add_local_data("e", str(f), log=reg.log)
    reg.set_catalog({"e": {"url": "http://x.org/e.txt"}})
    assert dl.check_and_download("e", log=reg.log) == str(f)
    assert reg.calls == []


def test_check_and_download_downloads_into_default_dir(reg):
    newdir = reg.tmp / "dd"
    settings.options.paths["data_directory"] = str(newdir) + "/"
    reg.set_catalog({"e": {"url": "http://x.org/e.txt"}})
    out = dl.check_and_download("e", log=reg.log)
    assert out == str(newdir / "e.txt")
    assert dl.get_path("e", log=reg.log) == out


def test_check_and_download_unknown_keyword(reg):
    reg.set_catalog({})
    with pytest.raises(RuntimeError, match="Failed to download reference 'zzz'"):
        dl.check_and_download("zzz", log=reg.log)


# ---------------------------------------------------------------- format book


def _book(reg):
    reg.formatbook.write_text(json.dumps({
        "plink": {"meta_data": {"format_name": "PLINK"}, "format_dict": {"SNP": "rsID"}},
        "aaa": {"meta_data": {"format_name": None}},
        "num": {"meta_data": {"format_name": 3}},
        "bare": {},
    }))


def test_list_formats_with_descriptions(reg):
    _book(reg)
    assert dl.list_formats_with_descriptions(log=reg.log, silent=True) == [
        ("aaa", ""), ("bare", ""), ("num", "3"), ("plink", "PLINK"),
    ]
    assert dl.list_formats(log=reg.log) == ["aaa", "bare", "num", "plink"]


def test_check_format(reg):
    _book(reg)
    assert dl.check_format("plink", log=reg.log) == {
        "meta_data": {"format_name": "PLINK"}, "format_dict": {"SNP": "rsID"},
    }
    with pytest.raises(KeyError):
        dl.check_format("unknown_fmt", log=reg.log)


def test_list_formats(reg):
    reg.formatbook.write_text(json.dumps({"zfmt": {}, "afmt": {}}), encoding="utf-8")
    assert dl.list_formats(log=reg.log) == ["afmt", "zfmt"]


def test_download_ref_archive_points_at_extracted_folder(reg):
    import io
    import tarfile

    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tar:
        info = tarfile.TarInfo("eur_w_ld_chr/1.l2.ldscore.gz")
        info.size = 1
        tar.addfile(info, io.BytesIO(b"x"))
    FAKE_CONTENT["http://x.org/ld/eur_w_ld_chr.tar.gz"] = buf.getvalue()
    try:
        reg.set_catalog({"ld": {"url": "http://x.org/ld/eur_w_ld_chr.tar.gz", "extract_dir": "eur_w_ld_chr"}})
        dl.download_ref("ld", directory=str(reg.data), log=reg.log)
    finally:
        del FAKE_CONTENT["http://x.org/ld/eur_w_ld_chr.tar.gz"]
    assert reg.cfg()["downloaded"]["ld"]["local_path"] == str(reg.data / "eur_w_ld_chr") + "/"
    assert (reg.data / "eur_w_ld_chr" / "1.l2.ldscore.gz").exists()


# ---------------------------------------------------------------- read-only data directory
# A registry in a folder GWASLab may not write (a read-only home in an agent sandbox): lookups
# work without creating the lock file; the first change raises a DependencyError naming
# GWASLAB_AGENT_DATA_DIR.

_posix_user = pytest.mark.skipif(
    os.name != "posix" or os.geteuid() == 0, reason="needs POSIX permissions and a non-root user"
)


@pytest.fixture
def readonly_registry(tmp_path, monkeypatch):
    """A registry that records one existing file, in a folder made read-only."""
    home = tmp_path / "home"
    home.mkdir()
    data = tmp_path / "files" / "genes.gtf.gz"
    data.parent.mkdir()
    data.write_bytes(b"gtf")
    config = home / "config.json"
    config.write_text(json.dumps({"downloaded": {"genes_gtf": {"local_path": str(data)}}}))
    monkeypatch.setitem(settings.options.paths, "config", str(config))
    monkeypatch.setitem(settings.options.paths, "data_directory", str(home) + "/")
    home.chmod(stat.S_IRUSR | stat.S_IXUSR)
    yield home, config, data
    home.chmod(stat.S_IRWXU)


@_posix_user
def test_lookup_reads_without_the_lock(readonly_registry):
    home, config, data = readonly_registry
    assert dl.get_path("genes_gtf") == str(data)
    assert dl.get_path("not_registered") is False
    assert not (home / "config.json.lock").exists()


@_posix_user
def test_read_only_transaction_succeeds(readonly_registry):
    with settings.registry_transaction() as registry:
        assert "genes_gtf" in registry["downloaded"]


@_posix_user
def test_change_raises_a_clear_error(readonly_registry):
    home, config, data = readonly_registry
    before = config.read_text()
    with pytest.raises(DependencyError) as info:
        dl.update_record("downloaded", "other", value={"local_path": str(data)})
    message = str(info.value)
    assert "GWASLAB_AGENT_DATA_DIR" in message and str(config) in message
    assert info.value.exit_code == 4
    assert info.value.hint_command.startswith("export GWASLAB_AGENT_DATA_DIR=")
    assert config.read_text() == before


@_posix_user
def test_layout_check_tolerates_a_read_only_data_directory(readonly_registry, monkeypatch):
    home, config, data = readonly_registry
    monkeypatch.setitem(settings.options.paths, "data_directory", str(home / "sub") + "/")
    monkeypatch.setitem(settings.options.paths, "config", str(home / "sub" / "config.json"))
    settings.ensure_user_layout()  # must not raise
    assert dl.get_path("genes_gtf") is False
