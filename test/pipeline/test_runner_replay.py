"""Provenance replay reproduces the data exactly (ARCHITECTURE.md §4.9, §5.7, L4).

Each session's step records are written as a pipeline (``history(as_pipeline=...)``) and
run on the original input. Every replayed table must have the same content checksum,
genome build and meta as the original session. The seeded case also round-trips through GSF and replays twice.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
import yaml

from gwaslab_agent.pipeline.outputs import table_checksum
from gwaslab_agent.pipeline.runner import run
from gwaslab_agent.sumstats.sumstats import load_gsf

FIXTURES = Path(__file__).resolve().parents[1]
DIRTY = str(FIXTURES / "raw" / "dirty_sumstats.tsv")
HM3_SMALL = str(FIXTURES / "fixtures" / "hm3_small.tsv")


def _session(path: str, steps, **load_kwargs):
    from gwaslab_agent.api.io import load

    s = load(path, fmt="gwaslab", verbose=False, **load_kwargs)
    for method, kwargs in steps:
        result = getattr(s, method)(verbose=False, **kwargs)
        if result is not None and hasattr(result, "data"):
            s = result
    return s


def _replay(session, raw: str, tmp_path: Path, *, persist_and_repeat: bool = False) -> list[dict]:
    expected_checksum = table_checksum(session)
    if persist_and_repeat:
        gsf = tmp_path / "session.gsf"
        session.save(fmt="gsf", out=str(gsf), verbose=False)
        session = load_gsf(gsf, verbose=False)
        assert table_checksum(session) == expected_checksum, "GSF round trip changed the table"
    steps_yaml = tmp_path / "steps.yaml"
    records = session.history(as_pipeline=steps_yaml)
    session.save(fmt="gsf", out=str(tmp_path / "session_saved.gsf"), verbose=False)
    saved = load_gsf(tmp_path / "session_saved.gsf", verbose=False)  # compared GSF to GSF
    spec = yaml.safe_load(steps_yaml.read_text())
    spec["steps"].append({"op": "io.save", "fmt": "gsf", "out": "${out_dir}/replayed.gsf"})
    steps_yaml.write_text(yaml.safe_dump(spec, sort_keys=False))
    for i in ((1, 2) if persist_and_repeat else (1,)):
        result = run(steps_yaml, inputs={"sumstats": raw}, out_dir=tmp_path / f"replay{i}", verbose=False)
        assert result["checksums"]["sumstats"] == expected_checksum
        _assert_same_build_and_meta(saved, load_gsf(tmp_path / f"replay{i}" / "replayed.gsf", verbose=False))
    return records


#: meta entries that differ between a session and its replay by design (the replay adds io.save)
RUN_META = {"steps"}


def _assert_same_build_and_meta(session, replayed) -> None:
    assert replayed.build == session.build
    a, b = session.meta["gwaslab"], replayed.meta["gwaslab"]
    differ = {k for k in set(a) | set(b) if k not in RUN_META and a.get(k) != b.get(k)}
    assert not differ, {k: (a.get(k), b.get(k)) for k in differ}


CHAINS = {
    "qc": (DIRTY, [
        ("basic_check", {"remove": True, "remove_dup": True}),
        ("fill_data", {"cols": ["Z", "MLOG10P"]}),
        ("sort_coordinate", {}),
    ]),
    "filters": (HM3_SMALL, [
        ("basic_check", {}),
        ("filter_value", {"expr": "P < 0.5"}),
        ("filter_region", {"region": "1:1-100000000"}),
        ("flip_allele_stats", {}),
    ]),
    "seeded": (HM3_SMALL, [
        ("basic_check", {}),
        ("random_variants", {"n_variants": 7, "seed": 3}),
    ]),
}


@pytest.mark.parametrize("chain", sorted(CHAINS))
def test_replay_reproduces_the_session(chain, tmp_path):
    raw, steps = CHAINS[chain]
    session = _session(raw, steps)
    records = _replay(session, raw, tmp_path, persist_and_repeat=chain == "seeded")
    # one record per outermost call, in order, with the explicitly passed parameters
    replayable = [r for r in records if r["op"] != "io.load"]
    assert [r["op"].split(".")[-1] for r in replayable] == [m for m, _ in steps]
    for r, (_, kwargs) in zip(replayable, steps):
        assert {k: v for k, v in r["params"].items() if k != "verbose"} == kwargs


@pytest.mark.parametrize("load_kwargs", [
    {"build": "19"},
    {"build": "38", "other": ["NOTE"], "nrows": 50},
])
def test_replay_keeps_load_parameters(load_kwargs, tmp_path):
    """io.load parameters other than path/fmt travel in the input's ``load`` mapping (§4.4)."""
    session = _session(DIRTY, [("basic_check", {"remove": True})], **load_kwargs)
    _replay(session, DIRTY, tmp_path)
    spec = yaml.safe_load((tmp_path / "steps.yaml").read_text())
    assert spec["inputs"]["sumstats"]["load"] == load_kwargs


def test_seed_is_recorded_and_decides_the_sample(tmp_path):
    a = _session(HM3_SMALL, [("random_variants", {"n_variants": 7, "seed": 3})])
    b = _session(HM3_SMALL, [("random_variants", {"n_variants": 7, "seed": 3})])
    c = _session(HM3_SMALL, [("random_variants", {"n_variants": 7, "seed": 4})])
    assert table_checksum(a) == table_checksum(b) != table_checksum(c)
    record = [r for r in a.history() if r["op"].endswith("random_variants")][-1]
    assert record["params"]["seed"] == 3


def test_numpy_and_pandas_arguments_are_recorded_as_values(tmp_path):
    """A Series and numpy scalars are recorded as lists and numbers, and the replay matches (§4.9)."""
    session = _session(HM3_SMALL, [("basic_check", {})], build="19")
    ids = session.data["SNPID"].iloc[:25]
    session.search(variant_ids=ids, verbose=False)
    session.random_variants(n_variants=np.int64(10), seed=np.int64(5), verbose=False)
    records = _replay(session, HM3_SMALL, tmp_path)
    search, sample = records[-2], records[-1]
    assert search["params"]["variant_ids"] == list(ids) and search["replayable"]
    assert sample["params"]["n_variants"] == 10 and type(sample["params"]["n_variants"]) is int
    assert sample["params"]["seed"] == 5 and sample["replayable"]


def test_unrecordable_argument_stops_the_replay(tmp_path):
    """A value with no plain-data form is recorded by its type; the pipeline stops before that step."""
    session = _session(HM3_SMALL, [("basic_check", {})], build="19")
    session.search(variant_ids=session.data["SNPID"].iloc[:5].to_frame(), verbose=False)
    records = session.history(as_pipeline=tmp_path / "steps.yaml")
    assert records[-1]["params"]["variant_ids"] == "<DataFrame>" and records[-1]["replayable"] is False
    spec = yaml.safe_load((tmp_path / "steps.yaml").read_text())
    assert [s["op"] for s in spec["steps"]] == ["qc.basic_check"]
    assert f"Stopped before step {records[-1]['index']} (ops.search)" in spec["description"]


def test_replay_from_another_directory_writes_into_out_dir(tmp_path, monkeypatch):
    """Path parameters are recorded absolute and ``out`` becomes ``${out_dir}/<name>`` (§4.9)."""
    work = tmp_path / "work"
    work.mkdir()
    monkeypatch.chdir(work)
    (work / "regions.bed").write_text("1\t0\t100000000\n")
    session = _session(HM3_SMALL, [("basic_check", {})], build="19")
    session.get_lead(out="leads.tsv", verbose=False)
    session.filter_region(bed="regions.bed", verbose=False)
    records = session.history(as_pipeline=tmp_path / "steps.yaml")
    assert records[-1]["params"]["bed"] == str(work / "regions.bed")
    assert records[-2]["params"]["out"] == str(work / "leads.tsv")
    other = tmp_path / "other"
    other.mkdir()
    monkeypatch.chdir(other)
    result = run(tmp_path / "steps.yaml", inputs={"sumstats": HM3_SMALL}, out_dir="rep", verbose=False)
    assert result["checksums"]["sumstats"] == table_checksum(session)
    assert (other / "rep" / "leads.tsv").read_text() == (work / "leads.tsv").read_text()
    assert sorted(p.name for p in other.iterdir()) == ["rep"]


def test_in_place_loc_edit_is_not_recorded(tmp_path):
    """Only ``s[...] = ...`` and assigning ``s.data`` record a manual edit; an in-place ``.loc`` edit
    is invisible to the step records, so the replay gives the table without it (documented, §4.9)."""
    session = _session(HM3_SMALL, [("basic_check", {})], build="19")
    unedited = table_checksum(session)
    session.data.loc[session.data.index[0], "BETA"] = 123.0
    assert [r["op"] for r in session.history()] == ["io.load", "qc.basic_check"]
    session.history(as_pipeline=tmp_path / "steps.yaml")
    result = run(tmp_path / "steps.yaml", inputs={"sumstats": HM3_SMALL}, out_dir=tmp_path / "rep", verbose=False)
    assert result["checksums"]["sumstats"] == unedited != table_checksum(session)
    session["BETA"] = session["BETA"] * 1.0  # the recorded way: a manual_edit stops the replay
    last = session.history()[-1]
    assert last["op"] == "manual_edit" and last["replayable"] is False
