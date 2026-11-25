"""Provenance replay reproduces the data exactly (ARCHITECTURE.md §4.9, §5.7, L4).

Each session's step records are written as a pipeline (``history(as_pipeline=...)``) and
run on the original input. Every replayed table must have the same content checksum as
the original session. The seeded case also round-trips through GSF and replays twice.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from gwaslab.pipeline.outputs import table_checksum
from gwaslab.pipeline.runner import run

FIXTURES = Path(__file__).resolve().parents[1]
DIRTY = str(FIXTURES / "raw" / "dirty_sumstats.tsv")
HM3_SMALL = str(FIXTURES / "fixtures" / "hm3_small.tsv")


def _session(path: str, steps, **load_kwargs):
    from gwaslab.api.io import load

    s = load(path, fmt="gwaslab", verbose=False, **load_kwargs)
    for method, kwargs in steps:
        result = getattr(s, method)(verbose=False, **kwargs)
        if result is not None and hasattr(result, "data"):
            s = result
    return s


def _replay(session, raw: str, tmp_path: Path, *, persist_and_repeat: bool = False) -> list[dict]:
    expected_checksum = table_checksum(session)
    if persist_and_repeat:
        from gwaslab.sumstats.sumstats import load_gsf

        gsf = tmp_path / "session.gsf"
        session.save(fmt="gsf", out=str(gsf), verbose=False)
        session = load_gsf(gsf, verbose=False)
        assert table_checksum(session) == expected_checksum, "GSF round trip changed the table"
    steps_yaml = tmp_path / "steps.yaml"
    records = session.history(as_pipeline=steps_yaml)
    for i in ((1, 2) if persist_and_repeat else (1,)):
        result = run(steps_yaml, inputs={"sumstats": raw}, out_dir=tmp_path / f"replay{i}", verbose=False)
        assert result["checksums"]["sumstats"] == expected_checksum
    return records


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
    import yaml

    spec = yaml.safe_load((tmp_path / "steps.yaml").read_text())
    assert spec["inputs"]["sumstats"]["load"] == load_kwargs


def test_seed_is_recorded_and_decides_the_sample(tmp_path):
    a = _session(HM3_SMALL, [("random_variants", {"n_variants": 7, "seed": 3})])
    b = _session(HM3_SMALL, [("random_variants", {"n_variants": 7, "seed": 3})])
    c = _session(HM3_SMALL, [("random_variants", {"n_variants": 7, "seed": 4})])
    assert table_checksum(a) == table_checksum(b) != table_checksum(c)
    record = [r for r in a.history() if r["op"].endswith("random_variants")][-1]
    assert record["params"]["seed"] == 3
