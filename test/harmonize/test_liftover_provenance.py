"""Liftover step records name the chain file read and its fingerprint (ARCHITECTURE.md §4.9)."""

import hashlib
import json
from pathlib import Path

import pandas as pd
import pytest

import gwaslab_agent as gl
from gwaslab_agent import Sumstats
from gwaslab_agent.common.history import as_pipeline
from gwaslab_agent.schema import status

BUNDLED = Path(gl.__file__).resolve().parent / "data" / "chains" / "hg19ToHg38.over.chain.gz"


def _blake2b(path):
    """blake2b-128 of the size, the first MB and the last MB (non-overlapping) of the file."""
    data = Path(path).read_bytes()
    chunk = 1 << 20
    h = hashlib.blake2b(str(len(data)).encode(), digest_size=16)
    h.update(data[:chunk])
    if len(data) > chunk:
        h.update(data[max(len(data) - chunk, chunk):])
    return h.hexdigest()


def _study(positions=(752566,)):
    # rs3094315: chr1:752566 on GRCh37, chr1:817186 on GRCh38 (dbSNP)
    frame = pd.DataFrame({"CHR": 1, "POS": list(positions), "EA": "G", "NEA": "A"})
    study = Sumstats(frame, fmt="gwaslab", build="19", verbose=False)
    study["STATUS"] = status.set(status.new(study.data.index), build=status.build_value("19"), chr="valid",
                                 pos="valid", align="match", panel="found")
    return study


def _liftover_record(study):
    return next(r for r in study.history() if r["op"] == "harmonize.liftover")


def test_bundled_chain_is_recorded_with_its_fingerprint(tmp_path):
    study = _study()
    study.liftover(to_build="38", verbose=False)
    assert study.data["POS"].tolist() == [817186]
    record = _liftover_record(study)
    assert record["inputs"]["chain_path"] == {"path": str(BUNDLED), "blake2b": _blake2b(BUNDLED)}
    assert len(record["inputs"]["chain_path"]["blake2b"]) == 32
    # the chosen chain is provenance, not a parameter: a replay chooses the chain again
    assert record["params"] == {"to_build": "38", "verbose": False}
    assert as_pipeline([record])["steps"] == [{"op": "harmonize.liftover", "to_build": "38"}]
    assert json.loads(json.dumps(record)) == record

    out = tmp_path / "lifted.gsf"
    study.save(fmt="gsf", out=out, verbose=False)
    loaded = gl.load(out, fmt="gsf", verbose=False)
    assert _liftover_record(loaded)["inputs"] == record["inputs"]


def test_explicit_and_bridge_chains_are_recorded(tmp_path, monkeypatch):
    chain = tmp_path / "explicit.chain"
    chain.write_text("chain 100 chr1 1000000 + 752000 753000 chr1 1000000 + 817000 818000 1\n1000\n")
    bridge = tmp_path / "bridge.chain"
    bridge.write_text("chain 200 chr1 1000000 + 0 4 chr1 1000000 + 60 64 1\n4\n")
    monkeypatch.setattr("gwaslab_agent.harmonize.liftover.get_bridge_chain", lambda *, log: bridge)
    study = _study([752566, 3])
    study.liftover(to_build="38", chain_path=chain, bridge_chain=True, verbose=False)
    # 752566 - 752000 + 817000 = 817566; 3 is outside the primary chain, the bridge gives 63
    assert sorted(study.data["POS"].tolist()) == [63, 817566]
    inputs = _liftover_record(study)["inputs"]
    assert inputs["chain_path"] == {"path": str(chain), "blake2b": _blake2b(chain)}
    assert inputs["bridge_chain_path"] == {"path": str(bridge), "blake2b": _blake2b(bridge)}


class _RefUser:
    def __init__(self) -> None:
        self.data = pd.DataFrame({"CHR": [1]})
        self.meta: dict = {}

    from gwaslab_agent.common.registry import op as _op

    @_op(group="harmonize", input="sumstats", output="sumstats")
    def use_ref(self, ref_name: str = "demo") -> "_RefUser":
        """Resolve a registry reference by name."""
        from gwaslab_agent.common.log import Log
        from gwaslab_agent.harmonize.steps import resolve_reference

        resolve_reference(None, ref_name, log=Log(verbose=False))
        return self


def test_registry_reference_is_recorded_with_its_fingerprint(tmp_path, monkeypatch):
    """A reference chosen by registry name is recorded under ``inputs.ref_path``; an explicit
    ``ref_path`` is a parameter already and is not recorded again."""
    import gwaslab_agent.reference.download as download
    from gwaslab_agent.harmonize.steps import resolve_reference

    ref = tmp_path / "demo.fa"
    ref.write_text(">1\nACGT\n")
    monkeypatch.setattr(download, "get_path", lambda name, **kw: ref)
    obj = _RefUser().use_ref(ref_name="demo")
    (step,) = obj.meta["gwaslab"]["steps"]
    assert step["inputs"] == {"ref_path": {"path": str(ref), "blake2b": _blake2b(ref)}}
    assert resolve_reference(str(ref), None, log=None) == str(ref)  # explicit path: unchanged
