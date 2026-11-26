"""GSF loading options: ``nrows`` reads only the batches it needs, ``gl.load(species=...)`` on a
GSF, and a multi GSF given to ``gl.load`` (src/gwaslab_agent/io/sumstats/gsf.py, src/gwaslab_agent/api/io.py)."""

import pandas as pd
import pyarrow.parquet as pq
import pytest

import gwaslab_agent as gl
import gwaslab_agent.io.sumstats.gsf as gsf
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.sumstats.sumstats import Sumstats

N, GROUP = 1000, 100  # 10 row groups of 100 rows


def _frame(n=N):
    return pd.DataFrame({
        "SNPID": [f"1:{10 * (i + 1)}" for i in range(n)], "CHR": [1] * n, "POS": [10 * (i + 1) for i in range(n)],
        "EA": ["A"] * n, "NEA": ["G"] * n, "EAF": [0.3] * n, "BETA": [0.001 * i for i in range(n)],
        "SE": [0.05] * n, "P": [(i + 1) / (n + 1) for i in range(n)], "N": [1000] * n,
    })


@pytest.fixture
def gsf_path(tmp_path):
    path = tmp_path / "s.gsf"
    Sumstats(_frame(), fmt="gwaslab", build="19", study="S", verbose=False).save(fmt="gsf", out=str(path),
                                                                                  verbose=False)
    table = pq.read_table(path)  # keeps the schema metadata (GSF meta)
    pq.write_table(table, path, row_group_size=GROUP)
    assert pq.ParquetFile(path).num_row_groups == N // GROUP
    return path


class _CountingDataset:
    """Proxy for the pyarrow dataset that counts the batches the reader pulls."""

    def __init__(self, dataset, counter):
        self._dataset, self._counter = dataset, counter

    def __getattr__(self, name):
        return getattr(self._dataset, name)

    def scanner(self, **kwargs):
        scanner, counter = self._dataset.scanner(**kwargs), self._counter

        class _Scanner:
            projected_schema = scanner.projected_schema

            def to_batches(self):
                for batch in scanner.to_batches():
                    counter.append(batch.num_rows)
                    yield batch

        return _Scanner()


@pytest.fixture
def counted(monkeypatch):
    counter = []
    real = gsf.open_parquet
    monkeypatch.setattr(gsf, "open_parquet", lambda path: _CountingDataset(real(path), counter))
    return counter


def test_read_gsf_nrows_reads_only_first_batches(gsf_path, counted):
    full, _ = gsf.read_gsf(gsf_path, log=Log(verbose=False))
    counted.clear()
    head, meta = gsf.read_gsf(gsf_path, nrows=150, log=Log(verbose=False))
    pd.testing.assert_frame_equal(head, full.head(150))
    assert head["POS"].tolist() == [10 * (i + 1) for i in range(150)]
    assert sum(counted) < N and len(counted) <= 2  # 150 rows: two row groups of 100, not all ten
    assert meta["gwaslab"]["study_name"] == "S"


def test_read_gsf_nrows_after_filter(gsf_path, counted):
    head, _ = gsf.read_gsf(gsf_path, filters="POS > 5000", nrows=3, log=Log(verbose=False))
    assert head["POS"].tolist() == [5010, 5020, 5030]
    assert sum(counted) < N


def test_read_gsf_nrows_zero_and_larger_than_file(gsf_path):
    empty, _ = gsf.read_gsf(gsf_path, nrows=0, log=Log(verbose=False))
    assert len(empty) == 0 and "BETA" in empty.columns
    everything, _ = gsf.read_gsf(gsf_path, nrows=N + 50, log=Log(verbose=False))
    assert everything["POS"].tolist() == [10 * (i + 1) for i in range(N)]


def test_load_nrows_on_gsf(gsf_path, counted):
    s = gl.load(str(gsf_path), nrows=120, verbose=False)
    assert s.data["POS"].tolist() == [10 * (i + 1) for i in range(120)]
    assert s.data["BETA"].tolist() == pytest.approx([0.001 * i for i in range(120)])
    assert sum(counted) < N
    assert [step["op"] for step in s.meta["gwaslab"]["steps"]].count("manual_edit") == 0


def test_load_species_on_gsf_builds_helpers_for_it(tmp_path):
    s = Sumstats(_frame(10), fmt="gwaslab", build="99", verbose=False)
    path = tmp_path / "m.gsf"
    s.meta["gwaslab"]["species"] = None
    s.save(fmt="gsf", out=str(path), verbose=False)
    loaded = gl.load(str(path), species="mouse", verbose=False)
    assert loaded.species == "mouse" and loaded.meta["gwaslab"]["species"] == "mouse"
    assert loaded.chromosomes.species == "mouse"
    assert loaded.mapper.species == "mouse"


def test_load_species_conflicting_with_stored_raises(tmp_path):
    path = tmp_path / "h.gsf"
    Sumstats(_frame(10), fmt="gwaslab", build="19", verbose=False).save(fmt="gsf", out=str(path), verbose=False)
    with pytest.raises(InputError, match="Conflicting"):
        gl.load(str(path), species="mouse", verbose=False)


def test_load_multi_gsf_raises_with_hint(tmp_path):
    a = Sumstats(_frame(10), fmt="gwaslab", build="19", study="A", verbose=False)
    b = Sumstats(_frame(10), fmt="gwaslab", build="19", study="B", verbose=False)
    path = tmp_path / "multi.gsf"
    gl.SumstatsMulti([a, b], verbose=False).to_gsf(str(path), verbose=False)
    with pytest.raises(InputError, match="multi-study GSF") as err:
        gl.load(str(path), verbose=False)
    assert err.value.hint_op == "io.load_multi"
    assert gl.load_multi([str(path)], verbose=False).names == ["A", "B"]
