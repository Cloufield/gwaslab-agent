"""SumstatsMulti: build/species agreement, meta refresh on merge, meta-analysis species,
multi GSF round trip of per-study meta and ops on rebuilt studies (src/gwaslab_agent/sumstats/multi.py)."""

import pandas as pd
import pytest

import gwaslab_agent as gl
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.sumstats.sumstats import Sumstats


def _study(study="A", build="19", species=None, n=6, trait=None, tissue=None):
    frame = pd.DataFrame({
        "SNPID": [f"1:{1_000_000 * (i + 1)}" for i in range(n)], "CHR": [1] * n,
        "POS": [1_000_000 * (i + 1) for i in range(n)],
        "EA": ["A", "C", "G", "A", "C", "T"][:n], "NEA": ["G", "T", "A", "C", "A", "G"][:n],
        "EAF": [0.3] * n, "BETA": [0.1] * n, "SE": [0.05] * n,
        "P": [1e-9, 0.5, 0.2, 0.01, 0.3, 0.4][:n], "N": [1000] * n,
    })
    return Sumstats(frame, fmt="gwaslab", build=build, species=species, study=study, trait=trait,
                    tissue=tissue, verbose=False)


def test_different_known_builds_raise():
    with pytest.raises(InputError, match=r"different genome builds \(A: 19, B: 38\)"):
        gl.SumstatsMulti([_study("A", "19"), _study("B", "38")], verbose=False)


def test_unknown_build_is_ignored():
    m = gl.SumstatsMulti([_study("A", "19"), _study("B", "99")], verbose=False)
    assert m.build == "19"


def test_different_species_raise():
    with pytest.raises(InputError, match=r"different species \(A: homo sapiens, B: mouse\)"):
        gl.SumstatsMulti([_study("A", "99"), _study("B", "99", species="mouse")], verbose=False)


def test_merge_refreshes_meta_from_studies():
    a, b = _study("A", "99"), _study("B", "99")
    m = gl.SumstatsMulti([a, b], verbose=False)
    assert m.build == "99"
    a.set_build(build="19", verbose=False)
    b.set_build(build="19", verbose=False)
    a.meta["gwaslab"].update(trait="height", tissue="Liver")
    b.meta["gwaslab"].update(trait="bmi", tissue="Lung")
    m.merge(verbose=False)
    assert m.build == "19"
    assert m.meta["gwaslab"]["traits"] == ["height", "bmi"]
    assert m.meta["gwaslab"]["tissues"] == ["Liver", "Lung"]


def test_merge_raises_when_studies_diverge_in_build():
    a, b = _study("A", "19"), _study("B", "19")
    m = gl.SumstatsMulti([a, b], verbose=False)
    b.basic_check(verbose=False).liftover(to_build="38", verbose=False)
    assert b._build == "38"
    rows = len(m.data)
    with pytest.raises(InputError, match="different genome builds"):
        m.merge(verbose=False)
    assert len(m.data) == rows


def test_meta_analysis_keeps_species_and_build():
    m = gl.SumstatsMulti([_study("A", "99", species="mouse"), _study("B", "99", species="mouse")], verbose=False)
    assert m.species == "mouse" and m.meta["gwaslab"]["species"] == "mouse"
    result = m.run_meta_analysis(verbose=False)
    assert result.species == "mouse"
    assert result.chromosomes.species == "mouse" and result.mapper.species == "mouse"

    human = gl.SumstatsMulti([_study("A", "19"), _study("B", "19")], verbose=False).run_meta_analysis(verbose=False)
    assert human.species == "homo sapiens" and human._build == "19"


def test_multi_gsf_round_trip_keeps_study_meta(tmp_path):
    a, b = _study("A", "19", n=6), _study("B", "19", n=4)
    m = gl.SumstatsMulti([b, a], names=["first", "second"], verbose=False)
    path = tmp_path / "m.gsf"
    m.to_gsf(str(path), verbose=False)
    back = gl.load_multi([str(path)], verbose=False)
    assert back.names == ["first", "second"]
    assert [s.meta["gwaslab"]["study_name"] for s in back.studies] == ["B", "A"]
    assert [s._build for s in back.studies] == ["19", "19"]
    assert [s.meta["gwaslab"]["genome_build"] for s in back.studies] == ["19", "19"]
    assert [len(s.data) for s in back.studies] == [4, 6]
    assert back.build == "19"


def test_studies_rebuilt_from_multi_gsf_support_ops(tmp_path):
    m = gl.SumstatsMulti([_study("A", "19", n=3), _study("B", "19", n=3)], verbose=False)
    path = tmp_path / "m.gsf"
    m.to_gsf(str(path), verbose=False)
    study = gl.load_multi([str(path)], verbose=False).studies[0]
    assert study._tracking is True and study.mapper.build == "19"
    study.basic_check(verbose=False)
    study.liftover(to_build="38", verbose=False)
    assert study._build == "38" and study.mapper.build == "38"
    direct = _study("A", "19", n=3).basic_check(verbose=False)
    direct.liftover(to_build="38", verbose=False)  # same study built in memory: same positions
    assert study.data["POS"].tolist() == direct.data["POS"].tolist()
    assert study.data["POS"].tolist() != [1_000_000, 2_000_000, 3_000_000]
    study.data = study.data.head(1)
    assert study.meta["gwaslab"]["steps"][-1]["op"] == "manual_edit"


def test_merge_after_gsf_reload_starts_from_saved_table(tmp_path):
    m = gl.SumstatsMulti([_study("A", "19"), _study("B", "19")], verbose=False)
    m.filter_value_multi(expr="P_1 < 0.05", verbose=False)
    path = tmp_path / "f.gsf"
    m.to_gsf(str(path), verbose=False)
    m.merge(verbose=False)
    assert len(m.data) == 6  # in memory: re-merged from the component studies
    back = gl.load_multi([str(path)], verbose=False)
    back.merge(verbose=False)
    assert back.data["POS"].tolist() == [1_000_000, 4_000_000]  # P_1 < 0.05: P = 1e-9 and 0.01


def test_copy_shares_component_studies():
    m = gl.SumstatsMulti([_study("A", "19"), _study("B", "19")], verbose=False)
    c = m.copy()
    assert c.studies is not m.studies and all(x is y for x, y in zip(c.studies, m.studies))
    c.filter_value_multi(expr="P_1 < 0.05", verbose=False)
    assert len(m.data) == 6 and len(c.data) == 2
