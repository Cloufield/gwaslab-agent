"""Precomputed single-study LD retains its sign, order and statistic."""

import numpy as np
import pandas as pd
import pytest

import gwaslab_agent as gl
from gwaslab_agent.analysis import ld_load
from gwaslab_agent.analysis.ld_validation import read_ld_filelist, read_locus_ld
from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.io.formats.matrix import read_matrix


def test_precomputed_ld_declares_statistic_and_mirrors_without_doubling_diagonal(tmp_path):
    variants = pd.DataFrame({
        "SNPID": ["rs1", "rs2"], "CHR": [1, 1], "POS": [101, 103], "EA": ["G", "G"], "NEA": ["A", "A"],
        "BETA": [.2, -.04], "SE": [.03, .05],
    })
    mapping = variants.iloc[::-1].assign(EA=["A", "G"], NEA=["G", "A"])
    mapping = mapping.rename(columns={"SNPID": "rsid", "CHR": "chromosome", "POS": "position",
                                      "NEA": "allele1", "EA": "allele2"})
    path, ld_map = tmp_path / "ld.tsv", tmp_path / "ld.map"
    mapping.to_csv(ld_map, sep="\t", index=False)
    np.savetxt(path, [[1, 0], [.4, 1]], delimiter="\t")
    ss = gl.Sumstats(variants, fmt="gwaslab", build="19", verbose=False)
    args = {"ld_path": str(path), "ld_map_path": str(ld_map), "ld_fmt": "txt",
            "ld_if_add_T": True, "loci": ["rs1"], "out": tmp_path / "export", "verbose": False}
    expected = np.array([[1, -.4], [-.4, 1]])
    for params, declaration in (({}, ""), ({"ld_statistic": "r"}, "r"), ({"ld_if_square": True}, "r2")):
        files = ss.extract_ld_matrix(**args, **params)
        row = pd.read_csv(files["filelist"], sep="\t", keep_default_na=False).iloc[0]
        assert row["LD_STATISTIC"] == declaration
        matrix = expected**2 if declaration == "r2" else expected
        np.testing.assert_allclose(read_matrix(row["LD_R_MATRIX"]), matrix)
    with pytest.raises(UsageError, match="unsquared r"):
        ss.extract_ld_matrix(**args, ld_statistic="r2", ld_if_square=True)


def test_precomputed_ld_reuses_source_and_keeps_previous_filelist(tmp_path, monkeypatch):
    variants = pd.DataFrame({
        "SNPID": ["rs1", "rs2", "rs3", "rs4"], "CHR": [1, 1, 2, 2], "POS": [101, 103, 101, 103],
        "EA": "G", "NEA": "A", "BETA": .2, "SE": .03,
    })
    matrices = {1: np.array([[1, -.4], [-.4, 1]]), 2: np.array([[1, .6], [.6, 1]])}
    for chrom, matrix in matrices.items():
        mapping = variants.loc[variants["CHR"] == chrom].rename(columns={
            "SNPID": "rsid", "CHR": "chromosome", "POS": "position", "NEA": "allele1", "EA": "allele2",
        })
        mapping.to_csv(tmp_path / f"ld{chrom}.map", sep="\t", index=False)
        np.savetxt(tmp_path / f"ld{chrom}.tsv", matrix, delimiter="\t")

    original_open = ld_load.open_precomputed
    opened = []

    def open_source(path, *, map_path, **kwargs):
        opened.append((path, map_path))
        return original_open(path, map_path=map_path, **kwargs)

    monkeypatch.setattr(ld_load, "open_precomputed", open_source)
    study = gl.Sumstats(variants, fmt="gwaslab", build="19", verbose=False)
    args = dict(ld_path=str(tmp_path / "ld@.tsv"), ld_map_path=str(tmp_path / "ld@.map"), ld_fmt="txt",
                out=tmp_path / "export", verbose=False)
    first = study.extract_ld_matrix(**args, loci=["rs1"], ld_statistic="r")["filelist"]
    opened.clear()
    second = study.extract_ld_matrix(**args, loci=["rs1", "rs2", "rs3"], ld_if_square=True)["filelist"]
    assert opened == [(str(tmp_path / f"ld{chrom}.tsv"), str(tmp_path / f"ld{chrom}.map")) for chrom in (1, 2)]
    log = Log(verbose=False)
    old_row = read_ld_filelist(first).iloc[0]
    assert old_row["LD_STATISTIC"] == "r"
    np.testing.assert_allclose(read_locus_ld(old_row, first, log=log).matrix, matrices[1])
    for row, chrom in zip(read_ld_filelist(second).itertuples(), (1, 1, 2), strict=True):
        assert row.LD_STATISTIC == "r2"
        np.testing.assert_allclose(read_matrix(row.LD_R_MATRIX), matrices[chrom]**2)


def test_precomputed_ld_map_keeps_gwaslab_mt_and_counts_unknown_contigs(tmp_path):
    # GWASLab numbering: a map row labelled 25 is MT (not PLINK's XY), like one labelled MT.
    variants = pd.DataFrame({"SNPID": ["m1", "m2"], "CHR": [25, 25], "POS": [101, 103], "EA": ["G", "G"],
                             "NEA": ["A", "A"], "BETA": [.2, -.04], "SE": [.03, .05]})
    mapping = pd.DataFrame({"rsid": ["m1", "m2", "u1"], "chromosome": ["25", "MT", "GL000192.1"],
                            "position": [101, 103, 105], "allele1": ["A", "A", "A"], "allele2": ["G", "G", "G"]})
    path, ld_map = tmp_path / "ld.tsv", tmp_path / "ld.map"
    mapping.to_csv(ld_map, sep="\t", index=False)
    np.savetxt(path, [[1, .3, .1], [.3, 1, .2], [.1, .2, 1]], delimiter="\t")
    ss = gl.Sumstats(variants, fmt="gwaslab", build="19", verbose=False)
    files = ss.extract_ld_matrix(ld_path=str(path), ld_map_path=str(ld_map), ld_fmt="txt", ld_statistic="r",
                                 loci=["m1"], out=tmp_path / "export", verbose=False)
    row = pd.read_csv(files["filelist"], sep="\t", keep_default_na=False).iloc[0]
    np.testing.assert_allclose(read_matrix(row["LD_R_MATRIX"]), [[1, .3], [.3, 1]])
    assert "LD map: 1 row(s) with an unrecognised CHR" in ss.log.log_text
