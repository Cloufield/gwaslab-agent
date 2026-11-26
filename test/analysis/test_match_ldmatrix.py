"""End-to-end LD generation preserves effect-allele coding and variant order."""

import json
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
import pytest

from _support.cli import checkout_cli_env

import gwaslab_agent as gl
from gwaslab_agent.analysis import match_ldmatrix
from gwaslab_agent.analysis.ld_validation import read_ld_filelist, read_locus_ld
from gwaslab_agent.analysis.match_ldmatrix import tofinemapping_m
from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.common.process import run_process
from gwaslab_agent.io.formats.ld import VariantCorrelation
from gwaslab_agent.io.formats.matrix import read_matrix
from gwaslab_agent.io.ld import write_ld


@pytest.fixture
def multi():
    data = pd.DataFrame({"SNPID": ["rs1", "rs2", "rs3"], "CHR": 1, "POS": [101, 103, 104],
                         "EA": "G", "NEA": "A", "BETA": [.2, -.04, .03], "SE": .03, "P": [1e-12, .2, .3], "N": 1000})
    mapping = {"snpid": "SNPID", "chrom": "CHR", "pos": "POS", "ea": "EA", "nea": "NEA",
               "beta": "BETA", "se": "SE", "p": "P", "n": "N", "build": "19", "verbose": False}
    return gl.SumstatsMulti([gl.Sumstats(data.copy(), **mapping),
                             gl.Sumstats(data.assign(BETA=[.18, -.05, .04]), **mapping)],
                            names=["a", "b"], verbose=False)


@pytest.fixture
def reference():
    variants = pd.DataFrame({"SNPID": ["rs1", "unused", "rs2", "rs3"], "CHR": 1, "POS": [101, 102, 103, 104],
                             "EA": "G", "NEA": "A"})
    dosages = np.tile([
        [0, 0, 0, 1, 1, 1, 2, 2, 2, 0, 1, 2],
        [2, 0, 1, 1, 0, 1, 0, 2, 1, 2, 0, 1],
        [2, 2, 2, 1, 1, 1, 0, 0, 0, 0, 1, 2],
        [0, 1, 2, 0, 1, 2, 0, 1, 2, 0, 2, 2],
    ], (1, 5))
    return variants, dosages


def _check_filelist(filelist, expected):
    files = pd.read_csv(filelist, sep="\t")
    assert files["LD_STATISTIC"].tolist() == ["r", "r"]
    assert files["LD_ALLELE_CODING"].tolist() == ["ea", "ea"]
    for row in files.itertuples():
        assert pd.read_csv(row.LOCUS_SUMSTATS, sep="\t")["SNP"].tolist() == ["rs1", "rs2", "rs3"]
        assert Path(row.SNPID_LIST).read_text().splitlines() == ["rs1", "rs2", "rs3"]
        np.testing.assert_allclose(read_matrix(row.LD_R_MATRIX), expected, atol=1e-6)


def test_ordered_bundles_are_aligned_and_sliced_once(tmp_path, multi, reference):
    variants, dosages = reference
    paths = [tmp_path / f"{study}.zip" for study in ("a", "b")]
    write_ld(paths[0], VariantCorrelation(np.corrcoef(dosages), variants, "r", allele_coding="ea"))
    shuffled = [3, 1, 2, 0]
    flipped = variants.assign(REF=["A", "A", "G", "A"], ALT=["G", "G", "A", "G"])
    ref_counts = 2 - dosages
    ref_counts[2] = dosages[2]
    write_ld(paths[1], VariantCorrelation(np.corrcoef(ref_counts[shuffled]), flipped.iloc[shuffled], "r",
                                          allele_coding="ref"))
    result = multi.calculate_ld_matrix_multi(ld_bundle=paths, loci=["rs1"], out=tmp_path / "out")
    _check_filelist(result["filelist"], np.corrcoef(dosages[[0, 2, 3]]))
    inputs = [tmp_path / f"study{i}.gsf" for i in (1, 2)]
    for study, path in zip(multi.studies, inputs):
        study.save(fmt="gsf", out=path, verbose=False)
    command = run_process(
        [sys.executable, "-m", "gwaslab_agent_cli.main", "analysis", "calculate-ld-matrix-multi",
         "--in", str(inputs[0]), "--in", str(inputs[1]), "--ld-bundle", *map(str, paths),
         "--loci", "rs1", "--out", str(tmp_path / "cli"), "--quiet"],
        env=checkout_cli_env(), timeout=120, merge_stderr=False, check=True,
    )
    _check_filelist(json.loads(command.output)["outputs"]["filelist"], np.corrcoef(dosages[[0, 2, 3]]))
    with pytest.raises(UsageError, match="mutually exclusive"):
        multi.calculate_ld_matrix_multi(ld_bundle=paths, bfile=["unused"], loci=["rs1"])
    with pytest.raises(UsageError, match="requires 2"):
        multi.calculate_ld_matrix_multi(ld_bundle=paths[:1], loci=["rs1"])


def test_legacy_precomputed_map_is_sliced_once(tmp_path, multi, reference):
    variants, dosages = reference
    raw, varmap = tmp_path / "raw.tsv", tmp_path / "variant-map.tsv"
    np.savetxt(raw, np.corrcoef(dosages), delimiter="\t")
    variants.rename(columns={"SNPID": "rsid", "CHR": "chromosome", "POS": "position",
                             "EA": "allele2", "NEA": "allele1"}).to_csv(varmap, sep="\t", index=False)
    filelist, _, _ = tofinemapping_m(multi.data, studies=multi.names, suffixes=multi.suffixes,
                                    ld_paths=[raw, raw], ld_maps=[varmap, varmap], ld_types=["txt", "txt"],
                                    loci=["rs1"], out=tmp_path, log=Log(verbose=False))
    _check_filelist(filelist, np.corrcoef(dosages[[0, 2, 3]]))


def test_multi_export_preserves_old_filelist_and_ld_on_filename_collision(tmp_path, multi, reference):
    variants, dosages = reference
    path = tmp_path / "reference.zip"
    write_ld(path, VariantCorrelation(np.corrcoef(dosages), variants, "r", allele_coding="ea"))
    args = dict(ld_bundle=[path, path], out=tmp_path / "export", verbose=False)
    first = multi.calculate_ld_matrix_multi(**args, loci=["rs2"])["filelist"]
    second = multi.calculate_ld_matrix_multi(**args, loci=["rs1", "rs2"], mode="r2")["filelist"]
    assert first != second
    log = Log(verbose=False)
    expected = np.corrcoef(dosages[[0, 2, 3]])
    for _, row in read_ld_filelist(first).iterrows():
        assert row["LD_STATISTIC"] == "r"
        np.testing.assert_allclose(read_locus_ld(row, first, log=log).matrix, expected)
    for row in read_ld_filelist(second).itertuples():
        assert row.LD_STATISTIC == "r2"
        np.testing.assert_allclose(read_matrix(row.LD_R_MATRIX), expected**2)


def test_shared_ld_bundle_reads_once_and_writes_one_matrix_per_locus(tmp_path, multi, reference):
    variants, dosages = reference
    path = tmp_path / "shared.zip"
    write_ld(path, VariantCorrelation(np.corrcoef(dosages), variants, "r", allele_coding="ea"))
    with (patch.object(match_ldmatrix, "open_precomputed", wraps=match_ldmatrix.open_precomputed) as load,
          patch.object(match_ldmatrix, "aligned_matrix", wraps=match_ldmatrix.aligned_matrix) as align):
        filelist = multi.calculate_ld_matrix_multi(ld_bundle=[str(path), path], loci=["rs1", "rs2"],
                                                   out=tmp_path, verbose=False)["filelist"]
    assert load.call_count == 1
    assert align.call_count == 2
    files = read_ld_filelist(filelist)
    assert files["LD_R_MATRIX"].nunique() == len(list(tmp_path.rglob("*.ld.gz"))) == 2
    expected = np.corrcoef(dosages[[0, 2, 3]])
    for _, rows in files.groupby("LOCUS"):
        assert rows["LD_R_MATRIX"].nunique() == 1
        assert rows["LOCUS_SUMSTATS"].nunique() == 2
        for (_, row), beta in zip(rows.iterrows(), ([.2, -.04, .03], [.18, -.05, .04]), strict=True):
            checked = read_locus_ld(row, filelist, log=Log(verbose=False))
            np.testing.assert_allclose(checked.matrix, expected)
            np.testing.assert_allclose(checked.sumstats["BETA"], beta)


def test_squared_bundle_cannot_be_declared_signed(tmp_path, multi, reference):
    variants, dosages = reference
    path = tmp_path / "squared.zip"
    write_ld(path, VariantCorrelation(np.corrcoef(dosages)**2, variants, "r2", allele_coding="ea"))
    with pytest.raises(InputError, match="cannot be used as signed r"):
        multi.calculate_ld_matrix_multi(ld_bundle=[path, path], loci=["rs1"], out=tmp_path)


def _write_vcf(path, variants, dosages, *, flip):
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=1,length=1000>",
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
    samples = [f"s{index}" for index in range(dosages.shape[1])]
    lines.append("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *samples]))
    calls = np.array(["0/0", "0/1", "1/1"])
    for row, values in zip(variants.itertuples(), dosages):
        ref, alt = row.NEA, row.EA
        if flip and row.SNPID == "rs2":
            ref, alt, values = alt, ref, 2 - values
        lines.append("\t".join(["1", str(row.POS), row.SNPID, ref, alt, ".", "PASS", ".", "GT", *calls[values]]))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


@pytest.fixture
def vcf_paths(tmp_path, reference):
    variants, dosages = reference
    paths = [tmp_path / f"{study}.vcf" for study in ("a", "b")]
    for path, flip in zip(paths, (False, True)):
        _write_vcf(path, variants, dosages, flip=flip)
    return paths


@pytest.mark.extra("pysam")
@pytest.mark.extra("allel")
def test_vcf_ld_keeps_the_sign(tmp_path, multi, reference, vcf_paths):
    result = multi.calculate_ld_matrix_multi(vcf=list(map(str, vcf_paths)), loci=["rs1"], out=tmp_path)
    _check_filelist(result["filelist"], np.corrcoef(reference[1][[0, 2, 3]]))


@pytest.mark.extra("pysam", "allel")
def test_shared_vcf_panel_is_opened_and_aligned_once(tmp_path, multi, reference, vcf_paths):
    with (patch.object(match_ldmatrix, "open_panel", wraps=match_ldmatrix.open_panel) as load,
          patch.object(match_ldmatrix, "aligned_matrix", wraps=match_ldmatrix.aligned_matrix) as align):
        filelist = multi.calculate_ld_matrix_multi(vcf=[str(vcf_paths[0])], loci=["rs1"], out=tmp_path,
                                                   verbose=False)["filelist"]
    assert load.call_count == align.call_count == 1
    assert read_ld_filelist(filelist)["LD_R_MATRIX"].nunique() == 1
    _check_filelist(filelist, np.corrcoef(reference[1][[0, 2, 3]]))


@pytest.mark.parametrize("source,tool", [pytest.param("bfile", "plink", marks=pytest.mark.tool("plink")),
                                         pytest.param("pfile", "plink2", marks=pytest.mark.tool("plink2"))])
def test_plink_ld_uses_the_reported_order_and_flips_once(tmp_path, multi, reference, vcf_paths, source, tool):
    prefixes = []
    for vcf in vcf_paths:
        prefix = str(vcf.with_suffix(""))
        if source == "bfile":
            flags = ["--keep-allele-order", "--make-bed"]
        else:
            flags = ["--make-pgen"]
        run_process([tool, "--vcf", str(vcf), *flags, "--out", prefix], check=True)
        prefixes.append(prefix)
    result = multi.calculate_ld_matrix_multi(**{source: prefixes}, loci=["rs1"], out=tmp_path)
    _check_filelist(result["filelist"], np.corrcoef(reference[1][[0, 2, 3]]))


@pytest.mark.parametrize("source,tool", [pytest.param("bfile", "plink", marks=pytest.mark.tool("plink")),
                                         pytest.param("pfile", "plink2", marks=pytest.mark.tool("plink2"))])
@pytest.mark.parametrize("selection,locus", [(dict(loci=["rs1"]), "rs1"), (dict(loci_chrpos=["1:102"]), "1:102")])
def test_single_plink_uses_effect_allele_and_sumstats_order(tmp_path, multi, reference, vcf_paths, source, tool,
                                                          selection, locus):
    vcf = vcf_paths[1]
    prefix = str(vcf.with_suffix(""))
    flags = ["--keep-allele-order", "--make-bed"] if source == "bfile" else ["--make-pgen"]
    run_process([tool, "--vcf", str(vcf), *flags, "--out", prefix], check=True)
    study = multi.studies[1]
    study.data = study.data.iloc[[2, 0, 1]].reset_index(drop=True)
    files = study.calculate_ld_matrix(**{source: prefix}, **selection, out=tmp_path)
    row = pd.read_csv(files["filelist"], sep="\t").iloc[0]
    assert row["SNPID"] == locus
    assert row["LD_STATISTIC"] == "r"
    assert row["LD_ALLELE_CODING"] == "ea"
    assert Path(row["SNPID_LIST"]).read_text().splitlines() == ["rs3", "rs1", "rs2"]
    np.testing.assert_allclose(read_matrix(row["LD_R_MATRIX"]), np.corrcoef(reference[1][[3, 0, 2]]), atol=1e-6)


@pytest.mark.tool("plink")
def test_coloc_passes_explicit_fill_to_ld_preparation(tmp_path, multi, reference, vcf_paths, monkeypatch):
    from gwaslab_agent.analysis import ld_sources

    prefix = str(vcf_paths[0].with_suffix(""))
    run_process(["plink", "--vcf", str(vcf_paths[0]), "--make-bed", "--out", prefix], check=True)
    matrix = np.corrcoef(reference[1][[0, 2, 3]])
    matrix[0, 1] = matrix[1, 0] = np.nan

    monkeypatch.setattr(ld_sources, "_plink_matrix", lambda *args, **kwargs: (matrix.copy(), ""))
    options = {"bfile": prefix, "loci": ["rs1"], "out_dir": tmp_path / "coloc", "verbose": False}
    with pytest.raises(InputError, match="non-finite"):
        multi.run_coloc_susie(**options)
    result = multi.run_coloc_susie(**options, fillldna=True)
    assert "abf" in result["METHOD"].tolist()
    files = next(options["out_dir"].glob("*.filelist"))
    ld_file = pd.read_csv(files, sep="\t").iloc[0]["LD_R_MATRIX"]
    assert read_matrix(ld_file)[0, 1] == 0
