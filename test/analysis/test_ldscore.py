"""``compute_ld_scores`` on synthetic PLINK panels against brute-force LD scores."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from _support.cli import checkout_cli_env
from _support.ldsc_l2_reference import (
    brute_force_l2,
    cts_bin,
    gene_set_intervals,
    make_annot,
    snp_filter,
    standardize,
    write_bed,
)
from gwaslab_agent.analysis.ldscore import compute_ld_scores, make_ld_annotations
from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.extension.ldsc import ldsc_parse

pytestmark = pytest.mark.extra("pgenlib")

N_SAMPLES = 120


def _calls(rng, m):
    calls = rng.binomial(2, rng.uniform(0.01, 0.5, m)[:, None], (m, N_SAMPLES)).astype(np.int8)
    for j in range(1, m):
        copy = rng.random(N_SAMPLES) < 0.7
        calls[j, copy] = calls[j - 1, copy]
    calls[rng.random(calls.shape) < 0.02] = -9
    calls[::37] = 0  # monomorphic SNPs are dropped
    return calls


@pytest.fixture(scope="module")
def panel(tmp_path_factory):
    """Chromosomes 1 and 2 in one fileset, and the same SNPs as one fileset per chromosome."""
    rng = np.random.default_rng(20261207)
    root = tmp_path_factory.mktemp("ldscore")
    chroms = {}
    for chrom, m in (("1", 260), ("2", 190)):
        pos = np.cumsum(rng.integers(50, 4000, m))
        chroms[chrom] = dict(calls=_calls(rng, m), pos=pos, cm=pos / 1e6,
                             ids=np.array([f"rs{chrom}_{i}" for i in range(m)]))
        write_bed(root / f"split.{chrom}", chroms[chrom]["calls"], chrom, chroms[chrom]["ids"],
                  chroms[chrom]["pos"], chroms[chrom]["cm"])
    write_bed(root / "joint", np.vstack([c["calls"] for c in chroms.values()]),
              np.concatenate([[k] * len(c["ids"]) for k, c in chroms.items()]),
              np.concatenate([c["ids"] for c in chroms.values()]),
              np.concatenate([c["pos"] for c in chroms.values()]),
              np.concatenate([c["cm"] for c in chroms.values()]))
    return root, chroms


def _expected(chrom, *, coord, max_dist, samples=None, snps=None, maf=0.0, annot=None):
    """LD scores, M and M_5_50 from the LDSC reference port and brute force."""
    calls = chrom["calls"] if snps is None else chrom["calls"][snps]
    calls = calls if samples is None else calls[:, samples]
    upstream = np.where(calls < 0, 9, calls).T
    keep, freq = snp_filter(upstream, maf_min=maf)
    x = standardize(upstream[:, keep])
    coords = (chrom[coord] if snps is None else chrom[coord][snps])[keep]
    annot = None if annot is None else (annot if snps is None else annot[snps])[keep]
    scores = brute_force_l2(x, coords, max_dist, annot)
    common = np.minimum(freq, 1 - freq) > 0.05
    a = np.ones((len(keep), 1)) if annot is None else annot
    ids = chrom["ids"] if snps is None else chrom["ids"][snps]
    return ids[keep], scores, a.sum(axis=0), a[common].sum(axis=0)


def _read_m(prefix, suffix):
    return np.array([float(v) for v in open(prefix + suffix).read().split()])


@pytest.mark.parametrize("fileset", ["joint", "split.@"])
def test_ld_scores_match_brute_force_per_chromosome(panel, fileset):
    root, chroms = panel
    out = str(root / f"out_{fileset.replace('.@', '')}" / "panel.")
    table = compute_ld_scores(str(root / fileset), out=out, window_kb=20, log=Log(verbose=False))
    for name, chrom in chroms.items():
        ids, expected, m, m_5_50 = _expected(chrom, coord="pos", max_dist=20_000)
        got = table[table["CHR"] == name]
        assert list(got["SNP"]) == list(ids)
        np.testing.assert_allclose(got["L2"], expected[:, 0], rtol=0, atol=1e-9)
        written = pd.read_csv(f"{out}{name}.l2.ldscore.gz", sep="\t")
        assert list(written.columns) == ["CHR", "SNP", "BP", "L2"]
        np.testing.assert_allclose(written["L2"], expected[:, 0], rtol=0, atol=5e-4)
        assert np.array_equal(_read_m(f"{out}{name}", ".l2.M"), m)
        assert np.array_equal(_read_m(f"{out}{name}", ".l2.M_5_50"), m_5_50)
    # The LDSC readers of estimate_h2_by_ldsc read every chromosome back.
    back = ldsc_parse.ldscore(out, 22)
    assert len(back) == len(table)
    assert ldsc_parse.M(out, 22)[0] == sum(_expected(c, coord="pos", max_dist=20_000)[2][0] for c in chroms.values())


def test_filters_annotations_and_cm_window(panel):
    root, chroms = panel
    chrom = chroms["1"]
    rng = np.random.default_rng(7)
    samples = np.sort(rng.choice(N_SAMPLES, 90, replace=False))
    snps = np.sort(rng.choice(len(chrom["ids"]), 200, replace=False))
    (root / "keep.txt").write_text("".join(f"f{i} s{i}\n" for i in samples))
    (root / "extract.txt").write_text("\n".join(chrom["ids"][snps]) + "\n")
    printed = chrom["ids"][snps][::3]
    (root / "print.txt").write_text("\n".join(printed) + "\n")
    annot = np.column_stack([rng.binomial(1, 0.3, len(chrom["ids"])), rng.random(len(chrom["ids"]))])
    pd.DataFrame({"CHR": 1, "BP": chrom["pos"], "SNP": chrom["ids"], "CM": chrom["cm"],
                  "coding": annot[:, 0], "score": annot[:, 1]}).to_csv(root / "split.1.annot.gz", sep="\t", index=False)
    pd.DataFrame(annot, columns=["coding", "score"]).to_csv(root / "thin.1.annot", sep="\t", index=False)

    ids, expected, m, m_5_50 = _expected(chrom, coord="cm", max_dist=0.01, samples=samples, snps=snps,
                                         maf=0.05, annot=annot)
    common = dict(window_cm=0.01, keep=str(root / "keep.txt"), extract=str(root / "extract.txt"), maf=0.05,
                  log=Log(verbose=False))
    full = compute_ld_scores(str(root / "split.1"), annot=str(root / "split.@"), out=str(root / "annot."), **common)
    thin = compute_ld_scores(str(root / "split.1"), annot=str(root / "thin.@.annot"), thin_annot=True, **common)
    for table in (full, thin):
        table = table[table["CHR"] == "1"]
        assert list(table.columns) == ["CHR", "SNP", "BP", "codingL2", "scoreL2"]
        assert list(table["SNP"]) == list(ids)
        np.testing.assert_allclose(table[["codingL2", "scoreL2"]], expected, rtol=0, atol=1e-9)
    np.testing.assert_allclose(_read_m(str(root / "annot.1"), ".l2.M"), m)
    np.testing.assert_allclose(_read_m(str(root / "annot.1"), ".l2.M_5_50"), m_5_50)

    plain = compute_ld_scores(str(root / "split.1"), **common)
    plain_ids, plain_expected, _, _ = _expected(chrom, coord="cm", max_dist=0.01, samples=samples, snps=snps, maf=0.05)
    np.testing.assert_allclose(plain["L2"], plain_expected[:, 0], rtol=0, atol=1e-9)
    only = compute_ld_scores(str(root / "split.1"), print_snps=str(root / "print.txt"), **common)
    reported = np.isin(plain_ids, printed)
    assert list(only["SNP"]) == list(plain_ids[reported])
    np.testing.assert_allclose(only["L2"], plain["L2"][reported], rtol=0, atol=1e-9)


def test_single_annotation_column_is_named_l2_like_ldsc(panel, tmp_path):
    root, chroms = panel
    chrom = chroms["2"]
    cell = (np.arange(len(chrom["ids"])) % 5 == 0).astype(int)
    pd.DataFrame({"Astrocyte": cell}).to_csv(tmp_path / "cell.2.annot", sep="\t", index=False)
    got = compute_ld_scores(str(root / "split.2"), window_kb=20, annot=str(tmp_path / "cell.@.annot"), thin_annot=True,
                            out=str(tmp_path / "cell."), log=Log(verbose=False))
    ids, expected, m, _ = _expected(chrom, coord="pos", max_dist=20_000, annot=cell[:, None].astype(float))
    assert list(got.columns) == ["CHR", "SNP", "BP", "L2"]
    assert list(got["SNP"]) == list(ids)
    np.testing.assert_allclose(got["L2"], expected[:, 0], rtol=0, atol=1e-9)
    assert list(pd.read_csv(tmp_path / "cell.2.l2.ldscore.gz", sep="\t").columns) == ["CHR", "SNP", "BP", "L2"]
    assert np.array_equal(_read_m(str(tmp_path / "cell.2"), ".l2.M"), m)


def test_ldsc_window_mode_and_precision(panel):
    root, chroms = panel
    log = Log(verbose=False)
    exact = compute_ld_scores(str(root / "split.2"), window_snps=30, log=log)
    ldsc = compute_ld_scores(str(root / "split.2"), window_snps=30, window_mode="ldsc", log=log)
    single = compute_ld_scores(str(root / "split.2"), window_snps=30, precision="single", chunk_size=17, log=log)
    upstream = np.where(chroms["2"]["calls"] < 0, 9, chroms["2"]["calls"]).T
    keep, _ = snp_filter(upstream)
    expected = brute_force_l2(standardize(upstream[:, keep]), np.arange(len(keep)), 30)[:, 0]
    np.testing.assert_allclose(exact["L2"], expected, rtol=0, atol=1e-9)
    np.testing.assert_allclose(single["L2"], exact["L2"], rtol=1e-4, atol=1e-3)
    assert not np.allclose(ldsc["L2"], exact["L2"])


def test_kb_window_includes_pairs_exactly_at_the_edge(panel, tmp_path):
    chrom = panel[1]["1"]
    # 4082984 + 200 kb exceeds 200 kb by float rounding when positions are divided by 1000.
    pos = np.array([4_082_984, 4_282_984, 4_482_985])
    write_bed(tmp_path / "edge", chrom["calls"][1:4], "1", chrom["ids"][1:4], pos)
    got = compute_ld_scores(str(tmp_path / "edge"), window_kb=200, log=Log(verbose=False))
    upstream = np.where(chrom["calls"][1:4] < 0, 9, chrom["calls"][1:4]).T
    expected = brute_force_l2(standardize(upstream), pos, 200_000)[:, 0]
    np.testing.assert_allclose(got["L2"], expected, rtol=0, atol=1e-9)
    assert abs(expected[0] - 1) > 1e-6  # the edge pair is counted


def test_usage_and_input_errors(panel, tmp_path):
    root, chroms = panel
    log = Log(verbose=False)
    with pytest.raises(UsageError, match="exactly one"):
        compute_ld_scores(str(root / "joint"), log=log)
    with pytest.raises(UsageError, match="exactly one"):
        compute_ld_scores(str(root / "joint"), window_kb=1, window_cm=1, log=log)
    chrom = chroms["2"]
    write_bed(tmp_path / "nocm", chrom["calls"], "2", chrom["ids"], chrom["pos"])
    with pytest.raises(InputError, match="CM positions are equal"):
        compute_ld_scores(str(tmp_path / "nocm"), window_cm=1, log=log)
    write_bed(tmp_path / "unsorted", chrom["calls"], "2", chrom["ids"], chrom["pos"][::-1])
    with pytest.raises(InputError, match="sorted"):
        compute_ld_scores(str(tmp_path / "unsorted"), window_kb=1, log=log)
    (tmp_path / "bad.annot").write_text("CHR\tBP\tSNP\tCM\tA\n1\t1\tx\t0\t1\n")
    with pytest.raises(InputError, match="same order"):
        compute_ld_scores(str(root / "split.2"), window_kb=1, annot=str(tmp_path / "bad.annot"), log=log)
    with pytest.raises(InputError, match="No PLINK fileset"):
        compute_ld_scores(str(tmp_path / "missing.@"), window_kb=1, log=log)


def test_cli_writes_the_same_files(panel, tmp_path):
    root, _ = panel
    python = compute_ld_scores(str(root / "joint"), window_kb=20, log=Log(verbose=False))
    subprocess.run([sys.executable, "-m", "gwaslab_agent_cli.main", "heritability", "compute-ld-scores",
                    "--bfile", str(root / "joint"), "--window-kb", "20", "--out", str(tmp_path / "cli."), "--quiet"],
                   check=True, env=checkout_cli_env(), capture_output=True)
    for chrom in ("1", "2"):
        written = pd.read_csv(tmp_path / f"cli.{chrom}.l2.ldscore.gz", sep="\t")
        np.testing.assert_allclose(written["L2"], python.loc[python["CHR"] == chrom, "L2"], rtol=0, atol=5e-4)


def test_make_ld_annotations_from_bed_gene_sets_and_cts(panel, tmp_path):
    root, chroms = panel
    rng = np.random.default_rng(8)
    bed_rows = [(f"chr{c}", s, e) for c, ch in chroms.items()
                for s, e in zip(rng.integers(0, ch["pos"][-1], 40), rng.integers(0, 15_000, 40))]
    bed_rows = [(c, int(s), int(s + w)) for c, s, w in bed_rows]
    (tmp_path / "enh.bed").write_text("track name=x\n" + "".join(f"{c}\t{s}\t{e}\n" for c, s, e in bed_rows))
    genes = {f"G{i}": (c, int(st), int(st + rng.integers(100, 30_000)))
             for i, (c, st) in enumerate((c, rng.integers(1, ch["pos"][-1])) for c, ch in chroms.items() for _ in range(15))}
    (tmp_path / "coord.txt").write_text("GENE CHR START END\n" + "".join(
        f"{g} {c} {s} {e}\n" for g, (c, s, e) in genes.items()))
    chosen = list(genes)[::2] + ["NOT_A_GENE"]
    (tmp_path / "Neuron.GeneSet").write_text("\n".join(chosen) + "\n")
    values = {c: rng.uniform(0, 1, len(ch["ids"])) for c, ch in chroms.items()}
    for c, ch in chroms.items():
        (tmp_path / f"score.{c}.txt").write_text("".join(f"{i},{v}\n" for i, v in zip(ch["ids"], values[c])))

    out = str(tmp_path / "annot" / "mine.")
    got = make_ld_annotations(str(root / "joint"), out=out, bed=[str(tmp_path / "enh.bed")],
                              gene_sets=[str(tmp_path / "Neuron.GeneSet")], gene_coord=str(tmp_path / "coord.txt"),
                              window_kb=10, cts=[str(tmp_path / "score.@.txt")], cts_breaks=["0.25,0.5"],
                              log=Log(verbose=False))
    chrom_col = np.concatenate([[c] * len(ch["ids"]) for c, ch in chroms.items()])
    bp = np.concatenate([ch["pos"] for ch in chroms.values()])
    bed_expected = make_annot(chrom_col, bp, [(c[3:], s, e) for c, s, e in bed_rows])
    gene_expected = make_annot(chrom_col, bp, gene_set_intervals(chosen, genes, 10_000))
    cts_expected, cts_names = cts_bin([np.concatenate(list(values.values()))], [[0.25, 0.5]], ["score"])
    assert list(got.columns) == ["CHR", "BP", "SNP", "CM", "enh", "Neuron"] + cts_names
    assert np.array_equal(got["enh"], bed_expected) and bed_expected.sum() > 0
    assert np.array_equal(got["Neuron"], gene_expected) and gene_expected.sum() > 0
    assert np.array_equal(got[cts_names].to_numpy(), cts_expected)

    # The written files are what compute_ld_scores reads.
    for c, ch in chroms.items():
        written = pd.read_csv(f"{out}{c}.annot.gz", sep="\t")
        assert list(written["SNP"]) == list(ch["ids"])
        part = got[got["CHR"] == c].reset_index(drop=True)
        assert np.array_equal(written[got.columns[4:]].to_numpy(), part[got.columns[4:]].to_numpy())
    scores = compute_ld_scores(str(root / "joint"), window_kb=20, annot=out + "@", log=Log(verbose=False))
    _, expected, _, _ = _expected(chroms["2"], coord="pos", max_dist=20_000,
                                    annot=got[got["CHR"] == "2"][got.columns[4:]].to_numpy(dtype=float))
    np.testing.assert_allclose(scores[scores["CHR"] == "2"].iloc[:, 3:], expected, rtol=0, atol=1e-9)

    counted = make_ld_annotations(str(root / "split.1"), bed=[str(tmp_path / "enh.bed")] * 2, names=["a", "b"],
                                  merge=False, log=Log(verbose=False))
    rows = [(c[3:], s, e) for c, s, e in bed_rows]
    assert np.array_equal(counted["a"], make_annot(["1"] * len(chroms["1"]["pos"]), chroms["1"]["pos"], rows, merge=False))


def test_pq_exp_weights_annotations_like_ldsc(panel, tmp_path):
    root, chroms = panel
    chrom = chroms["1"]
    cell = (np.arange(len(chrom["ids"])) % 3 == 0).astype(float)
    pd.DataFrame({"A": cell, "B": 1 - cell}).to_csv(tmp_path / "two.1.annot", sep="\t", index=False)
    upstream = np.where(chrom["calls"] < 0, 9, chrom["calls"]).T
    keep, freq = snp_filter(upstream)
    maf = np.minimum(freq, 1 - freq)
    pq = (maf * (1 - maf))[:, None]
    x = standardize(upstream[:, keep])
    for exponent, annot in ((1, None), (-0.25, np.column_stack([cell, 1 - cell])[keep])):
        weighted = pq ** exponent if annot is None else annot * pq ** exponent
        kwargs = {} if annot is None else dict(annot=str(tmp_path / "two.@.annot"), thin_annot=True)
        got = compute_ld_scores(str(root / "split.1"), window_kb=20, pq_exp=exponent, out=str(tmp_path / "pq."),
                                log=Log(verbose=False), **kwargs)
        names = ["L2_S1.0"] if annot is None else ["AL2_S-0.25", "BL2_S-0.25"]
        assert list(got.columns[3:]) == names
        np.testing.assert_allclose(got[names], brute_force_l2(x, chrom["pos"][keep], 20_000, weighted),
                                   rtol=1e-12, atol=1e-9)
        np.testing.assert_allclose(_read_m(str(tmp_path / "pq.1"), ".l2.M"), weighted.sum(axis=0), rtol=1e-12)
        np.testing.assert_allclose(_read_m(str(tmp_path / "pq.1"), ".l2.M_5_50"), weighted[maf > 0.05].sum(axis=0),
                                   rtol=1e-12)


def test_ldcts_writes_one_file_set_per_cell_type(panel, tmp_path):
    root, chroms = panel
    for c, ch in chroms.items():
        idx = np.arange(len(ch["ids"]))
        pd.DataFrame({"CHR": c, "BP": ch["pos"], "SNP": ch["ids"], "CM": ch["cm"], "Astro": (idx % 4 == 0).astype(int),
                      "Neuron": (idx % 5 == 1).astype(int), "control": (idx % 2 == 0).astype(int)}
                     ).to_csv(tmp_path / f"seg.{c}.annot.gz", sep="\t", index=False)
    out, ldcts = str(tmp_path / "ld" / "Seg."), str(tmp_path / "Seg.ldcts")
    together = compute_ld_scores(str(root / "joint"), window_kb=20, annot=str(tmp_path / "seg.@"), out=out,
                                 ldcts=ldcts, control="control", log=Log(verbose=False))
    assert Path(ldcts).read_text() == f"Astro\t{out}Astro.,{out}control.\nNeuron\t{out}Neuron.,{out}control.\n"
    for name in ("Astro", "Neuron", "control"):
        back = ldsc_parse.ldscore(f"{out}{name}.", 22)
        assert list(back.columns) == ["SNP", "L2"]
        np.testing.assert_allclose(back["L2"], together[f"{name}L2"], atol=5e-4)
        for c, ch in chroms.items():
            annot = pd.read_csv(tmp_path / f"seg.{c}.annot.gz", sep="\t")[[name]].to_numpy(dtype=float)
            _, _, m, m_5_50 = _expected(ch, coord="pos", max_dist=20_000, annot=annot)
            assert np.array_equal(_read_m(f"{out}{name}.{c}", ".l2.M"), m)
            assert np.array_equal(_read_m(f"{out}{name}.{c}", ".l2.M_5_50"), m_5_50)

    log = Log(verbose=False)
    with pytest.raises(UsageError, match="needs out"):
        compute_ld_scores(str(root / "joint"), window_kb=20, annot=str(tmp_path / "seg.@"), ldcts=ldcts, log=log)
    with pytest.raises(UsageError, match="not an annotation column"):
        compute_ld_scores(str(root / "joint"), window_kb=20, annot=str(tmp_path / "seg.@"), out=out, ldcts=ldcts,
                          control="Oligo", log=log)
    with pytest.raises(UsageError, match="give ldcts too"):
        compute_ld_scores(str(root / "joint"), window_kb=20, control="control", log=log)


def test_make_ld_annotations_errors(panel, tmp_path):
    root, _ = panel
    log = Log(verbose=False)
    with pytest.raises(UsageError, match="Give bed"):
        make_ld_annotations(str(root / "joint"), log=log)
    (tmp_path / "set.txt").write_text("G1\n")
    with pytest.raises(UsageError, match="gene_coord"):
        make_ld_annotations(str(root / "joint"), gene_sets=[str(tmp_path / "set.txt")], log=log)
    (tmp_path / "coord.txt").write_text("GENE CHR START END\nG2 1 10 20\n")
    with pytest.raises(InputError, match="No gene"):
        make_ld_annotations(str(root / "joint"), gene_sets=[str(tmp_path / "set.txt")],
                            gene_coord=str(tmp_path / "coord.txt"), log=log)
    (tmp_path / "vals.txt").write_text("rs1_0,0.5\n")
    with pytest.raises(InputError, match="no numeric value"):
        make_ld_annotations(str(root / "joint"), cts=[str(tmp_path / "vals.txt")], cts_breaks=["0.1"], log=log)
    with pytest.raises(UsageError, match="one list of breaks"):
        make_ld_annotations(str(root / "joint"), cts=[str(tmp_path / "vals.txt")], log=log)
