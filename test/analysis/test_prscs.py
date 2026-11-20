"""PRS-CS orchestration: allele matching, LD blocks and output files on a hand-made reference panel."""
import h5py
import numpy as np
import pandas as pd
import pytest

from gwaslab.analysis.prscs import _ld_blocks, _match, _run_prscs
from gwaslab.common.log import Log

# rs1 same alleles; rs2 target swapped; rs3 target on the other strand; rs4 sumstats swapped;
# rs5 target alleles do not match; rs6 missing from the sumstats.
REF = pd.DataFrame({"CHR": 22, "SNP": [f"rs{i}" for i in range(1, 7)], "BP": [100, 200, 300, 400, 500, 600],
                    "A1": ["A", "A", "A", "C", "A", "G"], "A2": ["G", "G", "C", "T", "G", "T"],
                    "MAF": [0.1, 0.2, 0.3, 0.4, 0.25, 0.35]})
BIM = pd.DataFrame({"CHR": 22, "SNP": [f"rs{i}" for i in range(1, 7)], "CM": 0, "BP": REF["BP"],
                    "A1": ["A", "G", "T", "C", "A", "G"], "A2": ["G", "A", "G", "T", "C", "T"]})
SST = pd.DataFrame({"rsID": ["rs1", "rs2", "rs3", "rs4", "rs5"], "CHR": 22, "POS": [100, 200, 300, 400, 500],
                    "EA": ["A", "A", "A", "T", "A"], "NEA": ["G", "G", "C", "C", "G"],
                    "BETA": [0.02, 0.03, -0.01, 0.04, 0.05], "SE": 0.01, "N": [9000, 10000, 10000, 11000, 10000]})
LD = np.array([[1.0, 0.5, 0.2, 0.1, 0.0, 0.0], [0.5, 1.0, 0.3, 0.1, 0.0, 0.0], [0.2, 0.3, 1.0, 0.4, 0.0, 0.0],
               [0.1, 0.1, 0.4, 1.0, 0.0, 0.0], [0.0, 0.0, 0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 0.0, 0.0, 1.0]])


@pytest.fixture
def panel(tmp_path):
    ref_dir = tmp_path / "ldblk_1kg_eur"
    ref_dir.mkdir()
    REF.to_csv(ref_dir / "snpinfo_1kg_hm3", sep="\t", index=False)
    with h5py.File(ref_dir / "ldblk_1kg_chr22.hdf5", "w") as hdf:
        for blk, rows in enumerate([[0, 1], [2, 3, 4, 5]], start=1):
            g = hdf.create_group(f"blk_{blk}")
            g["ldblk"] = LD[np.ix_(rows, rows)]
            g["snplist"] = np.array([REF["SNP"][r].encode() for r in rows])
    BIM.to_csv(tmp_path / "target.bim", sep="\t", header=False, index=False)
    return str(ref_dir), str(tmp_path / "target"), tmp_path


def _sst():
    return SST.rename(columns={"rsID": "SNP", "EA": "A1", "NEA": "A2"})[["SNP", "A1", "A2", "BETA", "SE"]]


def test_match_follows_prscs_allele_rules():
    m = _match(REF, BIM[["SNP", "A1", "A2"]], _sst(), 10000.0)
    assert m["SNP"].tolist() == ["rs1", "rs2", "rs3", "rs4"]
    assert m["A1"].tolist() == ["A", "G", "T", "C"] and m["A2"].tolist() == ["G", "A", "G", "T"]
    np.testing.assert_allclose(m["MAF"], [0.1, 0.8, 0.3, 0.4])
    np.testing.assert_allclose(m["FLP"], [1, -1, 1, 1])
    np.testing.assert_allclose(m["BETA"], np.array([2, -3, -1, -4]) / 100.0)


def test_ld_blocks_are_subset_and_sign_flipped(panel):
    ref_dir, _, _ = panel
    m = _match(REF, BIM[["SNP", "A1", "A2"]], _sst(), 10000.0)
    variants, blocks = _ld_blocks(ref_dir, "1kg", 22, m)
    assert variants["SNP"].tolist() == ["rs1", "rs2", "rs3", "rs4"]
    np.testing.assert_allclose(blocks[0], [[1.0, -0.5], [-0.5, 1.0]])
    np.testing.assert_allclose(blocks[1], [[1.0, 0.4], [0.4, 1.0]])


def test_run_prscs_writes_prscs_files(panel):
    ref_dir, bim, tmp = panel
    kw = {"ref_dir": ref_dir, "bim_prefix": bim, "chrom": [22], "n_iter": 40, "n_burnin": 20, "log": Log(verbose=False)}
    out = _run_prscs(SST, out_dir=str(tmp / "a"), write_psi=True, **kw)
    eff = pd.read_csv(out["chr22"], sep="\t", header=None)
    assert out["chr22"].endswith("a_pst_eff_a1_b0.5_phiauto_chr22.txt")
    assert eff[1].tolist() == ["rs1", "rs2", "rs3", "rs4"] and eff[3].tolist() == ["A", "G", "T", "C"]
    assert (tmp / "a_pst_psi_a1_b0.5_phiauto_chr22.txt").exists()
    again = _run_prscs(SST, out_dir=str(tmp / "b"), threads=2, **kw)
    pd.testing.assert_frame_equal(eff, pd.read_csv(again["chr22"], sep="\t", header=None))
    pst = _run_prscs(SST, out_dir=str(tmp / "c"), phi=1e-2, write_pst=True, n_gwas=10000, **kw)
    assert pst["chr22"].endswith("_phi1e-02_chr22.txt")
    assert pd.read_csv(pst["chr22"], sep="\t", header=None).shape == (4, 5 + 4)


def test_run_prscs_errors(panel):
    _, bim, tmp = panel
    with pytest.raises(ValueError, match="1kg"):
        _run_prscs(SST, ref_dir=str(tmp), bim_prefix=bim, log=Log(verbose=False))
    with pytest.raises(ValueError, match="n_gwas"):
        _run_prscs(SST.drop(columns="N"), ref_dir=str(tmp / "ldblk_1kg_eur"), bim_prefix=bim, log=Log(verbose=False))
