"""The PRS-CS adapter writes upstream inputs and collects only this run's outputs."""

import sys
from pathlib import Path

import pandas as pd
import pytest

from gwaslab_agent.analysis.prscs import _run_prscs
from gwaslab_agent.common.errors import DependencyError, InputError, OpError
from gwaslab_agent.common.log import Log


@pytest.fixture
def inputs(tmp_path):
    script = tmp_path / "external tools" / "PRScs.py"
    script.parent.mkdir()
    script.write_text(
        r"""import sys
from pathlib import Path

args = dict(arg.split("=", 1) for arg in sys.argv[1:])
assert Path(args["--ref_dir"]).name == "ldblk_1kg_eur"
assert Path(args["--sst_file"]).read_text().splitlines() == [
    "SNP\tA1\tA2\tBETA\tSE",
    "rs1\tA\tG\t0.2\t0.05",
]
bim = Path(args["--bim_prefix"] + ".bim").read_text().split()
assert bim[:2] == ["22", "rs1"] and bim[3:] == ["100", "A", "G"]
assert args["--n_gwas"] == "10002"
assert args["--seed"] == "7"
assert [args[k] for k in ("--n_iter", "--n_burnin", "--thin")] == ["10", "3", "5"]
assert args["--beta_std"] == "True"
assert args["--write_pst"] == "True"
assert args["--phi"] == "0.01"
for chrom in args["--chrom"].split(","):
    tag = "a1_b0.5_phi1e-02_chr" + chrom + ".txt"
    out = args["--out_dir"] + "_pst_"
    if chrom == "20":
        continue
    Path(out + "eff_" + tag).write_text("22\trs1\t100\tA\tG\t0.1\t0.2\n" if chrom == "22" else "")
    if args["--write_psi"] == "True":
        Path(out + "psi_" + tag).write_text("rs1\t0.1\n" if chrom == "22" else "")
"""
    )
    ref_dir = tmp_path / "ldblk_1kg_eur"
    ref_dir.mkdir()
    bim_prefix = tmp_path / "target genotypes"
    bim_prefix.with_suffix(".bim").write_text("chr22 rs1 0 100 A G\nX rsX 0 200 A C\n")
    stats = pd.DataFrame({
        "rsID": ["rs1", "rs2"], "EA": ["A", "A"], "NEA": ["G", "T"],
        "BETA": [0.2, 0.5], "SE": [0.05, 0.0], "N": [10001, 10002],
    })
    return stats, {
        "ref_dir": ref_dir, "bim_prefix": str(bim_prefix), "prscs": script, "python": sys.executable,
        "out": tmp_path / "results dir" / "test", "phi": 0.01, "seed": 7, "beta_std": True,
        "n_iter": 10, "n_burnin": 3, "thin": 5, "write_psi": True, "write_pst": True, "log": Log(verbose=False),
    }


@pytest.mark.parametrize("threads", [1, 2])
def test_prscs_passes_inputs_and_collects_effects(inputs, threads):
    stats, kwargs = inputs
    out = kwargs["out"]
    files = _run_prscs(stats, chromosomes=[22, 21], threads=threads, **kwargs)
    effects = out.parent / "test_pst_eff_a1_b0.5_phi1e-02_chr22.txt"
    assert files == {"chr22": effects}
    assert effects.read_text() == "22\trs1\t100\tA\tG\t0.1\t0.2\n"
    assert (out.parent / "test_pst_psi_a1_b0.5_phi1e-02_chr22.txt").read_text() == "rs1\t0.1\n"
    assert not list(out.parent.glob(".prscs-*"))


def test_prscs_ignores_stale_outputs_and_stages_new_files(inputs):
    stats, kwargs = inputs
    out = kwargs["out"]
    out.parent.mkdir()
    stale = out.parent / "test_pst_eff_a1_b0.5_phi1e-02_chr20.txt"
    stale.write_text("stale")
    with pytest.raises(OpError, match="effects file for chromosome 20"):
        _run_prscs(stats, chromosomes=[22, 20], **kwargs)
    assert list(out.parent.iterdir()) == [stale]
    assert stale.read_text() == "stale"


def test_prscs_reports_missing_script_and_sample_size(inputs):
    stats, kwargs = inputs
    with pytest.raises(DependencyError, match="PRS-CS script not found"):
        _run_prscs(stats, **{**kwargs, "prscs": Path("missing.py")})
    with pytest.raises(InputError, match="needs n_gwas"):
        _run_prscs(stats.drop(columns="N"), **kwargs)
