"""Run the SMR log example on a single molecular QTL."""

from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

import gwaslab_agent as gl


def steps_log(directory: Path) -> str:
    table = pd.DataFrame({
        "SNPID": ["rs1"], "CHR": [1], "POS": [100], "EA": ["A"], "NEA": ["G"],
        "BETA": [0.2], "SE": [0.02], "EAF": [0.5],
    })
    qtl = directory / "qtl.tsv"
    table.assign(PROBE_ID="probe1", PROBE_CHR=1, PROBE_POS=100, BETA=0.4).to_csv(
        qtl, sep="\t", index=False,
    )
    study = gl.Sumstats(table, fmt="gwaslab", build="19", verbose=False)
    result = study.run_smr(qtl=qtl, qtl_build="19", heidi=False, verbose=False)
    assert result["PROBE_ID"].tolist() == ["probe1"]
    assert result["BETA_SMR"].tolist() == [0.5]
    return study.log.log_text


if __name__ == "__main__":
    with TemporaryDirectory() as directory:
        print(steps_log(Path(directory)))
