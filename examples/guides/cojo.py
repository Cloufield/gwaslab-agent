"""Run the COJO log example on a tiny PLINK reference."""

from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

import gwaslab_agent as gl


def steps_log(directory: Path) -> str:
    reference = directory / "panel"
    reference.with_suffix(".bim").write_text("1 rs1 0 100 A G\n1 rs2 0 200 A G\n")
    reference.with_suffix(".fam").write_text("".join(f"0 s{i} 0 0 0 -9\n" for i in range(8)))
    # Two biallelic rows, eight founders, and variation at both sites.
    reference.with_suffix(".bed").write_bytes(bytes.fromhex("6c 1b 01 28 3f c8 b2"))
    table = pd.DataFrame({
        "SNPID": ["rs1", "rs2"], "CHR": 1, "POS": [100, 200], "EA": "A", "NEA": "G",
        "BETA": [0.2, 0.1], "SE": 0.02, "P": [1e-20, 5.7e-7], "EAF": 0.5, "N": 5000,
    })
    study = gl.Sumstats(table, fmt="gwaslab", build="19", verbose=False)
    result = study.run_cojo(bfile=reference, condition_on=["rs1"], verbose=False)
    assert result["SNPID"].tolist() == ["rs2"]
    return study.log.log_text


if __name__ == "__main__":
    with TemporaryDirectory() as directory:
        print(steps_log(Path(directory)))
