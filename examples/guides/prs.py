"""Estimate PRS-CS weights for chromosome 22 with the inputs in the PRS-CS guide."""

import argparse
from pathlib import Path

import pandas as pd

import gwaslab_agent as gl


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sumstats", type=Path, help="BioBank Japan BMI summary statistics in SSF format")
    parser.add_argument("--prscs", type=Path, required=True, help="Path to upstream PRScs.py")
    parser.add_argument("--python", help="Interpreter in the PRS-CS environment")
    parser.add_argument("--ref-dir", type=Path, required=True, help="PRS-CS LD reference")
    parser.add_argument("--bim-prefix", required=True, help="Prefix of the target .bim")
    args = parser.parse_args()
    sumstats_path, ref_dir, bim_prefix, prscs_path, prscs_python = (
        args.sumstats, args.ref_dir, args.bim_prefix, args.prscs, args.python,
    )

    # --8<-- [start:quick]
    study = gl.load(sumstats_path, fmt="ssf", build="19")
    study.basic_check(remove=True, remove_dup=True)
    options = {
        "prscs": prscs_path,      # /path/to/PRScs/PRScs.py
        "python": prscs_python,   # interpreter with PRS-CS dependencies
        "ref_dir": ref_dir,       # ldblk_1kg_eas
        "bim_prefix": bim_prefix,
        "n_gwas": 160000,
        "out": "bmi",
    }
    files = study.run_prscs(**options, chromosomes=[22])
    columns = ["CHR", "SNP", "BP", "A1", "A2", "BETA"]
    effects = pd.read_csv(files["chr22"], sep="\t", header=None,
                          names=columns)
    # --8<-- [end:quick]
    print(effects.head())


if __name__ == "__main__":
    main()
