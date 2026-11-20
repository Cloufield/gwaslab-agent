"""GWASLab PRS-CS against the original PRS-CS (docs/guides/analysis/prs.md, "Comparison").

Runs the original ``PRScs.py`` (https://github.com/getian107/PRScs, cloned to --prscs when
missing) and GWASLab's rewrite on the same input: BBJ BMI (examples/0_sample_data) with
rsIDs taken from the 1KG EAS reference by CHR:BP, and the first 3,000 chromosome-22 SNPs
of the reference as the target .bim. Each is run with several seeds; the script prints the
agreement of the posterior effects between seeds of one version and between the versions,
and the time of each run, and draws vs_prscs.png.

The original calls ``float()`` on length-1 arrays, which numpy >= 2.4 rejects: give it a
Python with numpy < 2.4 through --python (or PYTHONPATH in --orig-pythonpath). About 3
minutes.

    python prs_vs_prscs.py --orig-pythonpath /path/to/numpy23 --png docs/images/guides/prs/vs_prscs.png
"""

import argparse
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from prs import BMI, eas_reference

N_GWAS = 160000


def inputs(ref_dir: str, n_snps: int) -> pd.DataFrame:
    """BBJ BMI rows on the reference (rsID by CHR:BP); writes bmi_prscs.txt and target_small.bim."""
    ref = pd.read_csv(f"{ref_dir}/snpinfo_1kg_hm3", sep=r"\s+")
    s = pd.read_csv(BMI, sep="\t", dtype={"chromosome": str},
                    usecols=["chromosome", "base_pair_location", "effect_allele", "other_allele",
                             "beta", "standard_error"])
    s = s[s["chromosome"] == "22"].astype({"chromosome": int})
    s = s.merge(ref[["CHR", "BP", "SNP"]], left_on=["chromosome", "base_pair_location"],
                right_on=["CHR", "BP"])
    s = s.rename(columns={"SNP": "rsID", "effect_allele": "EA", "other_allele": "NEA",
                          "beta": "BETA", "standard_error": "SE", "base_pair_location": "POS"})
    s = s[["rsID", "CHR", "POS", "EA", "NEA", "BETA", "SE"]].drop_duplicates("rsID")
    s[["rsID", "EA", "NEA", "BETA", "SE"]].set_axis(["SNP", "A1", "A2", "BETA", "SE"], axis=1).to_csv(
        "bmi_prscs.txt", sep="\t", index=False)
    target = ref[ref["CHR"] == 22].head(n_snps).assign(CM=0)
    target[["CHR", "SNP", "CM", "BP", "A1", "A2"]].to_csv("target_small.bim", sep="\t", header=False, index=False)
    return s


def run_original(args, ref_dir: str, phi, seed: int) -> tuple:
    cmd = [args.python, f"{args.prscs}/PRScs.py", f"--ref_dir={ref_dir}", "--bim_prefix=target_small",
           "--sst_file=bmi_prscs.txt", f"--n_gwas={N_GWAS}", f"--out_dir=orig_s{seed}", "--chrom=22",
           f"--seed={seed}"] + ([] if phi is None else [f"--phi={phi}"])
    env = {**os.environ, "PYTHONPATH": args.orig_pythonpath or ""}
    t = time.time()
    proc = subprocess.run(cmd, check=False, capture_output=True, text=True, env=env)
    if proc.returncode != 0:
        raise RuntimeError(proc.stderr[-2000:])
    found = re.search(r"global shrinkage parameter: (\S+)", proc.stdout)
    return time.time() - t, float(found.group(1)) if found else None


def run_gwaslab(sst: pd.DataFrame, ref_dir: str, phi, seed: int) -> tuple:
    from gwaslab.analysis.prscs import _run_prscs
    from gwaslab.common.log import Log
    t = time.time()
    log = Log(verbose=False)
    _run_prscs(sst, ref_dir=ref_dir, bim_prefix="target_small", n_gwas=N_GWAS, out_dir=f"new_s{seed}",
               chrom=[22], seed=seed, phi=phi, log=log)
    found = re.search(r"estimated phi (\S+) ", log.log_text)
    return time.time() - t, float(found.group(1)) if found else None


def effects(prefix: str, phi) -> pd.DataFrame:
    tag = "auto" if phi is None else f"{phi:1.0e}"
    return pd.read_csv(f"{prefix}_pst_eff_a1_b0.5_phi{tag}_chr22.txt", sep="\t", header=None,
                       names=["CHR", "SNP", "BP", "A1", "A2", "BETA"])


def compare(args, sst, ref_dir, phi, seeds):
    t_orig, phi_orig = zip(*[run_original(args, ref_dir, phi, s) for s in seeds])
    t_new, phi_new = zip(*[run_gwaslab(sst, ref_dir, phi, s) for s in seeds])
    o = [effects(f"orig_s{s}", phi) for s in seeds]
    n = [effects(f"new_s{s}", phi) for s in seeds]
    keys = o[0][["SNP", "A1", "A2"]]
    assert all(x[["SNP", "A1", "A2"]].equals(keys) for x in o + n), "variants or alleles differ"

    def r(a, b):
        return np.corrcoef(a["BETA"], b["BETA"])[0, 1]

    row = {"phi": "auto" if phi is None else phi, "SNPs": len(keys),
           "r orig-orig": r(o[0], o[1]), "r new-new": r(n[0], n[1]),
           "r orig-new": np.mean([r(a, b) for a in o for b in n]),
           "orig s": f"{min(t_orig):.1f}-{max(t_orig):.1f}", "new s": f"{min(t_new):.1f}-{max(t_new):.1f}"}
    if phi is None:
        row["phi orig"] = " ".join(f"{x:.2e}" for x in phi_orig)
        row["phi new"] = " ".join(f"{x:.2e}" for x in phi_new)
    return row, o, n


def plot(o, n, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(8, 4), sharex=True, sharey=True)
    pairs = [(o[0], o[1], "original seed 1", "original seed 2"), (o[0], n[0], "original seed 1", "GWASLab seed 1")]
    for ax, (a, b, xl, yl) in zip(axes, pairs):
        ax.scatter(a["BETA"] * 1e3, b["BETA"] * 1e3, s=4, alpha=0.4, lw=0)
        lim = np.abs(np.r_[a["BETA"], b["BETA"]]).max() * 1e3 * 1.05
        ax.plot([-lim, lim], [-lim, lim], c="grey", lw=0.8)
        ax.set(xlabel=f"{xl} (×10⁻³)", ylabel=f"{yl} (×10⁻³)",
               title=f"r = {np.corrcoef(a['BETA'], b['BETA'])[0, 1]:.2f}")
    fig.suptitle("PRS-CS posterior effects, BBJ BMI, chr22 (phi = 1e-2)")
    fig.tight_layout()
    fig.savefig(path, dpi=150)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--prscs", default=str(Path.home() / ".gwaslab/prscs/PRScs"))
    p.add_argument("--python", default=sys.executable, help="Python running the original PRS-CS")
    p.add_argument("--orig-pythonpath", default="", help="PYTHONPATH of the original (e.g. numpy < 2.4)")
    p.add_argument("--snps", type=int, default=3000)
    p.add_argument("--png", default="vs_prscs.png")
    args = p.parse_args()
    if not Path(args.prscs, "PRScs.py").exists():
        subprocess.run(["git", "clone", "-q", "https://github.com/getian107/PRScs.git", args.prscs], check=True)

    ref_dir = eas_reference()
    sst = inputs(ref_dir, args.snps)
    rows = []
    for phi, seeds in [(1e-2, [1, 2]), (None, [1, 2, 3])]:
        row, o, n = compare(args, sst, ref_dir, phi, seeds)
        rows.append(row)
        if phi == 1e-2:
            plot(o, n, args.png)
    print(pd.DataFrame(rows).to_string(index=False, float_format=lambda x: f"{x:.2f}"))


if __name__ == "__main__":
    main()
