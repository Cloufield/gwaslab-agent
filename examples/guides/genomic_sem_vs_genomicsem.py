"""GWASLab Genomic SEM against GenomicSEM 0.0.5 on the allergy example (docs/guides/analysis/genomic-sem.md).

Run examples/guides/genomic_sem.py first, in the same directory: it writes allergy.gsf,
allergy_gcov.json, allergy_factor.gsf and allergy_user.gsf. This script writes the R inputs
(LDSC files for all HapMap3 SNPs; GWAS files for 3,000 random SNPs, every SNP at P < 5e-8
and 300 SNPs GWASLab could not fit), runs genomic_sem_vs_genomicsem.R (GenomicSEM 0.0.5,
lavaan 0.6-19; about 15 minutes), times GWASLab on the same SNPs and prints the comparison.
Writes vs_genomicsem.png. ``--reuse`` skips R and compares with an existing r_out.json.
"""

import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
LD = str(HERE.parents[1] / "test" / "ref" / "eas_ldscores") + "/"
TRAITS = ["ASTHMA", "AD", "AR"]
N = [175948, 168103, 161563]
MODEL = "F1 =~ NA*ASTHMA + AD + AR\nF1 ~~ 1*F1\nF1 ~ SNP"


def write_r_inputs(m, factor, user, n_random=3000, n_failed=300, seed=7):
    t = m.data
    for i, (name, n) in enumerate(zip(TRAITS, N), start=1):
        d = t[["rsID", "EA", "NEA", f"BETA_{i}", f"SE_{i}"]].dropna()
        pd.DataFrame({"SNP": d["rsID"], "N": n, "Z": d[f"BETA_{i}"] / d[f"SE_{i}"],
                      "A1": d["EA"], "A2": d["NEA"]}).to_csv(f"r_{name}.sumstats", sep="\t", index=False)
    # SNPs without an rsID cannot be matched with the R inputs
    f, u = factor.data[factor.data["rsID"].notna()], user.data[user.data["rsID"].notna()]
    fitted = f[f["Q_SNP_DF"].notna() | ~f["CONVERGED"]]
    rng = np.random.default_rng(seed)
    pick = set(rng.choice(fitted["rsID"].to_numpy(), n_random, replace=False))
    pick |= set(f.loc[f["P"] < 5e-8, "rsID"]) | set(u.loc[u["P"] < 5e-8, "rsID"])
    failed = f.loc[f["rsID"].isin(fitted["rsID"]) & ~f["CONVERGED"], "rsID"].to_numpy()
    pick |= set(rng.choice(failed, min(n_failed, len(failed)), replace=False))
    sub = t[t["rsID"].isin(pick)]
    eaf = sub[[f"EAF_{i}" for i in range(1, 4)]].mean(axis=1)
    pd.DataFrame({"SNP": sub["rsID"], "CHR": sub["CHR"], "BP": sub["POS"], "MAF": np.minimum(eaf, 1 - eaf),
                  "A1": sub["EA"], "A2": sub["NEA"]}).to_csv("r_ref.txt", sep="\t", index=False)
    for i, name in enumerate(TRAITS, start=1):
        pd.DataFrame({"SNP": sub["rsID"], "A1": sub["EA"], "A2": sub["NEA"], "BETA": sub[f"BETA_{i}"],
                      "SE": sub[f"SE_{i}"], "P": sub[f"P_{i}"]}).to_csv(f"r_G_{name}.txt", sep="\t", index=False)
    return sorted(pick)


def gwaslab_times(m, pick):
    """GWASLab on the SNPs given to R (same inputs, one core)."""
    import gwaslab_agent as gl

    keep = m.data["rsID"].isin(pick)
    studies = []
    for i, name in enumerate(TRAITS, start=1):
        cols = {c: c.removesuffix(f"_{i}") for c in m.data.columns if c.endswith(f"_{i}")}
        d = m.data.loc[keep, ["rsID", "CHR", "POS", "EA", "NEA", *cols]].rename(columns=cols)
        studies.append(gl.Sumstats(d, fmt="gwaslab", build="19", trait=name, verbose=False))
    sub = gl.SumstatsMulti(studies, verbose=False)
    out = {}
    t0 = time.time()
    sub.run_sem_gwas(gcov="allergy_gcov.json", trait_types=["binary"] * 3, verbose=False)
    out["cfgwas"] = time.time() - t0
    t0 = time.time()
    sub.run_sem_gwas(MODEL, gcov="allergy_gcov.json", trait_types=["binary"] * 3, verbose=False)
    out["usergwas"] = time.time() - t0
    return out


def compare(m, factor, user, py_time):
    r = json.loads(Path("r_out.json").read_text())
    g = json.loads(Path("allergy_gcov.json").read_text())
    rows = []
    for k in ("S", "V", "I"):
        a, b = np.asarray(g[k]), np.asarray(r[k])
        rows.append(("LDSC " + k, f"max relative difference {np.max(np.abs(a - b) / np.abs(b)):.0e}"))
    fit = m.fit_sem(gcov="allergy_gcov.json", verbose=False)
    cr = pd.DataFrame(r["cf"]).merge(fit, left_on=["lhs", "op", "rhs"], right_on=["LHS", "OP", "RHS"])
    d = np.abs(cr["EST"] - cr["Unstandardized_Estimate"]).max()
    rows.append(("commonfactor", (f"estimates within {d:.0e}, SEs within "
                 f"{np.abs(cr['SE'] - cr['Unstandardized_SE']).max():.0e}")))
    f = factor.data.set_index("rsID")
    cg = pd.DataFrame(r["cg"]).set_index("SNP")
    warn = cg["warning"].astype(str)
    both = cg.index[f.loc[cg.index, "CONVERGED"]]
    reg = both[~warn[both].str.contains("negative")]
    neg = both[warn[both].str.contains("negative")]
    for label, idx in (("regular", reg), ("negative variance", neg)):
        dz = (np.abs(f.loc[idx, "BETA"] - cg.loc[idx, "est"]) / cg.loc[idx, "se_c"]).max()
        rows.append((f"commonfactorGWAS, {label} ({len(idx)})", f"BETA within {dz:.0e} SE"))
    rows.append(("commonfactorGWAS, R stops", (f"{len(r['cg_bad'])} SNPs; GWASLab marks "
                 f"{int((~f.loc[r['cg_bad'], 'CONVERGED']).sum())} of them not converged")))
    u = user.data.set_index("rsID")
    ug = pd.DataFrame(r["ug"]).set_index("SNP")
    dz = (np.abs(u.loc[ug.index, "BETA"] - ug["est"]) / ug["SE"]).max()
    rows.append((f"userGWAS ({len(ug)})", (f"BETA within {dz:.0e} SE, Q_SNP within "
                 f"{np.max(np.abs(u.loc[ug.index, 'Q_SNP'] - ug['Q_SNP']) / ug['Q_SNP']):.0e} (relative)")))
    for label, py, rr, p in (("commonfactorGWAS", f, cg, "Pval_Estimate"), ("userGWAS", u, ug, "Pval_Estimate")):
        a = set(py.index[py["P"] < 5e-8]) & set(rr.index)
        b = set(rr.index[rr[p] < 5e-8])
        rows.append((f"{label}, P < 5e-8", f"GWASLab {len(a)}, GenomicSEM {len(b)}, both {len(a & b)}"))
    rows.append(("time (s), same SNPs", (f"commonfactorGWAS {r['time']['cfgwas'][0]:.0f} vs {py_time['cfgwas']:.1f}; "
                 f"userGWAS {r['time']['usergwas'][0]:.0f} vs {py_time['usergwas']:.1f} (R vs GWASLab)")))
    for k, v in rows:
        print(f"{k:42s} {v}")
    plot(f, cg, u, ug)


def plot(f, cg, u, ug, *, style=None, out="vs_genomicsem.png"):
    from gwaslab_agent.viz.layers.legend import draw_key
    from gwaslab_agent.viz.layers.regression import reference_lines
    from gwaslab_agent.viz.layers.scatter import scatter
    from gwaslab_agent.viz.layout.figure import make_figure
    from gwaslab_agent.viz.layout.save import save_figure
    from gwaslab_agent.viz.themes import resolve_style, style_context

    st = resolve_style("gwaslab", {"figure.width": "double"}) if style is None else resolve_style(style)
    with style_context(st):
        fig, axes = make_figure(st, ncols=2, aspect=0.48)
        for ax, py, rr, title in ((axes[0], f, cg, "commonfactorGWAS"), (axes[1], u, ug, "userGWAS")):
            idx = rr.index[py.loc[rr.index, "CONVERGED"]]
            points = pd.DataFrame({"x": -np.log10(rr.loc[idx, "Pval_Estimate"].astype(float)),
                                   "y": -np.log10(py.loc[idx, "P"])})
            neg = rr.loc[idx, "warning"].astype(str).str.contains("negative")
            scatter(ax, points.loc[~neg], st.section("scatter"), colors=st["palette"], label="regular")
            scatter(ax, points.loc[neg], {**st.section("scatter"), "size": st["highlight.size"]},
                    colors=[st["palette"][1 % len(st["palette"])]], label="negative variance")
            top = points.max().max() * 1.05
            reference_lines(ax, None, st.section("thresholds"), diagonal=1.0)
            ax.set(title=title, xlabel="GenomicSEM −log10(P)", ylabel="GWASLab −log10(P)",
                   xlim=(0, top), ylim=(0, top))
            handles, labels = ax.get_legend_handles_labels()
            draw_key(ax, handles, labels, name="fit", style=st)
        fig.set_layout_engine("constrained")
    save_figure(fig, out, st)
    return fig


def main():
    import gwaslab_agent as gl

    m = gl.load_multi(["allergy.gsf"], verbose=False)
    factor = gl.load("allergy_factor.gsf", verbose=False)
    user = gl.load("allergy_user.gsf", verbose=False)
    pick = write_r_inputs(m, factor, user)
    if "--reuse" not in sys.argv:
        subprocess.run(["Rscript", str(HERE / "genomic_sem_vs_genomicsem.R"), LD], check=True)
    compare(m, factor, user, gwaslab_times(m, pick))


if __name__ == "__main__":
    main()
