"""Chapter 10: compose a figure, export files and replay a recorded pipeline."""

import json
from pathlib import Path
import subprocess
import sys

from _common import REPO, collect_figures, enter_work


def main():
    enter_work()
    import gwaslab_agent as gl
    from gwaslab_agent.pipeline.outputs import table_checksum
    from gwaslab_agent.viz.layout.save import save_figure
    from matplotlib import pyplot as plt
    import pandas as pd

    # --8<-- [start:figure]
    harmonized = gl.load("t2d_hm.gsf")
    abf = pd.read_csv("abf_pax4.tsv", sep="\t")
    abf["CREDIBLE_SET_INDEX"] = abf["CREDIBLE_SET"].astype(int)
    genes = REPO / "examples/tutorial/pax4.grch37.gtf"
    figure = gl.plot_panels(
        {"panels": [
            {"kind": "regional", "data": "t2d", "title": "BBJ type 2 diabetes",
             "ld_vcf": "1kg_eas_chr7.vcf.gz", "lead": ["7:127253550_C_T"],
             "recombination": False},
            {"kind": "pip", "pipcs": "abf"},
            {"kind": "genes", "gtf": str(genes)},
        ]},
        region="7:127003550-127753550",
        data={"t2d": harmonized, "abf": abf},
        style_overrides={"figure.width": "double", "scatter.rasterized": False},
        out="pax4_figure.svg")
    # --8<-- [end:figure]
    save_figure(figure, "pax4_figure.png")
    plt.close(figure)

    # --8<-- [start:save]
    # Use a short QC and filtering chain so others can replay it offline.
    share = gl.load("bbj_t2d.txt.gz", fmt="gwaslab", build="19")
    share.basic_check(remove=True, remove_dup=True)
    ssf = share.save(fmt="ssf", out="t2d_qc", write_log=False)
    share.filter_region(region="7:127003550-127753550")
    share.save(fmt="gsf", out="pax4.gsf", write_log=False)
    # --8<-- [end:save]
    assert Path(ssf["sumstats"]).is_file()

    # The module form runs the same CLI in the interpreter used by the tutorial.
    cli = [sys.executable, "-m", "gwaslab_agent_cli.main"]
    subprocess.run([*cli, "io", "history", "--in", "pax4.gsf",
                    "--as-pipeline", "steps.yaml"], check=True, capture_output=True)
    replay = subprocess.run([*cli, "run", "steps.yaml", "--in", "bbj_t2d.txt.gz",
                             "--out-dir", "replay", "--quiet"], check=True, capture_output=True)
    recorded = gl.load("pax4.gsf", verbose=False)
    assert json.loads(replay.stdout)["checksums"]["sumstats"] == table_checksum(recorded)
    collect_figures("pax4_figure.png", "pax4_figure.svg")


if __name__ == "__main__":
    main()
