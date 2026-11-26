"""An unknown genome build is never replaced by hg19 (ARCHITECTURE goal 12)."""

import matplotlib

matplotlib.use("Agg")

import pandas as pd
import pytest

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.ops.signals import annotate_genes
from gwaslab_agent.reference.common_data import get_par


def _sumstats():
    import gwaslab_agent as gl

    df = pd.DataFrame({"SNPID": [f"1:{p}" for p in (100, 200, 300)], "CHR": [1, 1, 2], "POS": [100, 200, 300],
                       "EA": ["A"] * 3, "NEA": ["G"] * 3, "P": [1e-10, 0.5, 0.2]})
    return gl.Sumstats(df, fmt="gwaslab", verbose=False)


def test_annotate_genes_needs_a_known_build():
    df = pd.DataFrame({"CHR": [1], "POS": [100]})
    for build in (None, "99"):
        with pytest.raises(InputError, match="needs the genome build"):
            annotate_genes(df, build=build, log=Log(verbose=False))


def test_bundled_regions_refuse_other_builds():
    with pytest.raises(InputError, match="builds 19 and 38"):
        get_par("99")


def test_plots_with_unknown_build():
    ss = _sumstats()
    assert ss.meta["gwaslab"]["genome_build"] == "99"
    ss.plot_manhattan()  # no gene labels: the build is not needed
    with pytest.raises(InputError, match="needs the genome build"):
        ss.plot_manhattan(anno="GENENAME")
    with pytest.raises(InputError, match="cytobands for builds 19 and 38"):
        ss.plot_phenogram(extract_leads=False)
