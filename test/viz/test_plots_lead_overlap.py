"""``SumstatsMulti.plot_lead_overlap``: UpSet plot of the lead loci shared by studies."""

import matplotlib

matplotlib.use("Agg")

import numpy as np
import pandas as pd
import pytest
from matplotlib.colors import same_color
from matplotlib.figure import Figure

import gwaslab_agent as gl
from gwaslab_agent.viz.themes import resolve_style

DEFAULT = resolve_style()


def _study(loci):
    rows = []
    for chrom, pos in loci:
        rows += [(chrom, pos + d * 1000, 1e-12 if d == 0 else 1e-9) for d in range(-3, 4)]
    rows += [(c, 50_000_000 + k * 100_000, 0.5) for c in (1, 2, 3) for k in range(20)]
    df = pd.DataFrame(rows, columns=["CHR", "POS", "P"])
    df["SNPID"] = df["CHR"].astype(str) + ":" + df["POS"].astype(str)
    df = df.drop_duplicates("SNPID").assign(EA="A", NEA="G", BETA=0.1, SE=0.01)
    return gl.Sumstats(df, fmt="gwaslab", build="19", verbose=False)


@pytest.fixture(scope="module")
def multi():
    studies = [_study([(1, 1_000_000), (2, 3_000_000), (3, 9_000_000)]),
               _study([(1, 1_100_000), (2, 3_000_000), (3, 20_000_000)]),
               _study([(1, 1_050_000), (3, 30_000_000)])]
    return gl.SumstatsMulti(studies, names=["A", "B", "C"], verbose=False)


@pytest.mark.parametrize("width", ["single", "double"])
def test_render(multi, tmp_path, width):
    before = matplotlib.rcParams.copy()
    data_before = [s.data.copy() for s in multi.studies]
    out = tmp_path / "overlap.png"
    fig = multi.plot_lead_overlap(out=out, style_overrides={"figure.width": width}, verbose=False)
    assert isinstance(fig, Figure) and out.stat().st_size > 0
    assert dict(matplotlib.rcParams) == dict(before)
    for s, d in zip(multi.studies, data_before):
        pd.testing.assert_frame_equal(s.data, d)
    bars_ax, matrix_ax = fig.axes
    assert [t.get_text() for t in matrix_ax.get_yticklabels()] == ["A (3)", "B (3)", "C (2)"]
    heights = [p.get_height() for p in bars_ax.patches]
    assert heights == [1, 1, 1, 1, 1] and sum(heights) == 5
    assert bars_ax.get_xlim() == matrix_ax.get_xlim()
    assert all(same_color(p.get_facecolor(), DEFAULT["upset.color"]) for p in bars_ax.patches)
    inactive, active = matrix_ax.collections[:2]
    assert len(active.get_offsets()) == 3 + 2 + 3  # one-study columns, A&B, A&B&C
    assert same_color(inactive.get_facecolors()[0], DEFAULT["upset.inactive_color"])


def test_window_changes_loci(multi):
    fig = multi.plot_lead_overlap(window_kb=10, verbose=False)
    heights = [p.get_height() for p in fig.axes[0].patches]
    # chromosome 1 splits into three single-study loci; chromosome 2 stays shared by A and B
    assert sorted(heights, reverse=True) == [2, 2, 2, 1] and sum(heights) == 7
