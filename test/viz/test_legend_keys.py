"""One legend style for every plot (``layers.legend.draw_key``, ``legend.*`` style keys)."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pytest  # noqa: E402

from gwaslab_agent.viz.layout.figure import make_figure  # noqa: E402
from gwaslab_agent.viz.layers.legend import draw_key, find_keys  # noqa: E402
from gwaslab_agent.viz.plots.power import plot_power  # noqa: E402
from gwaslab_agent.viz.themes import resolve_style, style_context  # noqa: E402


def _axes(overrides=None, n=1):
    style = resolve_style(overrides=overrides)
    fig, axes = make_figure(style)
    return style, fig, list(axes)


def _key(ax, style, name="a", title="T", n=3, **kw):
    handles = [ax.plot([0, 1], [i, i], label=f"e{i}")[0] for i in range(n)]
    return draw_key(ax, handles, [h.get_label() for h in handles], name=name, title=title, style=style, **kw)


def _box(artist, fig):
    fig.draw_without_rendering()
    return artist.get_window_extent()


def test_default_key_above_left_aligned_title_own_line():
    style, fig, (ax,) = _axes()
    leg = _key(ax, style)
    assert leg.get_gid() == "gl-key:a" and not leg.get_frame_on()
    assert leg.get_title().get_text() == "T" and [t.get_text() for t in leg.get_texts()] == ["e0", "e1", "e2"]
    box, axes_box = _box(leg, fig), ax.get_window_extent()
    assert box.y0 >= axes_box.y1 and box.x0 == pytest.approx(axes_box.x0, abs=1)
    r = fig._get_renderer()
    title = leg.get_title().get_window_extent(r)
    assert title.y0 >= max(t.get_window_extent(r).y1 for t in leg.get_texts()) - 1  # above the entries
    plt.close(fig)


def test_keys_side_by_side_then_wrap():
    style, fig, (ax,) = _axes()
    a, b = _key(ax, style, "a"), _key(ax, style, "b")
    a, b = find_keys(fig)["a"], find_keys(fig)["b"]
    fig.draw_without_rendering()
    assert b.get_window_extent().x0 > a.get_window_extent().x1  # beside
    # a key wider than the axes wraps into rows, filled left to right
    style, fig, (ax,) = _axes({"figure.width": 40})
    leg = _key(ax, style, n=12)
    assert _box(leg, fig).width <= ax.get_window_extent().width * 1.05
    fig.draw_without_rendering()
    at = {t.get_text(): t.get_window_extent() for t in leg.get_texts()}
    assert at["e0"].y0 == pytest.approx(at["e1"].y0, abs=1) and at["e1"].x0 > at["e0"].x1  # e0 e1 ... in a row
    assert at["e11"].y0 < at["e0"].y0
    plt.close("all")


@pytest.mark.parametrize("position", ["right", "below", "inside"])
def test_position(position):
    style, fig, (ax,) = _axes({"legend.position": position})
    leg = _key(ax, style)
    box, axes_box = _box(leg, fig), ax.get_window_extent()
    if position == "right":
        assert box.x0 >= axes_box.x1
    elif position == "below":
        assert box.y1 <= ax.xaxis.label.get_window_extent().y0 + 1
    else:
        assert axes_box.x0 <= box.x0 and box.y1 <= axes_box.y1  # upper left, inside
    plt.close(fig)


def test_none_and_hide():
    style, fig, (ax,) = _axes({"legend.position": "none"})
    assert _key(ax, style) is None and not find_keys(fig)
    style, fig, (ax,) = _axes({"legend.hide": ["a"]})
    assert _key(ax, style, "a") is None and _key(ax, style, "b") is not None
    assert set(find_keys(fig)) == {"b"}
    plt.close("all")


def test_ncol_fixed():
    style, fig, (ax,) = _axes({"legend.ncol": 1})
    leg = _key(ax, style)
    fig.draw_without_rendering()
    xs = {round(t.get_window_extent().x0) for t in leg.get_texts()}
    assert len(xs) == 1  # one column
    plt.close(fig)


def test_key_goes_right_under_another_panel():
    style = resolve_style()
    with style_context(style):
        fig, axes = make_figure(style, height_ratios=[1, 1])
    leg = _key(axes[1], style)
    assert _box(leg, fig).x0 >= axes[1].get_window_extent().x1
    plt.close(fig)


def test_title_raised_over_key():
    style, fig, (ax,) = _axes()
    ax.set_title("Title")
    leg = _key(ax, style)
    fig.draw_without_rendering()
    assert ax.title.get_window_extent().y0 >= leg.get_window_extent().y1 - 1
    plt.close(fig)


def test_plot_uses_style_keys(tmp_path):
    fig = plot_power(values={"n": [1000], "sig_level": [5e-8], "power": [0.5, 0.8]},
                     style_overrides={"legend.position": "right"})
    leg = find_keys(fig)["power"]
    assert _box(leg, fig).x0 >= fig.axes[0].get_window_extent().x1
    plt.close(fig)


def _warnings(sink):
    return [line for line in sink.getvalue().splitlines() if "#WARNING!" in line]


def test_hide_unknown_key_name_warns_once_per_figure():
    from io import StringIO

    from gwaslab_agent.common.log import log_to

    with log_to(StringIO()) as sink:
        style, fig, (ax,) = _axes({"legend.hide": ["maf", "nosuchkey"]})
        _key(ax, style, "maf")
        _key(ax, style, "hue")
        from gwaslab_agent.viz.layers.legend import arrange_all

        arrange_all(fig, style)
        plt.close(fig)
    (line,) = _warnings(sink)
    assert "'nosuchkey'" in line and "'maf'" not in line
    assert "maf, model, power, r2" in line  # the valid names are listed


def test_hide_valid_key_absent_from_figure_does_not_warn():
    """r2 is a key name of regional plots; hiding it on a figure without LD is silent."""
    from io import StringIO

    from gwaslab_agent.common.log import log_to
    from gwaslab_agent.viz.layers.legend import arrange_all

    with log_to(StringIO()) as sink:
        style, fig, (ax,) = _axes({"legend.hide": ["r2", "credible_set"]})
        assert _key(ax, style, "hue") is not None
        arrange_all(fig, style)
        plt.close(fig)
    assert _warnings(sink) == []


def test_key_names_cover_every_drawn_key():
    """KEY_NAMES lists every literal key name passed to draw_key / register_key / key_hidden."""
    import re
    from pathlib import Path

    import gwaslab_agent
    from gwaslab_agent.viz.layers.legend import KEY_NAMES

    root = Path(gwaslab_agent.__file__).parent / "viz"
    patterns = [r'draw_key\([^)]*?name="(\w+)"', r'register_key\(\w+, "(\w+)"', r'key_hidden\("(\w+)"',
                r'_key\(ax, "(\w+)"']
    found = {name for path in root.rglob("*.py") for pattern in patterns
             for name in re.findall(pattern, path.read_text(), flags=re.S)}
    # computed names: phenogram uses the lower-cased legend titles "Color"/"Shape" (or "group")
    found |= {"color", "shape", "group"}
    assert {"r2", "maf", "credible_set", "model", "arc_score"} <= found
    assert found == set(KEY_NAMES)
