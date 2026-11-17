"""Figure layout: size and grid from the style, panels, saving (ARCHITECTURE.md §3 L3 viz).

- :mod:`.figure` — ``figure_size``, ``make_figure`` (figure + gridspec, mm -> inch).
- :mod:`.panel` — ``Panel`` (ordered layers + draw step), ``draw_panel``.
- :mod:`.compose` — ``Stack`` and ``compose``: one vertical stack of panels on one coordinate.
- :mod:`.save` — ``save_figure(fig, out, style)``.

Layout code holds no colour, font or size literals: every visual value comes from the
resolved :class:`gwaslab.viz.themes.Style`.
"""
