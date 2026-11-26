"""Figure layout: size and grid from the style, panels, saving (ARCHITECTURE.md §3 L3 viz).

- :mod:`.figure` — ``figure_size``, ``make_figure`` (figure + gridspec, mm -> inch).
- :mod:`.panel` — ``Panel`` (ordered layers + draw step), ``draw_panel``.
- :mod:`.compose` — the panel core: ``Grid`` (rows x columns of panels, x shared down each
  column), ``compose_grid``; ``Stack`` and ``compose`` for the one-column grid.
- :mod:`.save` — ``save_figure(fig, out, style)``.

Layout code holds no colour, font or size literals: every visual value comes from the
resolved :class:`gwaslab_agent.viz.themes.Style`.
"""
