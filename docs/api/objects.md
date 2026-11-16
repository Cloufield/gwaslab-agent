# Multi-study object

!!! warning "Draft — not in API Reference"
    This page is kept for internal use only. It is **not** linked from the site nav yet. User guide: [Meta-analysis](../MetaAnalysis.md); every op with its CLI flags: [op reference](../reference/index.md).

v5 has one multi-study container, `gl.SumstatsMulti`. The v4 classes `SumstatsPair`, `SumstatsSet`, `Sumstatsp` and `SumstatsT` were removed (two studies are a `SumstatsMulti` with N = 2; the long table is `SumstatsMulti.to_long()`; template alignment is the `harmonize.align_to_template` op).

## SumstatsMulti

::: gwaslab.SumstatsMulti
    options:
      show_root_heading: false
      show_root_full_path: false
      heading_level: 3
      inherited_members: true
      members:
        - __init__
        - merge
        - to_long
        - study
        - filter_value_multi
        - get_lead_multi
        - run_meta_analysis
        - run_meta_regression
        - plot_miami
        - plot_compare_af
        - plot_compare_effect
        - plot_stacked
        - plot_effect_multi
        - to_gsf
      filters:
        - "!^_[^_]"

## load_multi

::: gwaslab.load_multi
    options:
      show_root_heading: false
      heading_level: 3
