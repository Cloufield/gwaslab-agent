# v5 plotting detail gaps (compared with v4 / main 4.2.3)

Review method: render each plot type with the same data and parameters as close as possible, once on the main branch (v4.2.3) and once on version5, and compare the images pair by pair; then read the code on both sides to confirm features that v4 has and v5 is missing, turns off by default, or hard-codes.

- Path convention: the `v4:` prefix means `src/gwaslab_agent/viz/` on the main branch; the `v5:` prefix means `src/gwaslab_agent/viz/` on this branch.
- Categories: **Missing** means the whole feature is absent; **Crude** means v5 has it, but the default is rougher or it cannot be tuned. Pure style differences are not listed.
- Severity: high / medium / low.
- Status markers: the brackets at the start of each item state whether it is fixed and in which stage (updated uniformly on 2026-11-18 according to each stage's progress).
- The following v5-side items have been re-checked: `labels.max: 30`, `highlight_layer` does not pass group, legend `loc` hard-coded, power grid `n_grid=500`, `feature_track` gene names clipped.

---

## 0. Cross-plot common issues (handle first)

| # | Issue | Affected plots | Severity |
|---|---|---|---|
| X1 | **Labels have no collision avoidance and no boundary check.** Of v4's three layouts (repel / elbow arrows / expand-right-tight), only Manhattan keeps one in v5. Region's `lead_labels`, trumpet and phenogram all use a fixed offset, so labels overflow the axes or overlap each other. The schema already has `labels.arrow_style/rotation/text_gap`, but these layers do not read them. **(Fixed in stage 3: `side_labels`; trumpet changed to label rows in stage 4.)** | region, trumpet, phenogram | High |
| X2 | **All parameters controlling "which points to label" are gone.** v4's `anno=True` (Chr:POS), `anno_set`, `anno_alias`, `anno_max_rows`, `anno_sig_level` and per-label style overrides are all missing in v5. v5's `anno` only accepts a column name and only labels leads. **(Fixed in stage 3: `select_labels`, `anno_set`, `anno_alias`; phenogram not wired in, per-label style overrides not done.)** | manhattan, miami, phenogram, trumpet | High |
| X3 | **Scatter points have no outline and uniform size by default.** The academic theme has `edgewidth: 0`, `scatter.size: 3`. Overlapping points blur into a blob; significant points are no longer enlarged by P-value tier (v4 has 4 tiers). The schema has no key to express "size tiers". **(Fixed in stage 2: `scatter.significant_scale` tiers; LD points get outlines.)** | manhattan, region, trumpet, forest | Medium |
| X4 | **Legend position hard-coded.** `v5:plots/qqplot.py:97` is lower right, `plots/power.py:73,115` is upper/lower right. The legends of stratified QQ and power_x sit on top of the curves. v4 uses `loc="best"`. **(Fixed in stage 1.)** | qq_stratified, power, power_x | Medium |
| X5 | **[Fixed, stage 6] No entry point for titles and axis labels.** v4 has parameters for `title`, `mtitle`, `qtitle`, `xlabel`, `ylabel` plus font size and pad; v5's plot_* signatures do not, and `font.title_size` exists but cannot be used. | Almost all plots | Medium |
| X6 | **Default figure size too small.** v5's global default is `figure.width: single` (89 mm), not overridden even for genome-wide plots; all examples must manually add `style_overrides={"figure.width": "double"}`. v4 defaults to 15×5 inches. **(Fixed in stage 2: genome-wide plots default to double column.)** | manhattan, mqq, miami, stacked, snp_density | Medium |
| X7 | **The classic theme only restores the color scheme.** Italic plus 40° labels, light gray arrows, threshold line width 2, point size tiers and v4 figure size are not restored. The schema has keys for the first few, but classic.yaml does not set them. **(Fixed in stage 2.)** | All | Medium |
| X8 | **Gene names are not italic.** With `anno="GENENAME"`, `labels.fontstyle: normal` is used instead of `genes.fontstyle: italic`. **(Fixed in stage 1.)** | manhattan, miami | Medium |

---

## 1. Manhattan / QQ / MQQ / SNP density

**Manhattan**
- **[Fixed, stage 3; `cut_log`, `ylabels`, `ystep` not done] y-axis truncation.** v4 has `cut`, `cutfactor`, `cut_log`, a cut line and a zigzag axis break, plus `skip`, `ylabels`, `ystep` (v4:viz_plot_mqqplot.py:256-266,675,1015; v4:viz_aux_quickfix.py:329,440,585). v5 only has `axes.ylim`. A peak like P≈1e-150 squashes all other signals at the bottom.
- **[Fixed, stage 1] Label count silently truncated.** v4 has `anno_max_rows=40` and logs when exceeded. v5's `labels.max: 30` (v5:themes/academic.yaml:68) drops the rest with nlargest (v5:layers/labels.py:77) without logging. The T2D example therefore lost 10 genes, including IL20RA, DGKB, GCK, ARAP1.
- **[Partly fixed, stage 1: a color per group; `highlight_lim`, `pinpoint` not done] Multi-group highlight and pinpoint.** v4's `highlight` can be a list of lists, each group colored separately, with `highlight_lim`; `pinpoint` lights up a single variant (v4:viz_plot_manhattan_mode.py:57-76,166-180). v5's `highlight_layer` call does not pass group (v5:panels/association.py:150), so only one color is possible, and the schema's "in this order" has no effect.
- **[Missing, medium] Additional threshold lines.** v4 has `additional_line` with colors, and `sig_line=False` turns off the threshold line (v4:viz_plot_manhattan_like.py:238). v5 does not.
- **[Missing, low] x-axis parameters.** v4's `chrpad`, `xpad`, `use_rank`, `xtick_chr_dict`, `drop_chr_start` are hard-coded in v5 (v5:coords/genome.py:23-27). `use_rank` is already implemented, just not exposed. v5 automatically hides chromosome numbers that would overlap, but cannot force all to show.

**QQ / MQQ**
- **[Missing, medium] Stratified QQ bins and colors cannot be changed.** v4 has `maf_bins`, `maf_bin_colors`; v5's `MAF_BINS` is hard-coded (v5:prepare/qq.py:16).
- **[Missing, medium] Other QQ parameters.** v4's `gc=False`, `include_chrXYMT`, `qq_xlim`, `expected_min_mlog10p`, `qq_line_color`, `qtitle` are all absent in v5. λ always excludes X/Y/MT (v5:prepare/qq.py:56); the switch exists but is not exposed, so λ differs slightly from v4 (1.333 vs 1.3344).
- **[Fixed, stages 1–2] The QQ panel of MQQ lost its y-axis title.** v5:plots/manhattan_qq.py:63 sets `show_ylabel=False`. Also, under the academic theme, QQ colors do not match Manhattan.
- **[Missing, low] MQQ layout hard-coded.** `WIDTH_RATIOS=(3,1)`, `WSPACE` not adjustable; v4's `mqqratio` and `qqm` left/right swap are gone.
- **[Fixed, stage 2, 5% x-axis margin; re-checked in stage 5] Under the presentation theme, the rightmost QQ point is half clipped.** Caused by `set_xlim(0, end*1.02)` (v5:plots/qqplot.py:85).

**SNP density (Brisbane)**
- **[Missing, medium] Mean and median reference lines.** v4:viz_plot_manhattan_like.py:247-253.
- **[Missing, medium] Coloring by density.** v4 uses `density_color`, `density_threshold`, with Blues/Reds two-color segments (v4:viz_plot_manhattan_mode.py:107-145).
- **[Crude, low] Markers and annotation.** v4 uses large square markers that look like bars, can annotate top-density variants, and has a y-axis title; v5 uses dots and cannot anno.
- **[Fixed, stage 1] Chromosome widths distorted.** When `sig_level` is set, the x-axis chromosome widths come from the maximum position of the subset (v5:coords/genome.py:72-85); in the BMI example the chromosome widths are clearly distorted.

## 2. Regional / gene track / LD block / panels

> Drawing a single-lead regional plot with only `style="classic"` largely reproduces v4. What is missing is mainly multi-lead and LD analysis capability, academic theme defaults, and the `feature_track` bug.

**Regional**
- **[Fixed, stage 3] Multi-lead regional plot.** v4's `region_ref` accepts a list: each lead has its own color family and shape, variants are colored by the lead with the highest LD, the color bar has one row per lead, and each lead gets a leader line in the same color (v4:viz_plot_regional2.py:177-186,389-394,666). v5's `plot_region(lead: str)` only accepts a single lead (v5:plots/region.py:40).
- **[Missing, medium] LD link.** v4 has `ld_link`, `ld_link_thr` (v4:viz_plot_ld_link.py). v5's `layers/arcs.py:80` registers an `ld_links` layer, but nothing calls it; it is dead code. (Stage 5 decision: keep the layer; wiring it in first needs a prepare function that gets pairwise r² from the VCF and filters by `ld_link_thr`, so it goes into the big pieces that need design.)
- **[Missing, low] Other parameters.** v4's `show_ld_score`, `region_title`, `region_grid`, `region_step` are all absent in v5.
- **[Partly fixed, stages 2–3: on by default, colored by lead; still a full-height vertical line] Lead line off by default.** academic sets `ld.lead_line: false` (v5:themes/academic.yaml:88). When turned on it is a full-height axvline, not v4's "drawn up to the point in the association panel, then through the gene track, colored by lead".
- **[Fixed, stage 2] Lead identifier in the legend.** The legend is hard-coded as "Lead" (v5:layers/ld.py:84); v4 shows the real variant ID with the title "LD r² with variant". Even with no missing values, the legend always has an "NA" entry (ld.py:85 `show_missing=True`).
- **[Fixed, stage 2] Recombination rate axis.** academic sets `ylim: null`, auto-using the maximum (v5:layers/recombination.py:35-39), so the curve reaches the top of the panel and overlaps significant points. v4 fixes it at 0–100, keeping the curve in the lower part.
- **[Fixed, stage 3] Lead and highlight labels have no collision avoidance**, i.e. X1. In practice labels overlap the recombination rate axis labels and overflow the axes.
- **[Partly fixed, stage 2: blue removed from highlight colors; #D55E00 still close to the r² 0.4–0.6 tier] Colors hard to distinguish.** The highlight #D55E00 is almost indistinguishable from the r² 0.4–0.6 tier #FD8D3C; the pink diamond #CC79A7 used for the lead is also unrelated to the color scale.

**Gene track (`plot_track` / `feature_track` in panels)**
- **[Fixed, stages 1 and 3] Edge gene names clipped or missing.** `feature_track` places names at `(start+end)/2` and sets `clip_on=True` (v5:layers/signal_track.py:119). In track.png only "00" of ZNF800 remains and SND1's name is not visible at all. The regional plot uses the `genes` layer, which clamps via `stack_genes`, so it is fine. The two gene track implementations are inconsistent. (Fixed in stage 3.)
- **[Fixed, stage 3] Overlapping names.** feature_track does not count name width when stacking, so GCC1, ARF5, FSCN3, PAX4 crowd together and sit on the lead line. (Fixed in stage 3.)
- **[Fixed, stage 3] Name color.** feature_track names are always black and do not follow the highlight color, inconsistent with the genes layer. (Fixed in stage 3.)

**LD block**
- **[Missing, medium] `ld_block_anno`**: variant name annotation on the left.
- **[Missing, low] Other parameters.** `anno_cell` (r² shown in cells), `ld_block_grid`, continuous colormap, `vmin`, `vmax`, `cbar_label` (v4:viz_plot_ld_block.py:897-938) are all absent; v5's `plot_ld_block` has no corresponding parameters.
- **[Crude, low] Simplified details.** The position bar has no gray background; the color bar title is just "r²", with ticks only at 0, 0.4, 0.8.

**Panels**
- **[Fixed, stage 5] LD block panel has no r² color bar.** v5:plots/panels.py:123 only adds a color bar to arcs. (`plot_panels` adds an r² color bar to each ld_block panel, and the standalone `plot_ld_block` shares it.)
- **[Fixed, stage 6] Dict-style kinds incomplete.** Only association, regional, genes, pip; ld_block, track, arc, chromatin have to be assembled by hand. (Every layer loader can be used as a kind: `{kind: ld_block, vcf: ...}` equals a panel with just that layer.) ~~There is also no per-type default height ratio (v4 is 4/4/2/2/1/3); in panels.png the LD triangle is squashed.~~ (Stage 5: layers panels containing an LD/contact triangle default to height ratio 3, others 1.)
- **[Missing, low] Panel titles.** v4 has `titles`, `title_pos`; v5's titles can only be used as y-axis labels.

## 3. Phenogram / Trumpet / Power / Effect / Forest

**Phenogram**
- **[Fixed, stage 1] Locus marker lines nearly invisible.** v4 uses red 2pt bars spanning the whole chromosome (v4:viz_aux_phenogram.py:1890-1911); v5 uses thin 0.6pt orange lines (v5:layers/ideogram.py:111, academic's `phenogram.line_*`).
- **[Fixed, stage 4] Shape and color cannot encode two columns separately.** v4 has `anno_shape` and `anno_color`, with the legend split into Shape and Color rows (v4:viz_aux_phenogram.py:2385-2590). v5 only has one `group`, and shape and color cycle together (v5:layers/ideogram.py:122-131).
- **[Fixed, stage 5] Label selection parameters (X2).** When the label value is missing, v5 only draws a dot with no text, without falling back to SNPID or Chr:POS.
- **[Partly fixed, stage 4: weight and white halo adjustable; per-label overrides not done] Label style not adjustable.** v4 defaults to bold italic with a white halo and allows per-label overrides; v5 only has `phenogram.fontstyle`.
- **[Partly fixed, stage 4: marker outlines] Other simplifications.** Connector lines have no arrows (v4 uses `-|>`); group markers have no outline, `linewidths=0` hard-coded; without labels, an extra large blue dot is drawn for every locus by default.
- Design change (must be documented): `anno="GENENAME"` no longer auto-annotates genes; `annotate_genes` must be run first.

**Trumpet**
- **[Fixed, stage 4] Label layout.** v4 places labels vertically outside the trumpet mouth, connects them back to points with elbow arrows, and repels them; `anno_x`, `anno_y` can restrict labels to rare, large-effect points (v4:viz_plot_trumpetplot.py:470-575). v5 just writes text offset (2,2)pt next to the point (v5:plots/trumpet.py:111).
- **[Fixed, stage 4, `pinpoint` not done] Point encoding.** v4 has `size` and `hue` encodings with a second legend, plus `pinpoint` coloring; v5 is a single-color scatter.
- **[Fixed, stage 1] Power curves rough.** `n_grid=500` hard-coded (v5:prepare/power.py:46), and the grid is linear on a log x-axis, producing straight segments at the low-MAF end and steps at the high-MAF end. v4 has `n_matrix=1000`, adjustable.
- **[Partly fixed, stage 4: `xlim`, `ylim`] Several parameters.** `xscale`, `or_to_rr`, `yscale_factor`, `xlim`, `ylim`, `xticks`, `title`, `xlabel`, `ylabel`.
- **[Fixed, stage 4] Too much blank space at the left end of the x-axis.**

**Power / power_x**
- **[Fixed, stage 2] Ordered quantities use a categorical palette.** v4 uses a continuous cmap, so the order is visible (v4:viz_plot_trumpetplot.py:692-703); v5 uses categorical colors (v5:plots/power.py:35,108).
- **[Fixed, stage 1] Legend covers curves (X4); curves are stepped.** The latter has the same cause as Trumpet.
- **[Missing, low] Parameters not exposed.** `maf_range`, `beta_range`, `ylim`, linear x-axis, upper branch only.

**Effect (single study)**: v5's image is better (the 95% CI is clearer than v4's ±1 SE); what is missing is customizability.
- **[Fixed, stage 7] Encoding parameters.** `hue` only exists at the L3 layer and is not exposed by `Sumstats.plot_effect`; `size` and `style` do not exist at all. (Now has `hue`, `size`, `shape`.)
- **[Fixed, stage 7, `rename_dic` not done] Grouping and sorting.** v4's `group`, `y_sort`, `gap`, `rename_dic`; v5 always sorts by CHR/POS. (`order`, `group`; renaming uses the column given by `label=`.)
- **[Fixed, stage 5] EAF side bar not fixed to 0–1.** In the example it is 0–0.8, making bar length comparisons misleading.
- **[Missing, low] Text parameters.** Title and axis label parameters hard-coded.

**Forest**
- **[Fixed, stage 1] Square size barely changes with weight.** v5 interpolates the diameter between 3–5pt by √w (v5:plots/forest.py:93); in v4 the area is proportional to the inverse-variance weight (v4:viz_plot_forestplot.py:302-320).
- **[Fixed, stage 1] Vertical dashed line at the pooled estimate** (v4:viz_plot_forestplot.py:358).
- **[Fixed, stage 1] Text column headers.** v4 has "Groups", "Odds Ratio", "[95% CI]" (v4:viz_plot_forestplot.py:383-387).
- **[Fixed, stages 1 and 4] Squares and diamonds have no black outline;** colors and column widths cannot be changed. (Outlines added in stage 1; colors and column widths adjustable in stage 4.)
- v5 adds group headings and per-group Q/I², better than v4.

## 4. rg / Sankey / other plots

**Entire types removed; need to decide whether to replace**
- **[Missing, medium] `gl.plot_lead_overlap`** (in v4, Venn / UpSet of lead overlap across studies): v5 has no replacement plot. `get_lead_multi()` only gives a table; `common/extras.py:19` still registers matplotlib-venn.
- **[Missing, medium] `gl.scatter`** (scatter of any two columns, with error bars, regression line, "y=a+bx, p, r" text, 45° line): v5's `layers/regression.py` is only used inside compare_effect and compare_af, with no public entry point.
- **[Partly fixed, stage 6: whole bundle expanded, three-line labels, ALT − REF, variant line; sashimi line width not done] AlphaGenome.** v4's `plot_ag_tracks` draws an entire bundle at once; REF/ALT use interleaved half-height axes with allele labels and a variant line; y labels are three lines (tissue / CURIE / assay); sashimi line width encodes the junction. v5 draws only one track per entry, REF/ALT overlaid on the same axis, and labels show only the name. (`kind: alphagenome` gives one panel per track in a bundle; REF/ALT overlaid on the same axis with an ALT − REF panel below, not following v4's interleaved half-height axes.)
- **[Fixed in the cleanup before stage 5, now points to `gwaslab_agent.viz.prepare.bundles`]** `data/legacy_module_map.json:126` maps alphagenome to `gwaslab_agent.viz.plots.alphagenome`, which does not exist. The same file has 5 more mappings for non-plotting modules whose targets do not exist (`gwaslab_agent.common.decorators`, `gwaslab_agent.analysis.runners.command`, `gwaslab_agent.analysis.runners.python`, `gwaslab_agent.analysis.r.susie2`, `gwaslab_agent.analysis.plink_filter`); these are outside the scope of this list and were not changed.

**rg heatmap**
- **[Fixed, stage 4] Half-matrix mode.** v4 draws significance squares in the lower triangle and writes rg values in the upper triangle (bold, same color as the color bar), and also has full and nb modes (v4:viz_plot_rg_heatmap.py:292-320). v5's `show_rg=True` replaces the asterisks in every cell with black text while squares scale as usual (v5:plots/rg_heatmap.py:64-67), so numbers sit on small squares or land in empty space, and the asterisks are gone. (Done in stage 4.)
- **[Fixed, stage 4] Significance rules hard-coded.** Asterisks are fixed as * raw P / ** FDR(BH) / *** Bonferroni (v5:prepare/rg.py:85-87). v4's `sig_levels` list, `corrections`, `panno_texts`, `fdr_method` are all gone. (Fixed in stage 4.)
- **[Fixed, stage 4] Cell grid lines and ticks removed.** Small squares or missing cells are hard to map to rows and columns. (Fixed in stage 4.)
- Note: `p1order` did not take effect when rendering v4, so the two versions used different trait sets for rg; only the drawing style was compared.

**Sankey**
- **[Fixed, stage 4] Semantic colors lost.** v4 uses ordered blues for MAF, red / orange / gray for P, a purple gradient for BETA (v4:viz_aux_sankey.py:28-30,212-225); v5 uses the categorical palette throughout (v5:plots/sankey.py:77-81). (Fixed in stage 4.)
- **[Fixed, stage 4] Parameters reduced.** Alpha, node width and curvature are hard-coded constants (v5:plots/sankey.py:20-22). `stage_labels`, `colors`, `link_alpha`, `title` are not exposed; `column_map`, `beta_bins`, `gap_frac` are supported in the prepare layer but not passed up. (Fixed in stage 4.)
- **[Fixed, stage 4] With `color_by="source"`, node and flow colors do not match.** The node color band uses the inflow key while the outgoing ribbon uses the source category key, visible in the docs example sankey_three. (Fixed in stage 4.)
- **[Fixed, stage 4] No white separator lines between node color bands.** (Fixed in stage 4.)

**arc**
- **[Fixed, stage 4] Score coloring must be enabled explicitly.** v4 colors automatically whenever there is a score column; v5 requires `score_col`.
- **[Fixed, stage 2, `arcs.outline_alpha`] Outlines too heavy.** Outlines are fully opaque at 0.6pt (v5:layers/arcs.py:67), so many arcs blur together; v4 outlines are semi-transparent at half the line width.
- **[Fixed, stage 4] Color bar ticks crowded and covering arcs on the right.** v4 shrinks the color bar into the panel.

**credible sets**
- **[Fixed, stage 4; non-CS points turned gray in stage 2] Marker shapes and colors.** Each CS no longer uses a different shape (v4 cycles X/o/^/s/D); v5 uses dots throughout, indistinguishable in grayscale print. Non-CS points are light blue, too close to CS#1; v4 uses gray X.

**associations**
- **[Partly fixed, stage 4: text color; parameters not done] Text color and parameters.** Text on dark cells is always black; v4 switches automatically between black / white. `vmin`, `vmax`, `center`, `fmt`, `sort` are not adjustable. (Text color fixed in stage 4; parameters untouched.)

**gwheatmap (phe_heatmap)**
- **[Fixed, stage 4] No −log10P point size legend.** The legend currently only has Cis/Trans, so it is unclear what point size represents.
- **[Fixed, stage 2, `scatter.dense_alpha`] Opaque.** alpha 1.0, so many points on the cis diagonal hide each other; v4 uses 0.5.
- **[Fixed, stage 7] Top density / Manhattan panel `add_b` is gone.** Off by default in v4. (`manhattan=True`, height `gwheatmap.top_ratio`.)
- **[Fixed, stage 2, `thresholds.color`] Separator lines are light blue**, competing with data points for attention; v4 uses gray.

**DAF / compare_af histogram**
- **[Fixed, stage 1] Values outside [0,1] are cut off.** Bins are hard-coded as `linspace(0,1,41)` (v5:plots/compare_af.py:68), so variants with RAF outside [0,1] are dropped, while showing these values is exactly the purpose of this diagnostic plot.
- **[Fixed, stage 1] Crowded layout at default size.** The legend covers data and ticks, the right plot's ylabel touches the left plot, and outliers look too thick.
- **[Missing, medium] Outlier variant table unavailable.** v4 returns `(fig, outliers)`; v5 only returns fig.

## 5. Two-study / multi-study plots

**Miami**
- **[Fixed, stage 1] Label truncation (same issue as X2 and section 1).** The default limit is 30, so the BMI panel lost about 10 gene names, including GON4L, STK39, HHEX.
- **[Crude, medium] Both panels forced to the same y-axis range.** v5:plots/miami.py:95 uses the maximum of the two studies to set one ylim, squashing the BMI panel's peaks at the bottom; in v4 each half sets its own range. There is currently no switch.
- **[Fixed, stage 3, `per_study`] Panels cannot be configured separately.** In v4 any mqq parameter can take a 1/2 suffix (e.g. `anno_set1`, `sig_level2`, `pinpoint`, `additional_line`, see v4:viz_plot_miamiplot2.py:397). In v5 only `highlight_by_study` can be set per study. (Changed to `per_study` in stage 3; see progress below.)
- **[Crude, low] Chromosome labels.** The lower panel has no ticks, overlapping chromosome numbers are hidden, and the middle gap is wider.

**Stacked (regional)**
- **[Fixed, stage 1] No recombination rate.** `regional_panel` itself supports `recombination`, but `_build_regional` in `v5:panels/kinds.py:96-105` does not pass it in, so it never appears in stacked regional plots. **This is a wiring omission and cheap to fix.**
- **[Fixed, stage 3] Multi-reference-variant LD not supported.** Same issue as multi-lead in section 2.
- **[Missing, medium] No entry point for chromatin tracks.** v4 has `region_chromatin_files`, `region_chromatin_labels`, `region_chromatin_height`; v5 can only assemble them by hand in `plot_panels`.
- **[Fixed, stage 2] Lead vertical line across panels off by default.** v4 draws a red dashed line across all panels by default.
- **[Crude, medium] Panel titles and heights.** v4 writes titles at the top left of panels, and `mqq_height`, `gene_track_height`, `region_hspace` are adjustable; v5 puts the name into the y-axis title, and `PANEL_ASPECT` is hard-coded.
- **[Fixed, stage 3, merged gene tracks] Gene track.** Only one row (MC4R) is drawn in the example; needs to be re-checked with the same region.

**Stacked (genome-wide)**
- **[Fixed, stage 6] Mode cannot be chosen per panel.** v4's `mode="mqq"` and `pm=[...]` can mix Manhattan and QQ row by row. (`plot_stacked(qq=True)`, per study with `per_study={"BMI": {"qq": True}}`; in YAML, `kind: association` plus `qq: true`.)
- **[Partly fixed, stage 3: `per_study` can set `anno`, `anno_set`; `anno_style`, pinpoint not done] Annotation cannot be set per panel.** v4 has `anno_set1/2`, `anno_style`, and per-panel pinpoint.

**compare_effect**
- **[Partly fixed, stage 3: side label avoidance, label selection function; `anno_min`, `anno_diff`, `anno_het` not done] Annotation capability.** v4 supports `anno=True`, a column name, GENENAME or dict, `anno_het`, `anno_min` and `anno_diff` filters, and groups labels on either side of the diagonal for avoidance with arrows (v4:viz_plot_compare_effect.py:940). v5 only has annotate with a fixed (3,3) offset (v5:plots/compare_effect.py:84-89).
- **[Crude, medium] Only one regression text left.** v4's `reg_text` has three modes (full, r, r2), with jackknife r SE, `reg_box`, `null_beta`, and P formatted like 2.13×10⁻³; v5 only has a fixed single line "P = 0.002".
- **[Missing, medium] OR mode, etc.** `mode="OR"`, `maf_level`, `allele_match`, `include_all` are all gone; v5 only accepts BETA/SE (v5:prepare/compare.py:146).
- **[Fixed, stage 1] Error bars same color as points.** The Height cluster blurs into an orange blob; v4 uses light gray #cccccc, drawn behind the points.
- **[Fixed, stage 1] Regression line same color as "Height only".** Both are #D55E00 (academic.yaml:117), so it is unclear which line is the fit; v4 uses a light gray dashed line.
- **[Fixed, stage 1] Only one heterogeneity legend entry left.** v5 only has "Heterogeneity FDR < 0.05", missing the non-significant Phet entry; v4 has a "Heterogeneity test:" subheading with one black-edged and one white-edged entry. The het plot's legend title also overlaps the diagonal.
- **[Fixed, stage 5] Formatting details.** P in the legend is written "5e-08", v4 uses 5×10⁻⁸; x-axis tick labels overlap. (P is already 5×10⁻⁸; the docs image was outdated; at most 5 ticks on both axes; regression text uses a true minus sign.)

**effect_multi**
- **[Fixed, stage 7] Columns and groups cannot be mapped.** No `size`, `hue`, `style` mapping, no `group`, `y_sort`, no title. Overall visuals are better than v4. (Color is fixed to study; `size`, `shape`, `order`, `group`, `title` now exist.)

**compare_af**
- **[Fixed, stage 1] Legend out of bounds.** The long legend of the right histogram covers the left scatter plot; the y-axis shows a "1e6" offset marker. The regression line is a solid orange line covering the diagonal. Cheap to fix.
- The two issues in section 4 DAF, [0,1] truncation and no outlier table, also exist here.

**SNP density**
- **[Fixed, stage 1] Axis distorted when `sig_level` is set.** v5 first filters the significant subset, then builds `GenomeCoord` from that subset only (v5:plots/snp_density.py:62-72), so chr7 is stretched and chromosomes without significant loci disappear. The axis should be built from the whole genome.
- Coloring by density and mean lines are missing; see section 1. In real plots v4's mean line is drawn at y≈0, likely a bug in v4 itself.

---

## 6. Suggested priorities

**Cheap and visible (suggested first)**
1. `feature_track` gene name clipping and overlap: reuse the `genes` layer's clamping and avoidance, or simply merge them into one layer.
2. Wire recombination rate into stacked regional plots (`kinds._build_regional`).
3. SNP density builds the axis from the whole genome when `sig_level` is set.
4. Restore `labels.max` to 40 and log on truncation; `anno="GENENAME"` italic by default.
5. `highlight_layer` passes group, supporting multiple group colors.
6. Change legend position to `best` for QQ, power, compare_af. Restore the y-axis title of MQQ's QQ panel.
7. compare_effect: error bars light gray, regression line a neutral color, add the non-significant Phet legend entry. DAF histogram does not truncate [0,1].
8. Power curves use a log grid; thicker phenogram marker lines; forest square area proportional to weight, restore the pooled estimate line and headers.

**Stage 1 status (2026-11-17)**: all 8 items above are done.

Changes made:
- **`feature_track`**: name row assignment and boundary clamping now use `stack_genes`.
- **Stacked regional plot**: recombination rate wired in, and the same for plot_panels' regional panel (default `recombination: true`). The recombination rate axis title is written only once per figure.
- **SNP density**: axis now built from the whole genome.
- **Labels**:
  - `labels.max` changed to 40, logs on truncation;
  - GENENAME labels use `genes.fontstyle`.
- **Highlight**: each highlighted locus takes colors from `highlight.colors` in order.
- **QQ, power**: legends use `best`; MQQ's QQ panel has its y-axis title back.
- **compare_effect**:
  - error bars use `errorbar.dense_color` (light gray);
  - regression line changed to #333333;
  - non-significant Phet legend entry added;
  - legend moved outside the axes.
- **compare_af**: the histogram no longer cuts values outside [0,1], y-axis ticks use k/M form, legend moved above the histogram.
- **Power curves**: grid changed to log spacing, then interpolated along β; no more steps.
- **Phenogram**: locus lines thickened to 1.5pt, leader line width has its own key `leader_linewidth`.
- **Forest**:
  - square area proportional to weight (`errorbar.weight_size`), squares and diamonds get black outlines;
  - a pooled estimate dashed line per group;
  - headers added.

Issues seen while rendering stage 1 but not handled in that stage:
- The second highlight color #0072B2 is too close to chromosome blue (theme tuning in stage 2).
- In stacked, the recombination rate curve covers data points; the academic theme's `recombination.ylim` is still auto (stage 2).
- ~~In stacked regional `genes` layer, gene names cover gene bodies, and bottom-row names are clipped.~~ (Fixed when gene tracks were merged in stage 3.)
- In Phenogram, loci with missing label values draw only a dot (handled by the stage 3 label selection function).

**Stage 2 status (2026-11-17)**: theme defaults restored, and renders compared with v4 one by one.

Mechanisms:
- **Genome-wide plots default to double-column width**: `Style.explicit` records keys explicitly set by the user or theme. `genome_wide(style)` changes the width to double only when `figure.width` has not been explicitly set. Applies to manhattan, mqq, miami, snp_density, stacked genome-wide.
- **Scatter size tiers**: `significance_sizes` enlarges at three tiers, P < 5e-4, P < suggestive, P < sig_level, up to `scatter.significant_scale` times (diameter).
- **Ordered colors**: `ordered_colors(style, n)` interpolates `sequential.colors` from light to dark, used for power curves and stratified QQ. A single QQ series uses the first chromosome color.

academic theme:

| Item | New default |
|---|---|
| Significant point scale factor | `significant_scale` 1.6 |
| Dense point alpha | `dense_alpha` 0.5 (used by phe_heatmap) |
| Highlight colors | No blue |
| LD point outline | #4D4D4D, 0.3pt |
| Lead vertical line | On by default |
| Recombination rate y-axis | Fixed 0–100 |
| Ordered colors | `sequential.colors` #9ECAE1 → #08306B |
| arc outline | Semi-transparent 0.6 |

classic theme:
- `significant_scale` set to 1.4. v4's `marker_size=(5,20)` is area, giving significant points a diameter of about 4.5pt. v5's base point is 3.5pt; ×2 would clump, ×1.4 gives about 4.9pt, matching v4.
- Labels italic, rotated 40°, light gray leader lines.

LD legend:
- The lead variant ID is written into the legend; NA is shown only when non-lead variants lack r².
- The legend is split in two: the top row is the r² tiers, the bottom row is NA and lead. This way long IDs do not widen the tier columns or hit the recombination rate axis.

Other:
- The stratified QQ legend sits below the λGC text, no longer overlapping.
- Stratified QQ's x-axis gets a 5% margin.
- In credible sets, points not in any set use `ld.missing_color`.
- phe_heatmap separator lines use `thresholds.color`.

Issues seen while rendering stage 2 but not handled in that stage:
- In stacked regional plots, the recombination rate ticks of the upper and lower panels meet at the boundary, so "100" and "0" are very close (handled together with the stage 3 stacked layout).
- v5's default figure size follows journal dimensions and is much smaller than v4. So even with the same absolute point size as v4, dense peaks still look heavier. Whether to further reduce the base point size for genome-wide plots is deferred to stage 3.

**Stage 3 progress**

- **Comparison scripts**: located in `examples/7_visualization/v4_compare/`.
  - `render_v4.py` renders the v4 versions of the docs images in a v4 environment;
  - `compare.py` places them side by side with the output of `render_all.py` and generates `index.html`.
- **Label layer (1/6)**: `layers/labels.py` adds `side_labels` for placing labels beside points.
  - region's lead labels, trumpet and compare_effect all switched to it.
  - It reads the same `labels.*` group as the label row above Manhattan: arrows, gaps at both ends, font.
  - Placement rule: each label tries, in order, the same height on the preferred side, up to 4 rows above and below, then the other side, and takes the first free slot. A free slot must be inside the axes and must not cover placed labels, legends or the annotated points. Labels with no free slot are not drawn, and the function returns the number actually drawn.
  - compare_effect points labels away from the diagonal.
  - Labels compute positions in point units, so they are drawn after the axis ranges are fixed. `draw_panel` sets the x range before drawing layers.

  Remaining issues: in dense plots such as compare_effect's heterogeneity plot, labels still cover unannotated points. Also, the default label count (`labels.max` = 40) is too many for scatter plots. Both are left to the next step, the label selection function.
- **Label selection function (2/6)**: new `select_labels` in `viz/prepare/labels.py`. Manhattan, MQQ, Miami, stacked (both association and regional panels), region, trumpet and compare_effect all switched to it.
  - Rules:
    1. When `anno_set` is given, it replaces each plot's default candidates (lead, lead plus highlights, largest effect, heterogeneous variants);
    2. Label text comes from the `anno` column. The pseudo-column `CHR:POS` can also be used, or `GENENAME` (nearest gene when the table lacks that column);
    3. Missing text falls back to `CHR:POS`;
    4. `anno_alias` overrides the text of given variants;
    5. Sort by importance, truncate to `labels.max`, log on truncation.
  - All 7 ops above gained `anno_set: list[str]` and `anno_alias: dict[str, str]`. Giving only `anno_set` or `anno_alias` without `anno` raises UsageError.
  - The label count limit is still controlled by the style key `labels.max`; no separate parameter.
  - The op manifest and `docs/reference/viz.md` were regenerated. Line counts in the other `docs/reference` files (architecture, modules, explorer) were already out of date and belong to a separate uncommitted documentation effort, so they were not touched this time.
  - Remaining issues:
    - When only `anno_set` is given, all panels use the same one. Per-study settings are left to "per-panel parameters".
    - With `CHR:POS` labels, the X chromosome shows as 23 from the data, not converted to X.
    - phenogram is not wired in yet.
    - Side labels may still cover unannotated points.
- **Per-panel parameters (3/6)**: `plot_miami` and `plot_stacked` gain `per_study={"study name": {...}}` to override shared parameters for a single study; `highlight_by_study` is removed (highlighting becomes shared `highlight` plus `per_study`).
  - Keys settable per study (`panels/kinds.py`): for genome-wide panels, `anno`, `anno_set`, `anno_alias`, `highlight`, `sig_level`, `suggestive_level`, `window_kb`; for regional panels, `anno`, `anno_set`, `anno_alias`, `highlight`, `sig_level`, `lead`.
  - A nonexistent study name, or a key that cannot be set per study (e.g. `build`, `style`), raises UsageError.
  - The two Miami panels each use their own threshold lines and labels; the y range is computed from the smaller `sig_level`, keeping the panels symmetric.
  - Incidental fix: stage 1's `plots/forest.py` imported `matplotlib.pyplot` directly, violating ruff's TID251 rule; changed to read `matplotlib.rcParams`.
- **y-axis truncation (4/6)**: new `YAxis` in `viz/coords/yaxis.py`, used as the -log10(P) y-axis of genome-wide panels. The genome-wide panels of Manhattan, QQ, MQQ, Miami and stacked all use it.
  - Implementation: a matplotlib function scale compresses the axis while the data stays as raw -log10(P). So the scatter, threshold line, highlight and label layers need no coordinate conversion, and the `Coordinate` protocol needs no extension (item 3 of the original plan).
  - New style keys (no op parameters, alongside `axes.ylim`):
    - `axes.cut`: the part above this value is compressed;
    - `axes.cut_share`: the fraction of axis height taken by the compressed part, default 0.25. The compression factor is computed from the highest point, replacing v4's `cutfactor` and the `cut=True` auto mode;
    - `axes.cut_line_color`: color of the dashed line at the cut;
    - `axes.skip`: y-axis start; points below it are not drawn;
    - `axes.break_size`: size of the zigzag axis-break mark on the y-axis spine, one drawn at `cut` and one at `skip`.
  - Ticks: evenly spaced integer ticks below the cut; one tick at the cut; a few above the cut showing uncompressed original values, kept away from the cut tick.
  - When `axes.ylim` is given, `skip` has no effect, but `cut` still does.
  - These keys were added to the common keys table in `docs/Styles.md`.
  - Not done: v4's `cut_log` (log compression), `ylabels`, `ystep`. Regional plots do not support truncation.
- **Multi-lead (5/6)**: `lead` in `plot_region` and `plot_stacked` (and the regional panel of `plot_panels`) becomes `list[str]`; a single lead is written as `lead=["rs1"]`. Passing a string raises UsageError suggesting the new form.
  - Data: `join_ld` in `prepare/region.py` computes r² for each lead. `R2` takes the maximum across leads, and a new column `LEAD_GROUP` records the lead with the highest r² (v4's rule).
  - Coloring: with multiple leads, a variant takes its lead's color and shape, lighter for lower r². New style keys `ld.multi_colors` and `ld.multi_markers`; academic uses Okabe-Ito colors, classic uses v4's colors. More leads than colors raises UsageError. Lead vertical lines and gene highlights are also colored by lead.
  - r² legend: with multiple leads, a set of framed color bars above the panel, one per lead, with the lead's shape at the left end of the frame and the name to the left of the frame. stacked draws it only once, on the topmost regional panel, with colors mapped by lead order, so studies should keep the same lead order.
  - Label avoidance: side labels now also avoid inset axes inside the panel (color bars, grids) and axes-positioned text.
  - Incidental fixes:
    - `SumstatsMulti.plot_stacked` previously did not pass `lead` to the plotting function, so in regional mode the given lead was always ignored.
    - `gwaslab-agent dev structure --check` had been failing since stage 1; earlier commits only ran the ruff, manifest and skill checks, so it was not caught. Fixed:
      - merged the duplicate `highlight_groups` in `prepare/trumpet.py` and `prepare/manhattan.py`;
      - moved the regional inputs of the `plot_stacked` op into `_stacked_region_inputs`;
      - moved `region_genes` and `region_recombination` into `sumstats/viz_data.py`, bringing `mixins/viz.py` back within its baseline line count.
  - Not done: when studies in stacked have different lead lists, only the topmost panel has a legend.
- **Merged gene tracks (6/6)**: `genes` (the regional gene track) and `feature_track` (the GTF/BED track of `plot_track` and `plot_panels`) share `draw_features` in `layers/genes.py`.
  - Row assignment: both use `stack_genes` plus `name_bp_per_char` (`prepare/region.py`); name width counts toward occupancy, and names are centered on the visible part and clamped inside the window. ZNF800 and SND1 names are complete; GCC1, ARF5, FSCN3, PAX4 no longer overlap.
  - The y range is fitted in points (pt), so names in the top and bottom rows stay inside the panel, with an extra 0.2-row margin outside. Bottom-row names in stacked are no longer clipped.
  - Names carry direction arrows, uniformly written as `NAME →` / `← NAME`. Name color follows the gene color by default (highlighted genes use the highlight color); `tracks.label_color` becomes nullable, and academic sets it to null.
  - Genes with exons are drawn as a line plus boxes; without exons, genes are drawn as a line, and `feature_track` BED intervals as boxes.
  - Panel height: the gene track's height ratio is computed as "rows × `genes.fontsize` × 2.8" (`row_height_pt`), replacing the fixed `ASPECT_WITH_GENES`. region, stacked and panels share `STUDY_ASPECT`.

**Stage 4 progress**

- **rg half-matrix (1/8)**: `show_rg` in `plot_rg` changes from bool to `"none"`, `"upper"`, `"all"`.
  - `"upper"`: the upper triangle shows rg values, bold, in color-scale colors; the lower triangle draws squares and asterisks as usual. Requires `order` so both axes have the same traits. Corresponds to v4's `rganno="half"`.
  - `"all"`: every off-diagonal cell shows only the value, with asterisks appended. Corresponds to v4's `rganno="full"` plus `nb`.
  - Value color: taken from the color scale, pulled toward `labels.color` as the value approaches 0, so values near 0 are not unreadable from being too light (v4's RdBu gives white text near 0). Font size shrinks with cell size so values stay inside cells.
  - Asterisk rule: new parameter `stars`, a list of correction methods ordered from loosest to strictest; passing the k-th rule gives k stars. Default `["none", "fdr", "bonferroni"]`, same as before; `[]` means no asterisks. All rules share one `sig_level`.
  - `order` now defines both axes, and the matrix is square. Previously rows took `p1` and columns `p2`, and Height appeared only in rows.
  - Cell grid lines restored, with new style keys `heatmap.grid_color`, `heatmap.grid_linewidth`, `heatmap.value_fontweight`.
  - `heatmap` layer: text on squares switches automatically between black and white (white on dark full cells), which also fixes the associations heatmap; asterisks moved down to the cell center.
  - Not done: v4's multiple `sig_levels`, `fdr_method="by"`. The shrunken value font size is not in the theme's font size table.

- **Sankey semantic colors (2/8)**:
  - Preset stages use ordered color scales (v4's colors), with new style keys `sankey.maf_colors` (dark blue to light blue), `sankey.p_colors` (red, orange, gray), `sankey.beta_colors` (dark purple to light purple). When the number of BETA bins differs from the number of colors, colors are interpolated along the scale. Other stages take `palette` in category order.
  - Previously hard-coded constants become style keys: `sankey.link_alpha`, `sankey.node_width`, `sankey.node_gap`, `sankey.curvature`. White lines added between node color bands (`sankey.separator_color`, `sankey.separator_width`).
  - New parameters: `stage_labels`, `colors` (per-category color overrides), `beta_bins`. `column_map` is not exposed; following v5 convention, rename columns first. No `title`.
  - Fixed node and flow colors not matching with `color_by="source"`: in `source` and `target` modes, each node draws a band in its own color.
  - Incidental fixes:
    - Nodes were sorted alphabetically by category name (the P stage became Non-significant, P<5e-6, P<5e-8); now in preset order, with the first on top;
    - Flows are stacked by the positions of their destination and source, with fewer crossings;
    - BETA bin thresholds were applied from large to small, so the top bin `|BETA|>0.3` never appeared; corrected.

- **Forest (3/8)**: square area by weight, the pooled estimate dashed line, headers and outlines were done in stage 1. This round adds adjustable options, with new style keys:
  - `forest.study_color`, `forest.summary_color`: colors of study squares and the pooled diamond; null means the first two palette colors;
  - `forest.table_width`: width of the right text columns relative to the plot column;
  - `forest.decimals`: decimal places in the text columns.

  Not done: random-effects pooling, per-study colors.
- **Trumpet (4/8)**:
  - Labels arranged in two rows as in v4: positive effects above the trumpet mouth, negative below, vertical or slanted per `labels.rotation`, with elbow leader lines back to the points. The axes reserve a band for each label row, y ticks stay within the data range; with labels, the legend moves to the right, stacked starting below the upper label band.
  - By default only the largest effect per locus (`highlight_window_kb`) is labeled. `anno_max_maf` and `anno_min_effect` correspond to v4's `anno_x` and `anno_y`, labeling only rare, large-effect points; `anno="GENENAME"` works together with `build`.
  - New `hue` (color by a categorical column, with legend), `size` (scale area by a numeric column, with legend), `xlim`, `ylim`. The x-axis starts by default at the order of magnitude of the smallest MAF, so there is no large blank area at the left end.
  - The `labels` layer gains `below=True`, placing labels below the points.

  Not done: `xscale`, `or_to_rr`, `yscale_factor`, `title`, `xlabel`/`ylabel`, `xticks`; v4's repel; power curve grid (listed separately).
- **Phenogram (5/8)**:
  - `plot_phenogram` gains `shape` and `color` parameters (corresponding to v4's `anno_shape`, `anno_color`), so shape and color encode two columns separately; `group` still means one column determining both shape and color. Each locus draws one marker per (shape, color) combination.
  - When the two columns differ, the legend is split into Shape and Color rows, with Shape-row markers colored by `phenogram.legend_color`; when they are the same column, it is still one row.
  - New style keys: `phenogram.fontweight`; `phenogram.halo_width`, `phenogram.halo_color` (white label halo, default 1.5pt); `phenogram.marker_edgecolor`, `phenogram.marker_edgewidth` (marker outline, previously hard-coded to 0).
  - Internal: `phenogram_hits` outputs `shape_index`, `color_index`, and the block's `groups` becomes (shape, color) pairs.

  Not done: falling back to rsID or Chr:POS when label values are missing (X2); connector arrows; per-label style overrides. Also, academic's `phenogram.line_color` is the same as the second color of `phenogram.colors` (#D55E00), so with color encoding the second category's markers match the locus line color; consider changing the line color later.

- **gwheatmap (6/8)**:
  - New −log10(P) point size legend, placed below the Cis/Trans legend. Point area grows linearly with the value, from `scatter.size` to the new key `scatter.size_max` (academic 6pt, presentation 10pt); previously it was linear in diameter with the upper limit borrowed from `highlight.lead_size` (5pt), so size differences were barely visible.
  - Legend example values are rounded: three evenly spaced values within the range, rounded to the order of magnitude of the spacing (e.g. 7.3–90 gives 10, 50, 90).
  - At single-column width, chromosome tick labels crowd together; now each is checked and skipped if it collides with the previous one.
  - `layers/scatter.py` gains `area_sizes` and `size_legend`, and trumpet's `size=` also uses them.

  Not done: the top density / Manhattan panel `add_b` (off by default in v4). ~~Chromosome ticks of other genome-wide plots such as Manhattan are not thinned the same way.~~ (Re-checked: `GenomeCoord.decorate` already thins with `_visible_labels`; single-column Manhattan shows 1, 3, 5…X.)

- **Arc (7/8)**:
  - `score_col` defaults to `"auto"`: when the BEDPE `score` column is numeric, color by it automatically (same as v4); `None` or `"none"` turns it off. The `score:` of the `arcs` layer in panels layouts is also auto by default. The column used is recorded in the table's `attrs["score_col"]` and written to the log.
  - The color bar no longer covers arcs: a band above the arcs holds the color bar, with the name to its left and at most three ticks. The band height is computed in points, taking at most half the panel.

  Not done: color bar position and width not adjustable (constants).

- **Credible sets (8/8)**:
  - Each credible set uses a different shape (new style section `credible_sets.markers`: o ^ s D v P), colors still from palette, distinguishable in grayscale print; set markers get a thin white outline (`credible_sets.edgecolor`, `credible_sets.edgewidth`). Points not in any set use `ld.missing_color` and `credible_sets.other_marker`.
  - The legend no longer covers points at the top right: for a single `plot_pipcs` plot it goes in a row above the axes (like the LD legend); for PIP panels in stacked / panels it goes to the right of the panel to avoid hitting the panel above. `draw_pipcs(legend=)` takes "above" / "right" / None.

  Not done: v4's non-CS points are gray X; v5 keeps gray dots (changeable via `credible_sets.other_marker`).

Stage 4 is complete.

**Stage 5 progress (second round of "cheap and visible")**

- **`CHR:POS` labels**: `chr_pos` writes 23/24/25 as X/Y/MT (per the species' chromosome table); all labels using `anno="CHR:POS"` or falling back to Chr:POS benefit.
- **Phenogram**: missing label values fall back to `CHR:POS` (same as other plots), instead of drawing a dot with no text. academic's `phenogram.line_color` changed to dark red #B2182B, no longer the same as the second marker color #D55E00. The phenogram images in the docs were regenerated.
- **Effect**: the EAF side bar is fixed to 0–1, so bar lengths can be compared across plots. The clipped rightmost QQ point under the presentation theme was re-checked; stage 2's x-axis margin already solved it.
- **Chromosome tick thinning**: re-checked that Manhattan and other genome-wide plots are already thinned in `GenomeCoord`; no change needed.
- **`ld_links`**: keep the layer; wiring in v4-style `ld_link` needs a pairwise-LD prepare step, moved to the part that needs design.
- **Panels**: ld_block panels carry their own r² color bar (in the empty lower-right corner); without `height_ratio`, triangle panels default to 3 and tracks to 1, so the LD triangle in panels.png is no longer squashed.
- **compare_effect**: at most 5 ticks on both axes, so labels like −0.125 no longer overlap at single-column width; negative numbers in the regression text use a true minus sign, and −0.00 is written as 0.00. Docs images regenerated (legend P shows as 5×10⁻⁸).

**Big pieces that need design**
- General label layout (avoidance, leader lines, grouping by diagonal or direction), shared by region, trumpet, phenogram and compare_effect (X1).
- Label selection parameter set: `anno_set`, `anno_alias`, `anno=True`, `max_rows`, per-panel settings (X2, plus per-panel parameters for Miami and stacked).
- ~~y-axis truncation: `cut`, `skip`, plus zigzag axis break.~~ (Done in stage 3, see above.)
- ~~Multi-lead regional plots and multi-reference-variant LD in stacked.~~ (Done in stage 3, see above.)
- ~~rg half-matrix mode; Sankey semantic colors.~~ (Done in stage 4. Scatter size tiers done in stage 2.)
- Decide whether `plot_lead_overlap` and `gl.scatter` need v5 replacements; if not, record them in FUTURE_PLAN.md.

## 7. Root causes and architecture adjustments

### Root causes

During the rewrite, each plot got its own function. Capabilities shared by several plots in v4 (annotation, truncation, per-panel parameters) were rewritten in v5 by each plot as a minimal version. Specifically:

- **Labels.** Only Manhattan has avoidance; region, trumpet, phenogram and compare_effect all use fixed offsets. `spread_positions` and `spread_intervals` in `prepare/label_positions.py` are already written, but only `layers/labels.py` and `prepare/phenogram.py` use them.
- **Hard-coded constants.** Many plotting constants live in `plots/` instead of style: legend positions, power grid, MAF bins, panel ratios, Sankey alpha and curvature, etc.
- **Schema keys nobody reads.** Some schema keys are not read by the corresponding layers; for example, `labels.arrow_style` and `labels.rotation` have no effect on region's `lead_labels`.
- **Two gene track implementations.** `layers/genes.py` and `layers/signal_track.py:feature_track` each have their own copy, and only the former does boundary clamping and avoidance.

### Architecture: keep the direction, add shared components

prepare → layers → layout and "one op per plot" both stay; no return to v4's `mode` plus polymorphic parameters. What needs to be added is the following.

1. **General label layer.** Extend `layers/labels.py` with several layouts:
   - horizontal row above (Manhattan, Miami);
   - vertical at the side (region, trumpet, phenogram);
   - grouped on either side of the diagonal (compare_effect).

   All plots use this one layer and read the same `labels.*` style; arrows, rotation, italics and boundary constraints are implemented in one place. Corresponds to X1 and X8 in section 0.
2. **Unified label selection function in the prepare layer.** Something like `select_labels(df, anno, anno_set, anno_alias, max_rows, sig_level)`, returning a label table and logging on truncation.
   - Parameters stay explicit and single-typed; the `anno=True/column name` polymorphism is not restored.
   - Chr:POS labels are expressed with the pseudo-column name `anno="CHR:POS"`.

   Corresponds to X2.
3. **y-axis coordinate object.** The `coords.Coordinate` protocol currently only handles the x-axis. Add a y-axis counterpart supporting three transforms: linear, `cut`, `skip`:
   - the scatter, threshold line, label and highlight layers convert coordinates through it;
   - it draws the zigzag axis break and ticks.

   This is the only place that requires extending a core protocol.
4. **Per-panel parameters.** stacked already describes each panel with a panel entry dict (`panels/kinds.py`). `plot_miami` and `plot_stacked` add per-study grouped parameters, e.g. `per_study={"BMI": {...}}`, then convert them into panel entries. v4's `1`/`2` suffixes are not used.
5. **Multi-lead data model.** The LD table in `prepare/region.py` becomes one column per lead, and each variant is assigned its lead; coloring and legend in `layers/ld.py` are grouped by lead. Multi-reference-variant LD in stacked takes the same path.
6. **Merged gene tracks.** `genes` and `feature_track` are merged into one layer with a single copy of the clamping and avoidance logic.

**Rule: all plotting constants go into the style schema.** Pair it with a test that checks both directions:

- every key in the schema is read by at least one layer;
- every key a layer reads is in the schema.

Two more things to do:

- **Add schema keys.** Point size tiers, `scatter.edgecolor`, etc. currently have no keys.
- **Default figure size by plot type.** Genome-wide plots default to double.

### Fix order

| Stage | Content | Scale |
|---|---|---|
| 1 | The 8 bugs and wiring omissions in section 6 "cheap and visible" | Small, one change each |
| 2 | Tune academic defaults: outlines, point size tiers, lead line, recombination rate 0–100, label limit 40 plus italics, legend position `best`. Complete v4 details in classic. Visual regression against v4 comparison images | Small to medium, mostly theme yaml |
| 3 | Shared components in order: label layer → label selection function → per-panel parameters → y-axis truncation → multi-lead → merged gene tracks. Each piece committed separately | Medium to large |
| 4 | Single-plot features: rg half-matrix, Sankey semantic colors, forest, trumpet labels, phenogram dual encoding, gwheatmap size legend, arc, credible sets | Medium, depends on the label part of stage 3 |
| 5 | Second round of "cheap and visible" | Small (done) |
| 6 | Panel core extensions, see "Stage 6" below | Medium to large |
| — | Category D rework (decided 2026-11-18): `gl.plot_scatter`, `plot_lead_overlap` (UpSet, leads merged by locus), stacked per-panel m/mqq, AlphaGenome panel kind. The last two depend on stage 6 | Medium |

Before stage 3, first turn this round of paired v4/v5 renders into a repeatable comparison script, e.g. under `examples/7_visualization/` or `test/viz/`, as the baseline for later visual regression.

### Stage 6: panel core (core design, decided 2026-11-18)

**Rule**: every composite figure (a figure with more than one Axes) goes through the panel core (`Panel` + `LayerCall` + `compose` in `viz/layout/`, kinds in `viz/panels`); no plot assembles its own grid with `make_figure` anymore. See ARCHITECTURE.md §3 L3 viz rule 8.

**Composite figures currently not compliant**: `plot_mqq` (Manhattan + QQ), `plot_effect` (side bar sharing y), `plot_forest` (plot + text table), `plot_af_comparison` (scatter + histogram), `plot_phenogram` (rows by chromosome).

**Capabilities the core needs** (in dependency order):
1. **2D grid.** Extend from one column (`Stack`) to rows × columns: each column shares the x coordinate, each row can optionally share the y range; cells can be empty or span columns. `Stack` stays as the single-column special case, and existing calls are unchanged.
2. **Row coordinate.** Besides `GenomeCoord` and `RegionCoord`, add a coordinate that lays out rows by category (variants, studies), so effect, forest and effect_multi can share y.
3. **Panel size convention.** Panels declare their preferences (fixed aspect ratio, e.g. square QQ or LD triangle; or content-based, e.g. gene track row count), and the grid solves the whole figure size, replacing the `ASPECT` and `WIDTH_RATIOS` constants in each plot.
4. **Panel decorations in the core.** Panel titles, x/y axis titles (i.e. X5), legend positions (row above / right), color bar positions (arc, r²) and panel letters are handled uniformly by the core and avoid each other; no longer handled ad hoc by each plot (e.g. `_arc_colorbar`, `_r2_colorbar`, the credible sets legend parameter).
5. **Every single plot provides a panel.** Each plot is split into prepare → `draw_x(ax, prepared, style)` / panel factory → a thin figure wrapper (a single plot also goes through a 1×1 grid). That way QQ, PIP, compare_effect and forest can all be cells in other figures.
6. **Unified kind registry.** A kind can produce multiple panels; each layer loader automatically gets a kind with the same name (with a default height ratio); single-plot panels are also registered as kinds (`qq`, `effect`, `forest`…), so YAML can combine anything.

**Migration order** (each step committed separately; each migration is rendered with `render_all` and compared pixel by pixel with the pre-migration output, with any differences explained):
1. Core: 2D grid + row-shared y (capability 1).
2. Migrate `plot_mqq` to the grid, pixel-identical.
3. stacked per-panel m/mqq (category D item 3).
4. Kinds producing multiple panels + layer loaders as kinds (first half of capability 6) → AlphaGenome kind (category D item 4), also resolving category C "dict-style kinds incomplete".
5. Panel decorations (capability 4), also resolving the X5 title and axis title entry point.
6. Row coordinate + size convention (capabilities 2, 3) → migrate effect, forest, compare_af.
7. Turn single plots into panels (capability 5), migrating plot by plot.
8. Evaluate phenogram last: its rows each have their own chromosome coordinate sharing an Mb scale; if forcing it into the grid costs more than it gains, it can be a documented exception.


**Stage 6 progress**
- **Steps 1 and 2 (2D grid + MQQ)**: `layout/compose.py` adds `Grid` (rows × columns, cells may be empty), `Column` (the column's x coordinate, width ratio, and which panel carries ticks) and `compose_grid`. Panels in the same column share x; ticks and vertical lines are drawn only on columns with a coordinate, y-axis titles are aligned per column, and panel letters are numbered by row. `Stack` / `compose` become the single-column special case of `Grid`, with callers unchanged. Sharing the y range within a row is done by the plot assembling the panels passing the same `YAxis` (which is what MQQ does); the core does not use matplotlib's `sharey`, so the broken-axis tick format does not leak into QQ. No column-spanning cells: spanning would make x widths in a column inconsistent and positions misaligned. `plot_mqq` becomes one row with two cells (`manhattan_panel` + the new `qq_panel`), and its own grid assembly code is deleted. All 39 docs images from `render_all` are byte-identical to before the migration.
- **Step 3 (stacked per-panel m/mqq)**: `Panel.side` is a panel placed alongside; when `compose` meets a panel with a side, it adds a narrower secondary column (`SIDE_WIDTH_RATIOS` 3:1, `SIDE_WSPACE`, taken from the old MQQ); rows without a side leave it empty, and the main column width is unchanged. When the secondary column shares x, only the bottom panel writes ticks and the title. `plot_mqq` becomes "a Manhattan panel with a QQ side". QQ code moved to `viz/panels/qq.py` (mirroring `panels/association.py`), and `plot_qq` also goes through the panel core. The `association` kind gains `qq`: each row's Manhattan and QQ use the same `YAxis`; the x of the whole QQ column takes the largest expected value across all studies (read at draw time). `plot_stacked(qq=...)`, `qq` in `per_study`, and YAML `qq: true` all take this path. New docs image stacked_genome_qq.png; all other images are byte-identical.
- **Step 4 (multi-panel kinds, layers as kinds, AlphaGenome)**: a kind's build function can return multiple panels, which `build_stack` expands in order. API layer: when `kind:` in a layout names a layer, it becomes a panel with just that layer (default height ratio same as layers panels: triangle 3, others 1), and `list_panel_kinds` lists both. New kind `alphagenome` (`viz/panels/alphagenome.py`):
  - one signal panel per track of a TrackBundle;
  - an OverlayBundle's REF/ALT overlaid on the same axis (with legend), plus an ALT − REF panel by default, both with the variant line;
  - one triangle per map of a ContactBundle (height ratio 3); one arc panel per strand of a JunctionBundle.
  - y titles horizontal, at most three lines: biosample, ontology CURIE, assay (logic taken from v4's `_default_ag_ylabel`).
  - `tracks`, `difference`, `strand` select the content; when a layout has `ag_spec:`, the API layer fetches the bundle.
  - For layering, `contact_matrix` moved to `prepare/tracks.py` and `TRIANGLE_RATIO` to `layout/panel.py`.
  - Not done: sashimi line width encoding junction values; junction arc color bars have no title (inherited from the arcs layer).
- **Step 5, first half (X5 titles and axis titles)**: all 26 figure-producing ops gain `title`, `xlabel`, `ylabel`, handed after drawing to `label_figure` in `layout/titles.py`:
  - `title` goes above everything drawn (including labels above panels), left-aligned with the leftmost text, at font size `font.title_size`;
  - `xlabel` replaces the x title shown on the primary panel;
  - `ylabel` replaces the title of each primary panel that has a y title; for multi-line titles (study name + −log10(P)) only the last line is replaced and the study name kept; panels without a y title, such as gene tracks, get none.
  - Primary panel = the first grid column (recorded by `compose_grid` in `fig._gwaslab_primary`); figures not using the grid take the first axis. The secondary column (MQQ's QQ) keeps its own titles.
  - Without these parameters images are byte-identical. v4's `mtitle`, `qtitle` and separate font size and pad parameters were not carried over: font size goes through the theme, and panel titles wait for the second half of step 5.
  - The `sumstats.mixins.viz` module and multi-study `plot_stacked` exceeded the structure baseline because each op gained 9 lines (3 parameters + 6 doc lines); only these two baselines were changed.
- **Step 5, second half (legends and color bars into the core)**: new `layout/keys.py`. Panels list legends and color bars as `Panel.keys` (`Key`: how to draw + desired position), and the core places them all after every panel, tick and panel letter is drawn:
  - Four positions: `above` (a row above the axis), `right` (outside on the right), `top` (raising the y upper limit to leave a band at the top inside the axis, for the arc score color bar), `corner` (bottom-right corner inside the axis, the r² color bar beside the LD triangle);
  - Mutual avoidance: a key that wants `above` moves to `right` if there is another panel above it in the same column; for keys in the same `group`, only the first is drawn per figure;
  - Migrated: the arc and r² color bars of `plot_panels` (`layer_keys`), and the credible sets legend (`pip_legend`; `pip_panel` no longer has a `legend` parameter, position decides: a row on top, otherwise to the right).
  - Only one behavior change: when the PIP panel in a layout is at the top, its legend moves from the right to a row above (same as `plot_pipcs`).
  - Migrated: the regional plot's r² legend. The framed color bars (and markers) are a key of the regional panel (`r2_key`, slot `above`); when there is another panel above, it is not placed on the right (the right is the recombination rate axis) but into a band at the top of the panel (Key gains `fallback`, here `top`, making room by raising the y upper limit). "Draw only once" is still decided by kinds. With `ld.legend: colorbar` and a single lead, it is still drawn by `draw_region_panel` in the panel's top right, because it must reserve top space for the legend while drawing points.
- **Complex examples (docs/ComplexFigures.md, `examples/7_visualization/complex.py`)**: six composite figures: two leads + PIP + genes; two-study region + PIP; genome-wide per-study options (BMI annotation, Height with QQ, broken axis); regulatory context (signal, chromatin state, loops with a score color bar); AlphaGenome (REF/ALT, ALT − REF, DNase, contact map); presentation theme plus a custom title. PIP, chromatin, ATAC, loop and AlphaGenome data are illustrative data generated with a fixed seed, as stated on the page.
  - Fixed: when only the top-row panel has labels, row spacing no longer reserves label height (top-row labels are in the top margin). Previously, adding GENENAME to BMI in genome-wide stacked left a large gap between BMI and Height.
  - Found but not fixed:
    - **[Fixed] PIP colors do not match lead colors.** With multiple leads, leads use `ld.multi_colors` (first orange, second blue) while credible sets use `palette` (#1 blue, #2 orange), so the same signal has swapped colors in the upper and lower panels. The correspondence between credible sets and leads is currently unknown and must be paired by position. (Credible sets are paired with leads by position: take each set's highest-PIP variant and pair it with leads from nearest to farthest, each set and each lead used once, within 250 kb; a paired set uses that lead's color and shape (`ld.multi_colors`, `ld.multi_markers`). Leads are read only when drawing the PIP panel, so panel order does not matter. Unchanged for a single lead.)
    - **[Medium] LD triangle unreadable for wide regions.** With thousands of variants in 550 kb, the top connecting lines become a gray wall and the triangle is almost all light colors. v4 has the same problem; could thin by MAF / position, or cap the number of variants. complex_finemap omits the LD triangle for this reason.
    - **[Fixed] Contact map has no color bar.** The `contact_map` panel has no key, so the value range is unclear; a `corner` key could be added like r². (`layer_keys` adds a `corner` color bar to contact_map: `contact.cmap`, matrix minimum to maximum, 3 ticks.)
    - **[Fixed] r² tick values crowded in single-column figures.** The framed color bar width was fixed at 36% of the panel, so at single column (89 mm) with the NA cell, "0.2 0.4 0.6 0.8" ran together. (Each cell is at least 2.6 character widths; when the panel is narrow the color bar extends to the left, keeping the right end fixed; a test checks that tick values do not overlap.)
    - **[Done] Gallery covers all plot types.** `examples/7_visualization/gallery.yaml` lists every figure (section, function, code snippet, guide link, panel kinds and layers used), and `gallery.py page` generates docs/Gallery.md from it, with expandable code on each card. `test/viz/test_gallery.py` checks: the 26 plotting functions and all panel kinds and layers appear at least once, every figure is rendered, every figure in docs is in the list, and the page matches the list. New `gallery_only.py` adds examples for `plot_daf`, `plot_gwheatmap`, `plot_associations`, `plot_pipcs`, `plot_arc` and the `ld_links` layer. `gallery.py review [REF]` generates build/gallery-review/index.html: figures changed relative to REF shown old and new side by side, the rest as thumbnails.
    - **[Fixed, re-checked] gwheatmap font size and legend too small.** Legend dots and text were only about half the body size, even at double column.
    - **[Fixed, re-checked] DAF plot legend covers points.** `|difference| ≤ 0.16` was placed at the top left, exactly where the data is densest.
    - **[Low] Chromatin state has no legend.** The 15 state colors are unexplained.
    - **[Fixed] Multi-lead r² legend easy to misread.** The old grid put the lead's shape and name outside the frame to the left of the color scale, so the correspondence between a shape and its color scale was unclear. (`ld.legend: bars`, same layout for single and multiple leads: one framed color bar per lead, the left end of the frame is a cell with the lead's shape, followed by 5 r² color scale cells, with the ID to the left of the frame; r² values and short ticks only at the tier boundaries of the bottom bar; when variants lack r², a gray "NA" cell is added to the right of the bottom bar. The single-lead default also switched to this layout; `markers` and `colorbar` remain options.) (Addendum, L3 review: the single-lead default was later changed back to `colorbar` (`ld.legend: colorbar` in `gwaslab.yaml`, position set by `colorbar.position`, default above the panel, right-aligned); multiple leads still get one framed color bar per lead. All three modes are the key `r2`: `legend.hide: [r2]` and `legend.position: none` remove it, and `find_keys` can find it.)
    - **[Fixed] Regional plot colors changed back to v4.** academic's five r² tiers become dark blue, light blue, green, orange, red, missing r² is light gray, and a single lead is a red triangle; multi-lead colors and shapes use v4's `region_ld_colors_m` and `region_marker_shapes`; genes are dark blue, and genes containing a lead are red. With multiple leads, a gene containing a lead uses that lead's color, and a gene containing two leads uses the one with the smallest P (`gene_leads`); other leads' vertical lines still pass through the gene. Note that v4's green and red are not friendly to color-blind readers; the rest of academic is still Okabe–Ito.

**Stage 7 progress (2026-11-25)**

This round handles three categories by architecture: all multi-Axes figures migrate to the panel core; "how to draw" gaps become style keys (ARCHITECTURE §3 viz rules 4, 5) rather than op parameters; v4 options that require changing data are not done in plotting.

- **Panel core (stage 6 steps 6 and 7)**:
  - New row coordinate `CategoryCoord` in `coords/category.py` (y positions, names, range and font weight of category rows). `Grid.row_coords` makes panels in the same row share y: the first panel writes the category names, the rest draw no y-axis.
  - `Column.shared=False`: unrelated panels in one column (one histogram per covariate) each use their own x.
  - Migrated to the grid: `plot_effect` / `plot_effect_multi` (effect + EAF/SNPR2 side bars sharing variant rows), `plot_forest` (estimates + text columns sharing study rows), `plot_compare_af` / `plot_daf` (scatter + histogram), and the PC scatter and covariate distributions in `plots/phenotype.py`. Now only phenogram still assembles its own grid: each row has its own chromosome coordinate, recorded as an exception per step 8.
  - `Panel.heading`: a title at the top left of the panel, separate from the y-axis title; `plot_panels` YAML uses `heading:` (when a kind expands into multiple panels, it goes on the first). Corresponds to "panel titles" in section 2.
  - Panel size convention (capability 3) not done; each plot still uses its own aspect. (Done in stage 7, see below.)
- **New style keys**:
  - `thresholds.extra_levels`, `extra_color`, `extra_linestyle`: additional P-value lines on genome-wide panels (v4 `additional_line`), effective for Manhattan, MQQ, Miami and stacked.
  - `miami.shared_ylim`: when false, each half sets its y range from its own study (default true, keeping the stage 3 symmetric approach).
  - `figure.side_ratio`, `figure.side_wspace`: the main/secondary column width ratio and spacing for MQQ and stacked QQ (formerly the constants `SIDE_WIDTH_RATIOS`, `SIDE_WSPACE`).
  - `qq.maf_edges`: MAF bins for stratified QQ (formerly the hard-coded `MAF_BINS`); colors are still `qq.maf_colors`.
  - `density.mean_line`, `median_line`, `color_by_density`, `levels`: SNP density mean / median lines and tiered coloring by density.
  - `ld_block.max_variants` (default 400, uniform thinning, keeping highlighted variants), `cell_values`, `value_fontsize`, `labels` (`none` / `highlight` / `all`): wide-region LD triangles, in-cell r², variant names. Thinning is in `prepare/ld_block.thin_ld_block`.
  - `regression.text`: `full` / `r` / `r2` / `none` (compare_effect regression text).
  - `heatmap.vmin`, `vmax`, `value_decimals`: color scale range and decimal places of the associations heatmap.
  - `chromatin.state_names`: chromatin state legend (the chromatin panel of `plot_panels` adds a legend on the right).
- **Category D rework**: `gl.plot_scatter` (any two columns, optional error bars, regression, y = x, hue) and `SumstatsMulti.plot_lead_overlap` (UpSet: each study's leads within `window_kb` merged into one locus; new layer `upset_matrix`). `common/extras.py` no longer registers matplotlib-venn. Examples added to Gallery, EffectSize.md and MiamiPlot.md.

- **LD link**: `ld.links` (default off), `ld.link_threshold` (default 0.2). `prepare/region.ld_link_pairs` connects variants with r² ≥ threshold to their own lead by `LEAD_GROUP`, and the regional panel draws the `ld_links` layer beneath the scatter. The gallery's ld_links example now uses this key.
- **Effect sorting and grouping**: `plot_effect` / `plot_effect_multi` gain `order` (`position` / `given` / `effect` / `p`) and `group` (blocks by column, with bold block headings). Implemented in `prepare/effect.effect_rows`, with heading rows going into `CategoryCoord`.

Decided not to do (reasons):
- compare_effect OR mode: plotting does not change data; use `fill_data` to get BETA from OR first.
- DAF returning an outlier variant table: plotting ops only return a Figure; filter outlier variants by difference with `filter_value`.
- compare_effect's `anno_min`, `anno_diff`, `anno_het`: pass the variants to label with `anno_set`; no more filter parameters.
- `pinpoint`, `highlight_lim`: multi-group highlights already take separate colors.
- `cut_log`, `ylabels`, `ystep`, `chrpad`, `use_rank`, `xtick_chr_dict`, `show_ld_score`, `region_grid`, `region_step`, sashimi line width: low priority, not for now.
- stacked chromatin entry point: assemble with `plot_panels`.
- Whether QQ's λ includes X/Y/MT: this is a statistical definition, not a drawing matter; keep as is (excluded).

- **Effect mapping**: `plot_effect` gains `hue`, `size`, `shape`; `plot_effect_multi` gains `size`, `shape` (color is study). Shape cycling uses the new key `errorbar.markers`, area uses `area_sizes` (`scatter.size` to `scatter.size_max`); one key per mapping. Columns added to `SumstatsMulti.data` only after merging are mapped back by SNPID.
- **gwheatmap top panel** (v4 `add_b`): `plot_gwheatmap(manhattan=True)` adds a Manhattan panel of the same associations above the heatmap, sharing the genomic x with the heatmap; its height is `gwheatmap.top_ratio` of the heatmap (default 0.3). The figure is now assembled by `compose_grid`, and single-panel output is byte-identical to before. The gallery's gwheatmap_full example turns it on.
- **Panel size convention (capability 3)**: `Panel.aspect` declares panel height / width. When the grid has no `aspect` and every row has a declaration, `panel_sizes` uses each row's max(aspect × column width share) as the row height, and the figure aspect is the sum of the rows. qqplot, susie_diagnostic, manhattan, credible_sets, snp_density and miami (0.3 per half) now declare panel sizes, rendering byte-identical to before. Plots whose height depends on content (region gene track, forest, effect row count) still compute their own aspect.
- **Low-priority visual re-check**: the DAF legend is already above the axes, and gwheatmap key font size already matches the ticks; both items closed.

Decided not to do (addendum):
- Effect's `rename_dic`: use `label=` to name a column for row names.

## Appendix: comparison materials

Materials are in the session temp directory `scratchpad/` and may be cleared after a restart:
- `v4img/`, `v5img/`: paired renders of the same data.
- `extra/`: additional comparisons, including v4 multi-lead, arc, credible sets, gwheatmap, DAF, and v4's official stacked example.
- Render script: `render_v4.py`.

v4 power_x and v4 stacked could not be rendered: the former is a bug in v4 itself, the latter a VCF parameter issue; for stacked, the example image from the main branch docs was used for comparison instead.
