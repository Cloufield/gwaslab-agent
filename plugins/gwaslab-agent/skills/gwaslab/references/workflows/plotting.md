# Plotting

Read for genome-wide plots, multi-study plots, or layout and style choices.

## Choose the plot and input

- Use `viz.plot_mqq` for Manhattan and QQ, or the individual `viz.plot_manhattan`
  and `viz.plot_qq` ops. Check coordinates for positional figures and verify the
  significance columns actually used. Inspect warnings about zero P values or capped
  `MLOG10P` before interpreting extreme associations.
- For a region, use the [regional plot guide](../tasks/regional-plot.md). Read
  [LD](ld.md) when the figure uses an LD panel. Check the build of annotation or
  recombination tracks separately from the association panel.
- For `viz.plot_miami` and comparable pairwise views, use the two studies specified
  by the user. Use the [multiple studies guide](../tasks/multiple-studies.md) to check
  builds, alignment and order. For stacked views or composite figures, discover the
  relevant v5 op with `gwaslab-agent list ops`, then inspect the chosen op's input count and
  required columns.
- For requested annotations, verify the label column exists or use the annotation op
  first. Plotting takes the data as supplied. Run QC or transformation steps when
  required for the requested plot, and report any resulting exclusions.

## Configure and verify

Use op parameters for content (regions, annotations, thresholds) and the plot theme
or `style_overrides` for appearance. Use the same style for related figures and the
requested output extension, such as PDF for a vector plot or PNG for a raster image.

```bash
gwaslab-agent describe viz.plot_mqq
gwaslab-agent plot mqq --in checked.gsf --out mqq.png
```

Verify the generated file, axes, study labels and thresholds. When using LD or an
annotation track, verify that the correct region, reference and track are represented.
