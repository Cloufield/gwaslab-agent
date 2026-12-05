# Diagram components

Choose a component for a sequence, a decision, or a package dependency. Each
example shows the rendered diagram followed by its source, using the site's light and dark themes.

## Linear flow

Use an ordered list when steps run in sequence. A dashed border marks an input
or optional step. In a task guide, generate the diagram from its numbered
steps as described in [Edit a guide](edit-a-guide.md).

<ol class="gl-diagram-flow" aria-label="Quality control example" role="list">
  <li class="gl-diagram-card gl-diagram-input">
    <strong class="gl-diagram-title">Input</strong>
    <span class="gl-diagram-meta">GWAS summary statistics</span>
  </li>
  <li class="gl-diagram-card">
    <strong class="gl-diagram-title">Basic QC</strong>
    <span class="gl-diagram-meta">Standardize coordinates and alleles</span>
  </li>
</ol>

```html
<ol class="gl-diagram-flow" aria-label="Quality control example" role="list">
  <li class="gl-diagram-card gl-diagram-input">
    <strong class="gl-diagram-title">Input</strong>
    <span class="gl-diagram-meta">GWAS summary statistics</span>
  </li>
  <li class="gl-diagram-card">
    <strong class="gl-diagram-title">Basic QC</strong>
    <span class="gl-diagram-meta">Standardize coordinates and alleles</span>
  </li>
</ol>
```

## Branching decisions

Write the branches as a nested Markdown list. The decision tree script adds
connectors and controls. The list is also readable on its own.

<div class="hdt" markdown="1">
<p class="hdt-question"><strong>Does the reference support the allele order?</strong></p>

- **Matches.** <span class="hdt-result gl-diagram-label" data-tone="info">Continue</span> Keep the allele order.
- **Reversed.** <span class="hdt-result gl-diagram-label" data-tone="success">Corrected</span> Flip alleles and their effects.
- **Unclear.** <span class="hdt-result gl-diagram-label" data-tone="warning">Unresolved</span> Review the status.
- **Invalid.** <span class="hdt-result gl-diagram-label" data-tone="neutral">Removed</span> Drop the variant.

</div>

```html
<div class="hdt" markdown="1">
<p class="hdt-question"><strong>Does the reference support the allele order?</strong></p>

- **Matches.** <span class="hdt-result gl-diagram-label" data-tone="info">Continue</span> Keep the allele order.
- **Reversed.** <span class="hdt-result gl-diagram-label" data-tone="success">Corrected</span> Flip alleles and their effects.
- **Unclear.** <span class="hdt-result gl-diagram-label" data-tone="warning">Unresolved</span> Review the status.
- **Invalid.** <span class="hdt-result gl-diagram-label" data-tone="neutral">Removed</span> Drop the variant.

</div>
```

## Architecture nodes

Use an ordinary card for a package. Use the blue state to show selection, with
a matching entry in the legend. Package names use the site's monospace font.

<div class="gl-diagram-card" data-tone="info">
  <strong class="gl-diagram-title"><code>sumstats</code></strong>
  <span class="gl-diagram-meta">Single-study and multi-study objects</span>
</div>
<div class="gl-diagram-legend">
  <span><i class="gl-diagram-swatch" data-tone="info" aria-hidden="true"></i>Selected package</span>
</div>

```html
<div class="gl-diagram-card" data-tone="info">
  <strong class="gl-diagram-title"><code>sumstats</code></strong>
  <span class="gl-diagram-meta">Single-study and multi-study objects</span>
</div>
<div class="gl-diagram-legend">
  <span><i class="gl-diagram-swatch" data-tone="info" aria-hidden="true"></i>Selected package</span>
</div>
```

For a working example with controls and a details panel, open the
[package architecture](../reference/architecture.md).

## Parallel cards

Use a grid for triggers or alternatives that lead to the same next step. Inside
a flow, wrap the grid in a group card so the flow's arrows run into and out of
the whole set. The grid becomes one column on narrow screens.

<ol class="gl-diagram-flow" aria-label="Grid example" role="list">
  <li class="gl-diagram-card gl-diagram-group">
    <strong class="gl-diagram-title">Pick one</strong>
    <ul class="gl-diagram-grid" role="list">
      <li class="gl-diagram-card"><strong class="gl-diagram-title">Option A</strong></li>
      <li class="gl-diagram-card"><strong class="gl-diagram-title">Option B</strong></li>
      <li class="gl-diagram-card"><strong class="gl-diagram-title">Option C</strong></li>
    </ul>
  </li>
  <li class="gl-diagram-card"><strong class="gl-diagram-title">Next step</strong></li>
</ol>

```html
<ol class="gl-diagram-flow" aria-label="Grid example" role="list">
  <li class="gl-diagram-card gl-diagram-group">
    <strong class="gl-diagram-title">Pick one</strong>
    <ul class="gl-diagram-grid" role="list">
      <li class="gl-diagram-card"><strong class="gl-diagram-title">Option A</strong></li>
      <li class="gl-diagram-card"><strong class="gl-diagram-title">Option B</strong></li>
      <li class="gl-diagram-card"><strong class="gl-diagram-title">Option C</strong></li>
    </ul>
  </li>
  <li class="gl-diagram-card"><strong class="gl-diagram-title">Next step</strong></li>
</ol>
```
