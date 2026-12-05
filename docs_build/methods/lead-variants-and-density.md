---
title: Lead variants and density
definition: Group significant variants by genomic distance and count neighbors in fixed windows.
interpretation: Adjacent gaps define lead loci. Density counts nearby variants around each position.
ops: [ops.get_lead, ops.get_lead_multi, ops.get_top, ops.get_density, viz.plot_snp_density]
---

**Definition** Lead selection assigns significant variants to
distance-connected loci. Density counts variants around each focal position.
Both use physical distance within chromosome.

## Formulas and selection rules

<!-- external-method -->
$$
\mathrm{newLocus}_j=
\mathbf{1}\{\mathrm{CHR}_j\ne\mathrm{CHR}_{j-1}
\ \mathrm{or}\ x_j-x_{j-1}>w\}.
$$

#### Lead selection

Use significant rows sorted by chromosome and position $x$.
The first row starts a locus; each later row starts one if the
chromosome changes or the adjacent position gap exceeds $w$ bp.
Per trait when present, take the smallest P or largest MLOG10P within a
locus. Positional ties in significance favor the smaller position.
This rule permits chains longer than the window.

#### Variant density

$$
D_i=\sum_{j\ne i}\mathbf{1}\{\mathrm{CHR}_j=\mathrm{CHR}_i,\
 |x_j-x_i|\le w\}.
$$

The fixed window includes both boundaries. The default counts rows and
excludes the focal row, so another row at the same coordinate can count.
The lower-level signal-centered route counts supplied signals instead.
Positions are compared as numbers, so text positions sort and count by value,
and chromosomes of the signals are matched as numbers (`"chr1"` equals `1`).
A row with a missing chromosome or a missing or non-numeric position is
never counted; its own density is missing by default and 0 on the
signal-centered route.
<!-- /external-method -->

## Worked example

On the same chromosome, positions 1000, 2000 and 3000 with $w=1000$ form
one locus when all three pass the significance threshold. If their P values
are $10^{-9},10^{-8},10^{-10}$, position 3000 is the lead. The same positions
give densities **[1, 2, 1]** because a density window is centered on each row.

## Related operations

<!-- entry-points -->

## References

- [GWASLab lead variants guide](../guides/loci/lead-variants.md).
- [GWASLab SNP density guide](../BrisbanePlot.md).
