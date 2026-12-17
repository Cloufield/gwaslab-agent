# SMR and HEIDI clean-room rewrite: interface contract

This file states only what GWASLab's caller needs from the module
`src/gwaslab_agent/algorithm/core/smr_statistics.py`: function names, inputs, outputs and
GWASLab conventions. It says nothing about how SMR or HEIDI are computed. The method comes
from `SPEC.md` in this folder, which is written from published papers and user documentation
only.

## Caller flow (GWASLab design)

For each molecular probe, the caller has the cis QTL effects `bx`, `sx` and the GWAS effects
`by`, `sy` of the same variants, aligned to the same effect allele, plus a signed LD
reference.

1. The top cis variant (largest |z| of the QTL) is the SMR instrument. Call `smr_wald` on it.
2. HEIDI candidate selection, in this order:
   a. `heidi_candidates(z, p_threshold, limit)` picks QTL-significant variants and caps
      their number before LD is read;
   b. the caller reads the signed LD between the top variant and the candidates and keeps
      candidates whose r² with the top variant lies within user bounds (the top variant
      itself is always kept);
   c. the caller reads the square LD matrix of the remaining candidates and calls
      `heidi_prune(ld, upper_r2)`;
   d. `strongest_heidi(indices, z, limit)` caps the number of retained variants;
   e. too few variants at any stage: no HEIDI result.
3. `heidi_p(bx, sx, by, sy, ld, anchor)` on the final set, with `anchor` the index of the
   top variant within that set.

## Functions

All inputs are NumPy float64 arrays or scalars. Return NumPy types. Public functions need
NumPy-style docstrings with a `Parameters` section listing every argument (and `Returns`
where useful), the formula in a `Notes` section using `$...$` / `$$...$$` LaTeX, and a
`References` section citing the papers used. Do not write "Default is" in docstrings.

### `smr_wald(bx, sx, by, sy)`

Scalar or vectorised (broadcasting) inputs. Returns a tuple `(b_smr, se_smr, p_smr)`:
the SMR effect estimate, its standard error and the two-sided P value of the SMR test.
Non-finite results (e.g. `bx == 0`) must come back as `nan`/`inf` without raising or
warning.

### `heidi_candidates(z, p_threshold, limit)`

`z`: 1-D QTL z scores. Return an `int64` array of indices whose two-sided QTL P value is
below `p_threshold`; when more than `limit` qualify, keep the `limit` with the largest
|z|. Returned indices are in ascending order.

### `heidi_prune(ld, upper_r2)`

`ld`: square signed correlation matrix of the candidates, in priority order (the caller
lists the strongest QTL variant first). Return the ascending `int64` indices kept after
removing variants so that no kept pair has r² > `upper_r2`. Which variant of a pair to drop
comes from `SPEC.md` (§4 and §11).

### `strongest_heidi(indices, z, limit)`

`indices`: candidate indices into `z`. Return at most `limit` of them, those with the
largest |z|, in ascending order. If `len(indices) <= limit`, return them unchanged.

### `heidi_p(bx, sx, by, sy, ld, anchor)`

1-D arrays of length m ≥ 2 and an m × m signed LD matrix in the same order and allele
coding. Return the HEIDI P value as a Python or NumPy float, or `nan` when the test cannot
be computed (non-finite inputs, non-positive variances, failed decomposition). Must not
raise for those cases.

## GWASLab conventions

- Pure NumPy/SciPy; no pandas, no I/O, no logging. The module lives in the L0 `algorithm/`
  layer and may import only NumPy, SciPy and the standard library.
- Use exact library special functions (for example `scipy.special.ndtr`, `scipy.stats`)
  rather than polynomial approximations of the normal or chi-square distributions.
- Keep the whole HEIDI P-value calculation numerically stable down to very small P values.
