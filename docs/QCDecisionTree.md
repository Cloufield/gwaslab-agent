# QC Decision Tree

Follow the shared QC rules used by [Basic check](guides/qc/basic-check.md) and
[harmonization](HarmonizationDecisionTree.md). The arrows show which
conditions retain a row, drop it, or write a v5 [STATUS field](StatusCode.md#the-field-code).

<div class="hdt-legend" aria-label="Decision tree legend">
  <span class="hdt-result hdt-continue">Continue</span>
  <span class="hdt-result hdt-corrected">Corrected</span>
  <span class="hdt-result hdt-unresolved">Unresolved</span>
  <span class="hdt-result hdt-removed">Removed</span>
</div>

Each branch lists what it writes. Other fields carry forward subject to
[status resets](#status-resets). A removed row has no output `STATUS`.

## Basic QC {#basic-qc}

| Entry point | Normalize indels | Deduplicate |
| --- | --- | --- |
| `basic_check()` | Controlled by `normalize`, which defaults to `True`. | `remove_dup=True` runs deduplication before sorting. The default is `False`. |
| `harmonize(basic_check=True)` | Enabled in the initial QC pass. | `remove=True` runs the final deduplication pass after the reference stages. |
| `harmonize(basic_check=False)` | Skips the initial QC pass. | The final deduplication and sorting stage can still run. |

Both workflows use `remove` for the CHR, POS and allele checks. Some coordinate
and statistic filters remove rows even with `remove=False`. When a substep
requires a column that is missing, it skips that check without a status write.

### Variant IDs

<div class="hdt" markdown="1">

- **Classify each ID column that exists.** ID checks treat recognized missing-value strings as missing.
    - **SNPID matches the coordinate-and-allele pattern.** Write `snpid=1 chrpos`.
    - **SNPID is present in another form.** Write `snpid=2 other`.
    - **SNPID is missing.** Write `snpid=5 missing`.
    - **rsID matches the rs-number pattern.** Write `rsid=1 original`.
    - **rsID is missing.** Write `rsid=3 missing`.
    - **rsID is present in another form.** Write `rsid=4 invalid`.
    - **Either ID column is absent.** No status write for that ID.

</div>

### Chromosome and position

<div class="hdt" markdown="1">

- **CHR after standardizing the label.** Species mappings convert labels such as human X, Y and MT to numeric codes.
    - **Numeric CHR is below the species minimum.** <span class="hdt-result hdt-removed">Removed</span> under either removal setting.
    - **Recognized species chromosome.** Write `chr=1 valid`.
    - **Unrecognized or missing CHR and `remove=True`.** <span class="hdt-result hdt-removed">Removed</span>
    - **Unrecognized or missing CHR and `remove=False`.** <span class="hdt-result hdt-unresolved">Unresolved</span> Write `chr=2 invalid`.
- **POS after stripping separators and converting to an integer.**
    - **Parsed POS is ≤ 0 or ≥ 250,000,000.** <span class="hdt-result hdt-removed">Removed</span> under either removal setting.
    - **Parsed POS is inside the bounds.** Write `pos=1 valid`.
    - **Missing or unparseable POS and `remove=True`.** <span class="hdt-result hdt-removed">Removed</span>
    - **Nonmissing POS cannot be parsed and `remove=False`.** <span class="hdt-result hdt-unresolved">Unresolved</span> Write `pos=2 invalid`.
    - **POS was already missing and `remove=False`.** <span class="hdt-result hdt-unresolved">Unresolved</span> No status write.

</div>

### Alleles

<div class="hdt" markdown="1">

- **Uppercase EA and NEA.** If either allele is missing, contains characters outside A/C/G/T, or equals the other allele, `remove=True` removes the row. <span class="hdt-result hdt-removed">Removed</span>
- **Does the surviving row already have a checked `allele` field?**
    - **Yes.** Keep the existing allele classification. No status write at this check.
    - **No.** Classify in this order.
        - **Missing allele.** Use `N` for the missing label and write `allele=8 missing`.
        - **Character outside A/C/G/T.** Write `allele=7 non_acgt`.
        - **Equal alleles.** Write `allele=6 same`.
        - **Both longer than one base.** Equal lengths write `allele=4 mnp`. Unequal lengths write `allele=5 long_indel`.
        - **Two single-base alleles.** Write `allele=1 snp`.
        - **One single-base allele and one longer allele.** Longer EA writes `allele=2 insertion`. Longer NEA writes `allele=3 deletion`.
        - **Unequal lengths involving an empty allele.** Write `allele=9 indel` (type unspecified).
        - **No classification applies.** No status write.

</div>

### Statistics, normalization and initial sorting {#statistics-normalization-and-initial-sorting}

<div class="hdt" markdown="1">

- **For each supported statistic column, can any row pass the range check?** Bounds come from the [reserved columns](reference/columns.md). Integer checks include the bounds. Float checks use strict bounds expanded by the default tolerance of `1e-7`.
    - **Column is absent or has no applicable range.** Skip its range check. No status write.
    - **Column is entirely missing, or none of the remaining values passes.** Drop the column. No status write. A dropped EAF column can make the frequency stage skip.
    - **At least one row passes, but this row is missing, unparseable or outside the range.** <span class="hdt-result hdt-removed">Removed</span> The range check uses its own removal default in both composite workflows, even with `remove=False`.
    - **This row passes.** Keep the converted value. No status write.
- **Compare available related statistics.** Consistency checks report discrepancies in the log. No status write.
- **Is normalization enabled?**
    - **No.** Skip normalization. No status write.
    - **Yes, but the row has neither `allele=4 mnp` nor `allele=5 long_indel`.** Skip normalization for this row. No status write.
    - **Yes, and the row is an eligible MNP or long indel.** Trim shared suffixes and prefixes, moving POS by the number of leading bases trimmed.
        - **A trim changed the row.** <span class="hdt-result hdt-corrected">Corrected</span> Add `fixed=0x08 normalized` and apply [status resets](#status-resets).
        - **Result has two distinct single-base alleles, or one single-base allele and one longer allele.** Write `allele=1 snp`, `allele=2 insertion` (longer EA), or `allele=3 deletion` (longer NEA). This classification can also apply without a trim.
        - **No trim and no reclassification.** No status write.
- **Finish the QC pass.** In standalone basic check, apply deduplication if requested and then sort. In harmonization, sort the QC output before the reference stages. See [Deduplication and sorting](#deduplication-and-sorting).

</div>

## Deduplication and sorting {#deduplication-and-sorting}

<div class="hdt" markdown="1">

- **Was deduplication requested for this call?** In standalone `basic_check()`, use `remove_dup=True`. In `harmonize()`, `remove=True` triggers the final pass after the reference stages.
    - **No.** Skip deduplication. No status write.
    - **Yes, but no deduplication key has all of its columns.** No duplicate status write.
    - **Yes, with applicable keys.** Prefer the smallest P when available, using a stable sort. With multiple zero P values the workflow attempts to sort by descending MLOG10P. Apply the available keys in order: SNPID → rsID → CHR/POS/EA/NEA → CHR/POS. Within each pass, incomplete keys are kept. Where TRAIT exists, group within each trait.
        - **A duplicate or same-site pass drops the row.** <span class="hdt-result hdt-removed">Removed</span>
        - **Row survives a same-site group in the final CHR/POS pass.** Write `dup=4 multiallelic`. This takes precedence over the duplicate-group code.
        - **Row survives a duplicate group and no same-site group takes precedence.** Write `dup=2 duplicate_kept`.
        - **Row survives without a duplicate or same-site group.** Write `dup=1 unique`.
- **Sort surviving rows by CHR/POS when present, then reorder columns.** No status write.

</div>

## Status resets {#status-resets}

A change from an already checked `chr`, `pos` or `allele` state clears downstream
`align`, `source`, `strand`, `panel`, `dup` and generated SNPID status. Indel
trimming also performs these resets on changed rows. See the
[STATUS reset rules](StatusCode.md#what-resets-what) for the full mapping.
