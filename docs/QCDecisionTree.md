# QC Decision Tree

Follow the shared QC rules used by [Basic check](guides/qc/basic-check.md) and
[harmonization](HarmonizationDecisionTree.md). The arrows show which
conditions retain a row, drop it, or write a v5 [STATUS field](StatusCode.md#the-field-code).

For numbered rules and the functions that apply them, see the checklist for
[identifiers and coordinates](DataValidationChecklist.md#group-02),
[alleles and duplicates](DataValidationChecklist.md#group-03), and
[statistics and filtering](DataValidationChecklist.md#group-04).

<div class="hdt-legend gl-diagram-legend" aria-label="Decision tree legend">
  <span class="hdt-result gl-diagram-label" data-tone="info">Continue</span>
  <span class="hdt-result gl-diagram-label" data-tone="success">Corrected</span>
  <span class="hdt-result gl-diagram-label" data-tone="warning">Unresolved</span>
  <span class="hdt-result gl-diagram-label" data-tone="neutral">Removed</span>
</div>

Each branch lists what it writes. Other fields carry forward subject to
[status resets](#status-resets). A removed row has no output `STATUS`.
Use a branch’s **Tests** link to compare example inputs, expected results,
and the latest recorded test output.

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

- **Classify each ID column that exists.** ID checks treat recognized missing-value strings, including `.` and `-`, as missing. An ID gwaslab wrote keeps its status while the value keeps its form: `snpid=3 built_full`, `snpid=4 built_chrpos` and `rsid=2 assigned` are not reclassified as `chrpos` or `original` when QC runs again.
    - **SNPID matches the coordinate-and-allele pattern.** Write `snpid=1 chrpos`. <a class="hdt-test-link" id="qc-id-chrpos" href="tests/index.md?branch=qc-id-chrpos" data-test-branch="Coordinate-form SNPID" aria-label="Tests for Coordinate-form SNPID">Tests</a>
    - **SNPID is present in another form.** Write `snpid=2 other`. <a class="hdt-test-link" id="qc-id-other" href="tests/index.md?branch=qc-id-other" data-test-branch="Other SNPID" aria-label="Tests for Other SNPID">Tests</a>
    - **SNPID is missing.** Write `snpid=5 missing`. <a class="hdt-test-link" id="qc-id-missing" href="tests/index.md?branch=qc-id-missing" data-test-branch="Missing SNPID" aria-label="Tests for Missing SNPID">Tests</a>
    - **rsID matches the rs-number pattern.** Write `rsid=1 original`. <a class="hdt-test-link" id="qc-rsid-original" href="tests/index.md?branch=qc-rsid-original" data-test-branch="Valid rsID" aria-label="Tests for Valid rsID">Tests</a>
    - **rsID is missing.** Write `rsid=3 missing`. <a class="hdt-test-link" id="qc-rsid-missing" href="tests/index.md?branch=qc-rsid-missing" data-test-branch="Missing rsID" aria-label="Tests for Missing rsID">Tests</a>
    - **rsID is present in another form.** Write `rsid=4 invalid`. <a class="hdt-test-link" id="qc-rsid-invalid" href="tests/index.md?branch=qc-rsid-invalid" data-test-branch="Invalid rsID" aria-label="Tests for Invalid rsID">Tests</a>
    - **Either ID column is absent.** No status write for that ID. <a class="hdt-test-link" id="qc-id-absent" href="tests/index.md?branch=qc-id-absent" data-test-branch="ID column absent" aria-label="Tests for ID column absent">Tests</a>

</div>

### Chromosome and position

<div class="hdt" markdown="1">

- **CHR after standardizing the label.** Species mappings convert labels such as human X, Y and MT (also M) to numeric codes. Leading zeros and a zero fraction are dropped (`01` and `1.0` become 1).
    - **Unsigned integer CHR is below the species minimum, such as 0.** A negative label is unrecognized. <span class="hdt-result gl-diagram-label" data-tone="neutral">Removed</span> under either removal setting. <a class="hdt-test-link" id="qc-chr-bounds" href="tests/index.md?branch=qc-chr-bounds" data-test-branch="CHR below minimum" aria-label="Tests for CHR below minimum">Tests</a>
    - **Recognized species chromosome.** Write `chr=1 valid`. <a class="hdt-test-link" id="qc-chr-valid" href="tests/index.md?branch=qc-chr-valid" data-test-branch="Recognized CHR" aria-label="Tests for Recognized CHR">Tests</a>
    - **Unrecognized or missing CHR and `remove=True`.** This includes numeric labels outside the species list, such as 26 or 300, also when every label in the table is numeric. <span class="hdt-result gl-diagram-label" data-tone="neutral">Removed</span> <a class="hdt-test-link" id="qc-chr-remove" href="tests/index.md?branch=qc-chr-remove" data-test-branch="Invalid CHR removed" aria-label="Tests for Invalid CHR removed">Tests</a>
    - **Unrecognized or missing CHR and `remove=False`.** <span class="hdt-result gl-diagram-label" data-tone="warning">Unresolved</span> Write `chr=2 invalid`. <a class="hdt-test-link" id="qc-chr-keep" href="tests/index.md?branch=qc-chr-keep" data-test-branch="Invalid CHR kept" aria-label="Tests for Invalid CHR kept">Tests</a>
- **POS after stripping separators and converting to an integer.** A fractional position such as 13.5, an infinite one, or one beyond the Int64 range (1e20) cannot be parsed and becomes missing.
    - **Parsed POS is ≤ 0 or ≥ 250,000,000.** <span class="hdt-result gl-diagram-label" data-tone="neutral">Removed</span> under either removal setting. <a class="hdt-test-link" id="qc-pos-bounds" href="tests/index.md?branch=qc-pos-bounds" data-test-branch="POS outside hard bounds" aria-label="Tests for POS outside hard bounds">Tests</a>
    - **Parsed POS is inside the bounds.** Write `pos=1 valid`. <a class="hdt-test-link" id="qc-pos-valid" href="tests/index.md?branch=qc-pos-valid" data-test-branch="Valid POS" aria-label="Tests for Valid POS">Tests</a>
    - **Missing or unparseable POS and `remove=True`.** <span class="hdt-result gl-diagram-label" data-tone="neutral">Removed</span> <a class="hdt-test-link" id="qc-pos-remove" href="tests/index.md?branch=qc-pos-remove" data-test-branch="Missing or unparseable POS removed" aria-label="Tests for Missing or unparseable POS removed">Tests</a>
    - **Nonmissing POS cannot be parsed and `remove=False`.** <span class="hdt-result gl-diagram-label" data-tone="warning">Unresolved</span> Write `pos=2 invalid`. <a class="hdt-test-link" id="qc-pos-unparseable" href="tests/index.md?branch=qc-pos-unparseable" data-test-branch="Unparseable POS kept" aria-label="Tests for Unparseable POS kept">Tests</a>
    - **POS was already missing and `remove=False`.** <span class="hdt-result gl-diagram-label" data-tone="warning">Unresolved</span> No status write. <a class="hdt-test-link" id="qc-pos-missing" href="tests/index.md?branch=qc-pos-missing" data-test-branch="Missing POS kept" aria-label="Tests for Missing POS kept">Tests</a>

</div>

### Alleles

<div class="hdt" markdown="1">

- **Uppercase EA and NEA.** If either allele is missing, contains characters outside A/C/G/T, or equals the other allele, `remove=True` removes the row. <span class="hdt-result gl-diagram-label" data-tone="neutral">Removed</span> <a class="hdt-test-link" id="qc-allele-removed" href="tests/index.md?branch=qc-allele-removed" data-test-branch="Invalid alleles removed" aria-label="Tests for Invalid alleles removed">Tests</a>
- **Does the surviving row already have a checked `allele` field?**
    - **Yes.** Keep the existing allele classification. No status write at this check. <a class="hdt-test-link" id="qc-allele-checked" href="tests/index.md?branch=qc-allele-checked" data-test-branch="Prior allele classification kept" aria-label="Tests for Prior allele classification kept">Tests</a>
    - **No.** Classify in this order.
        - **Missing allele.** Use `N` for the missing label and write `allele=8 missing`. <a class="hdt-test-link" id="qc-allele-missing" href="tests/index.md?branch=qc-allele-missing" data-test-branch="Missing allele" aria-label="Tests for Missing allele">Tests</a>
        - **Character outside A/C/G/T.** Write `allele=7 non_acgt`. <a class="hdt-test-link" id="qc-allele-non-acgt" href="tests/index.md?branch=qc-allele-non-acgt" data-test-branch="Non-ACGT allele" aria-label="Tests for Non-ACGT allele">Tests</a>
        - **Equal alleles.** Write `allele=6 same`. <a class="hdt-test-link" id="qc-allele-same" href="tests/index.md?branch=qc-allele-same" data-test-branch="Equal alleles" aria-label="Tests for Equal alleles">Tests</a>
        - **Both longer than one base.** Equal lengths write `allele=4 mnp`. Unequal lengths write `allele=5 long_indel`. <a class="hdt-test-link" id="qc-allele-multi" href="tests/index.md?branch=qc-allele-multi" data-test-branch="MNP or long indel" aria-label="Tests for MNP or long indel">Tests</a>
        - **Two single-base alleles.** Write `allele=1 snp`. <a class="hdt-test-link" id="qc-allele-snp" href="tests/index.md?branch=qc-allele-snp" data-test-branch="SNP" aria-label="Tests for SNP">Tests</a>
        - **One single-base allele and one longer allele.** Longer EA writes `allele=2 insertion`. Longer NEA writes `allele=3 deletion`. <a class="hdt-test-link" id="qc-allele-indel" href="tests/index.md?branch=qc-allele-indel" data-test-branch="Insertion or deletion" aria-label="Tests for Insertion or deletion">Tests</a>
        - **Unequal lengths involving an empty allele.** Write `allele=9 indel` (type unspecified). <a class="hdt-test-link" id="qc-allele-empty" href="tests/index.md?branch=qc-allele-empty" data-test-branch="Empty allele, indel type unspecified" aria-label="Tests for Empty allele, indel type unspecified">Tests</a>
        - **No classification applies.** No status write.

</div>

### Statistics, normalization and initial sorting {#statistics-normalization-and-initial-sorting}

<div class="hdt" markdown="1">

- **For each supported statistic column, can any row pass the range check?** Bounds come from the [reserved columns](reference/columns.md). Integer checks include the bounds. Float checks use strict bounds expanded by the default tolerance of `1e-7`.
    - **Column is absent or has no applicable range.** Skip its range check. No status write. <a class="hdt-test-link" id="qc-stat-skip" href="tests/index.md?branch=qc-stat-skip" data-test-branch="Range check skipped" aria-label="Tests for Range check skipped">Tests</a>
    - **Column is entirely missing, or none of the remaining values passes.** Drop the column. No status write. A dropped EAF column can make the frequency stage skip. <a class="hdt-test-link" id="qc-stat-drop-column" href="tests/index.md?branch=qc-stat-drop-column" data-test-branch="Entire statistic column dropped" aria-label="Tests for Entire statistic column dropped">Tests</a>
    - **At least one row passes, but this row is missing, unparseable or outside the range.** <span class="hdt-result gl-diagram-label" data-tone="neutral">Removed</span> The range check uses its own removal default in both composite workflows, even with `remove=False`. <a class="hdt-test-link" id="qc-stat-drop-row" href="tests/index.md?branch=qc-stat-drop-row" data-test-branch="Invalid statistic row removed" aria-label="Tests for Invalid statistic row removed">Tests</a>
    - **This row passes.** Keep the converted value. No status write. <a class="hdt-test-link" id="qc-stat-pass" href="tests/index.md?branch=qc-stat-pass" data-test-branch="Valid statistic kept" aria-label="Tests for Valid statistic kept">Tests</a>
- **Compare available related statistics.** Consistency checks report discrepancies in the log. No status write. <a class="hdt-test-link" id="qc-stat-consistency" href="tests/index.md?branch=qc-stat-consistency" data-test-branch="Related statistics disagree" aria-label="Tests for Related statistics disagree">Tests</a>
- **Is normalization enabled?**
    - **No.** Skip normalization. No status write. <a class="hdt-test-link" id="qc-normalize-disabled" href="tests/index.md?branch=qc-normalize-disabled" data-test-branch="Normalization disabled" aria-label="Tests for Normalization disabled">Tests</a>
    - **Yes, but the row has neither `allele=4 mnp` nor `allele=5 long_indel`.** Skip normalization for this row. No status write. <a class="hdt-test-link" id="qc-normalize-ineligible" href="tests/index.md?branch=qc-normalize-ineligible" data-test-branch="Allele type is not eligible for normalization" aria-label="Tests for Allele type is not eligible for normalization">Tests</a>
    - **Yes, and the row is an eligible MNP or long indel.** Trim shared suffixes and prefixes, moving POS by the number of leading bases trimmed.
        - **A trim changed the row.** <span class="hdt-result gl-diagram-label" data-tone="success">Corrected</span> Add `fixed=0x08 normalized` and apply [status resets](#status-resets). <a class="hdt-test-link" id="qc-normalize-trim" href="tests/index.md?branch=qc-normalize-trim" data-test-branch="Normalization trims and resets" aria-label="Tests for Normalization trims and resets">Tests</a>
        - **Result has two distinct single-base alleles, or one single-base allele and one longer allele.** Write `allele=1 snp`, `allele=2 insertion` (longer EA), or `allele=3 deletion` (longer NEA). This classification can also apply without a trim. <a class="hdt-test-link" id="qc-normalize-type" href="tests/index.md?branch=qc-normalize-type" data-test-branch="Normalized allele type" aria-label="Tests for Normalized allele type">Tests</a>
        - **No trim and no reclassification.** No status write. <a class="hdt-test-link" id="qc-normalize-unchanged" href="tests/index.md?branch=qc-normalize-unchanged" data-test-branch="Normalization leaves row unchanged" aria-label="Tests for Normalization leaves row unchanged">Tests</a>
- **Finish the QC pass.** In standalone basic check, apply deduplication if requested and then sort. In harmonization, sort the QC output before the reference stages. See [Deduplication and sorting](#deduplication-and-sorting).

</div>

The GWAS-SSF validator applies its own file checks. Invalid P or EAF can cause
it to reject the file. <a class="hdt-test-link" id="qc-stat-ssf" href="tests/index.md?branch=qc-stat-ssf" data-test-branch="GWAS-SSF file validation" aria-label="Tests for GWAS-SSF file validation">Tests</a>

## Deduplication and sorting {#deduplication-and-sorting}

<div class="hdt" markdown="1">

- **Was deduplication requested for this call?** In standalone `basic_check()`, use `remove_dup=True`. In `harmonize()`, `remove=True` triggers the final pass after the reference stages.
    - **No.** Skip deduplication. No status write. <a class="hdt-test-link" id="qc-dedup-skip" href="tests/index.md?branch=qc-dedup-skip" data-test-branch="Deduplication disabled" aria-label="Tests for Deduplication disabled">Tests</a>
    - **Yes, but no deduplication key has all of its columns.** No duplicate status write. <a class="hdt-test-link" id="qc-dedup-no-key" href="tests/index.md?branch=qc-dedup-no-key" data-test-branch="Deduplication has no usable key" aria-label="Tests for Deduplication has no usable key">Tests</a>
    - **Yes, with applicable keys.** Prefer the smallest P when available, using a stable sort. With two or more zero P values, rows are sorted by descending −log10(P): MLOG10P when present, otherwise a temporary value from Z, BETA/SE or P. No column is added or changed. Apply the available keys in order: SNPID → rsID → CHR/POS/EA/NEA → CHR/POS. Within each pass, incomplete keys are kept. Where TRAIT exists, group within each trait.
        - **A duplicate or same-site pass drops the row.** <span class="hdt-result gl-diagram-label" data-tone="neutral">Removed</span> <a class="hdt-test-link" id="qc-dedup-removed" href="tests/index.md?branch=qc-dedup-removed" data-test-branch="Duplicate row removed" aria-label="Tests for Duplicate row removed">Tests</a>
        - **Row survives a same-site group in the final CHR/POS pass.** Write `dup=4 multiallelic`. This takes precedence over the duplicate-group code. <a class="hdt-test-link" id="qc-dedup-multiallelic" href="tests/index.md?branch=qc-dedup-multiallelic" data-test-branch="Multiallelic representative" aria-label="Tests for Multiallelic representative">Tests</a>
        - **Row survives a duplicate group and no same-site group takes precedence.** Write `dup=2 duplicate_kept`. <a class="hdt-test-link" id="qc-dedup-duplicate" href="tests/index.md?branch=qc-dedup-duplicate" data-test-branch="Duplicate representative" aria-label="Tests for Duplicate representative">Tests</a>
        - **Row survives without a duplicate or same-site group.** Write `dup=1 unique`. <a class="hdt-test-link" id="qc-dedup-unique" href="tests/index.md?branch=qc-dedup-unique" data-test-branch="Unique record" aria-label="Tests for Unique record">Tests</a>
- **Sort surviving rows by CHR/POS when present, then reorder columns.** No status write. <a class="hdt-test-link" id="qc-sort-genomic" href="tests/index.md?branch=qc-sort-genomic" data-test-branch="Genomic sort order" aria-label="Tests for Genomic sort order">Tests</a>

</div>

## Status resets {#status-resets}

A change from an already checked `chr`, `pos` or `allele` state clears downstream
`align`, `source`, `strand`, `panel`, `dup` and generated SNPID status. Indel
trimming also performs these resets on changed rows. See the
[STATUS reset rules](StatusCode.md#what-resets-what) for the full mapping.
