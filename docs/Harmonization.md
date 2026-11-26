# Harmonization

!!! note "Worked example"
    For a worked example, see the
    [harmonization tutorial](tutorial/03-harmonize.md) and the
    [harmonization API and CLI reference](reference/harmonize.md).

See [Allele frequency](calculations/allele-frequency.md) for the frequency comparison and inference rules.

GWASLab provides reference-dependent harmonization functions.

## Harmonization Workflow

`Sumstats.harmonize()` runs the stages below in order on a loaded `Sumstats` object.
Use reference files on the same genome build as the input. Each reference stage runs
when its input is supplied and the required columns are available.

[Open the complete harmonization decision tree](HarmonizationDecisionTree.md){ .md-button }

<ol class="gl-diagram-flow" aria-label="Harmonization stages" role="list">
  <li class="glf-node gl-diagram-card">
    <em aria-hidden="true">1</em>
    <strong class="gl-diagram-title"><a href="QCDecisionTree.md#basic-qc">Basic QC</a></strong>
    <span class="gl-diagram-meta">Check IDs, standardize coordinates and alleles, then check statistics and normalize indels.</span>
    <span class="glf-tag gl-diagram-label"><code>basic_check=True</code></span>
  </li>
  <li class="glf-node gl-diagram-card gl-diagram-input">
    <em aria-hidden="true">2</em>
    <strong class="gl-diagram-title"><a href="HarmonizationDecisionTree.md#fasta-alignment">Align to the FASTA</a></strong>
    <span class="gl-diagram-meta">Compare EA and NEA with the reference sequence, then apply supported corrections.</span>
    <span class="glf-tag gl-diagram-label"><code>ref_seq</code></span>
  </li>
  <li class="glf-node gl-diagram-card gl-diagram-input">
    <em aria-hidden="true">3</em>
    <strong class="gl-diagram-title"><a href="HarmonizationDecisionTree.md#frequency-inference">Resolve orientation with panel frequencies</a></strong>
    <span class="gl-diagram-meta">Infer the strand of palindromic SNPs and the orientation of ambiguous indels, then apply corrections.</span>
    <span class="glf-tag gl-diagram-label"><code>ref_infer</code></span>
  </li>
  <li class="glf-node gl-diagram-card">
    <em aria-hidden="true">4</em>
    <strong class="gl-diagram-title"><a href="HarmonizationDecisionTree.md#rsid-assignment">Assign rsIDs</a></strong>
    <span class="gl-diagram-meta">Rebuild SNPIDs after the reference stages, then look up rsIDs by position and alleles.</span>
    <span class="glf-tag gl-diagram-label"><code>ref_rsid_vcf</code></span>
  </li>
  <li class="glf-node gl-diagram-card">
    <em aria-hidden="true">5</em>
    <strong class="gl-diagram-title"><a href="QCDecisionTree.md#deduplication-and-sorting">Deduplicate and sort</a></strong>
    <span class="gl-diagram-meta">Deduplicate if requested, then sort by genomic coordinates and reorder columns.</span>
    <span class="glf-tag gl-diagram-label"><code>remove=True</code> for deduplication</span>
  </li>
</ol>

```python
mysumstats.harmonize(
    ref_seq="reference.fasta",
    ref_infer="1kg.vcf.gz",
    ref_alt_freq="AF",
    ref_rsid_vcf="dbsnp.vcf.gz",
)
```

The tables use **v5 `STATUS`** field values. Each value is a hex digit in the
per-variant code, for example `align=2 (flip)`. `fixed` records changes as flags
that can be combined, so `0x01 | 0x02` records both an allele swap and a reverse
complement. See the [field layout and all values](StatusCode.md#the-field-code).

### Basic QC

With `basic_check=True` (the default), GWASLab checks IDs, coordinates, alleles and
statistics, normalizes indels, and sorts before the reference stages. Some QC
filters remove rows even with `remove=False`. See the
[QC decision tree](QCDecisionTree.md#basic-qc) for the conditions and
`STATUS` values.

### FASTA alignment

The reference check compares the effect allele (EA), the non-effect allele
(NEA), and their reverse complements with the reference sequence at CHR:POS.
For rows with a recorded FASTA outcome, it writes `source=1 (fasta)`.
The first allele-statistics correction pass then acts on `flip`, `rc`, and
`rc_flip`.

| FASTA result | `align` after the check | Correction and resulting status |
| --- | --- | --- |
| NEA matches REF | `1 match` | Keep alleles and statistics. |
| EA matches REF | `2 flip` | Swap EA/NEA and flip allele-specific statistics. Set `align=1 match` and `fixed=0x01 swapped`. |
| Reverse-complemented NEA matches REF | `3 rc` | Reverse-complement both alleles. Set `align=1 match` and `fixed=0x02 rc`. |
| Reverse-complemented EA matches REF | `4 rc_flip` | Reverse-complement and swap the alleles, then flip the statistics. Set `align=1 match` and both `fixed` flags (`0x03` together). |
| Both unequal-length alleles match | `5 ambiguous` | Keep alleles for possible resolution by panel frequencies. |
| Both unequal-length reverse complements match | `6 rc_ambiguous` | Keep alleles. |
| Neither orientation matches | `7 not_on_ref` | Keep the unresolved status. |
| No FASTA sequence for this chromosome | `8 no_ref` | Keep the unresolved status. |

An allele swap negates signed effects such as BETA and Z, complements the
effect allele frequency (`1 - EAF`), and inverts odds ratios when present.
For example, if FASTA has A and the input has EA=A, NEA=G, BETA=0.20 and
EAF=0.85, the check records `align=2 flip`. The correction yields EA=G, NEA=A,
BETA=−0.20 and EAF=0.15, with `align=1 match` and `fixed=0x01 swapped`.

### Frequency inference

With `ref_infer` and an `EAF` column, GWASLab looks up the panel frequency
(`RAF`, the panel frequency of EA) using the REF/ALT alleles at the site. A
record with REF=NEA and ALT=EA gives its ALT AF. A record with REF=EA and ALT=NEA
gives the NEA frequency, so RAF is `1 - AF`. For an aligned palindromic SNP
(A/T or C/G) that passes both MAF thresholds, it compares EAF with RAF and
`1 - RAF`. The closer frequency determines orientation, with ties classified
as forward. For an indel with `align=5 (ambiguous)`, it uses `daf_tolerance` to
test the possible orientations. When the panel contains both allele orders, it
compares each record using its own ALT frequency. The second correction pass
applies the inferred swaps and reverse-strand statistic flips.

| Outcome | `STATUS` after inference | Correction and resulting status |
| --- | --- | --- |
| Non-palindromic SNP | `strand=1 not_applicable` | No frequency-based correction. |
| Forward palindromic SNP | `strand=2 forward` | Keep alleles and statistics. |
| Reverse palindromic SNP | `strand=3 reverse` | Flip the statistics once while keeping the allele labels. Add `fixed=0x04 strand_flipped`. |
| MAF too high | `strand=4 maf_too_high` | Keep the unresolved orientation. |
| No usable panel AF for a candidate with EAF | `strand=5 not_in_panel` and `panel=4 not_found` | Keep the unresolved orientation. |
| Palindromic SNP blocked by unresolved reference alignment | `strand=6 blocked` | Keep the unresolved orientation. |
| Indel resolves to the current allele order | `align=1 match`, `source=2 panel_af`, `strand=1 not_applicable`, `panel=1 concordant` | Keep alleles and statistics. |
| Indel resolves to the swapped allele order | `align=2 flip`, `source=2 panel_af`, `strand=1 not_applicable`, `panel=1 concordant` | Swap EA/NEA and flip statistics. Set `align=1 match` and add `fixed=0x01 swapped`. |
| Indel found but frequency does not resolve its orientation | `align=5 ambiguous`, `strand=1 not_applicable`, `panel=3 found` | Keep alleles and statistics. |

### rsID assignment

With `ref_rsid_vcf`, GWASLab looks up rsIDs by CHR, POS and the allele pair on
rows with valid coordinates and eligible allele types. If `ref_seq` or
`ref_infer` was supplied, it first rebuilds SNPIDs for rows with valid
coordinates. Rows that meet the `harmonised` status preset get a full
`CHR:POS:NEA:EA` ID (`snpid=3 built_full`); other rows with valid coordinates get
`CHR:POS` (`snpid=4 built_chrpos`).

Among rows selected for lookup, it writes `rsid=2 (assigned)` when the reference
supplies an ID and `rsid=3 (missing)` when the ID is still missing.
`overwrite="empty"` fills missing IDs, `"invalid"` also replaces non-rs IDs, and
`"all"` attempts to reassign all eligible IDs.

### Deduplication and sorting

With `remove=True`, GWASLab deduplicates after the reference stages. It then
sorts coordinates when present and reorders columns. See the
[deduplication and sorting tree](QCDecisionTree.md#deduplication-and-sorting)
for the rules and `STATUS` values.

Use `mysumstats.lookup_status()` to see counts by decoded status. The object's
`is_harmonised` flag is set when the workflow finishes, including when optional
reference stages were skipped. Per-row fields show which outcomes were recorded.

## Methods summary

`.harmonize()` calls the methods below in order. You can also call them one at a time.

| Sumstats method | Main options | Description |
| --- | --- | --- |
| `.harmonize()` | `basic_check=True`, `ref_seq`, `ref_infer`, `ref_rsid_vcf`, `ref_alt_freq="AF"`, `maf_threshold=0.4`, `ref_maf_threshold=0.4`, `daf_tolerance=0.2`, `overwrite="empty"`, `threads=1`, `remove=False` | All stages in one call |
| `.check_ref()` | `ref_path` or `ref_name`, `remove=False` | Compare EA/NEA with the reference genome FASTA |
| `.infer_strand()` | `ref_path` or `ref_name`, `ref_alt_freq="AF"`, `maf_threshold=0.4`, `ref_maf_threshold=0.4`, `daf_tolerance=0.2`, `threads=6` | Infer the strand of palindromic SNPs and the orientation of ambiguous indels from panel frequencies |
| `.flip_allele_stats()` | | Apply the flips recorded in `STATUS` to the alleles and statistics |
| `.assign_rsid()` | `ref_path` or `ref_name`, `lookup_path`, `overwrite="empty"`, `threads=6` | Look up rsIDs by CHR, POS and alleles ([Assign rsID](AssignrsID.md)) |
| `.check_af()` | `ref_path` or `ref_name`, `ref_alt_freq="AF"`, `daf_tolerance=0.2`, `force=False`, `threads=6` | Compute DAF against a reference panel |
| `.plot_daf()` | `daf_threshold=0.16` | Plot study EAF against panel frequency |
| `.rsid_to_chrpos()` | `ref_path` or `ref_name`, `threads=4` | Fill CHR and POS from rsIDs ([Assign CHR/POS](AssignCHRPOS.md)) |

All parameters and their CLI flags are in the
[harmonization reference](reference/harmonize.md). Reference files can be given as a path
(`ref_path`) or as a registry name after `gl.download_ref()` (`ref_name`). For `infer_strand`
and `check_af`, `ref_name="auto"` picks the 1000 Genomes panel of the study's ancestry and build.

Chromosome notation (`1`, `chr1`, `NC_000001.10`) is mapped between the sumstats and each
reference automatically.

## Align NEA with REF in the reference genome

`.check_ref()` compares EA and NEA with the reference base at CHR:POS and records the result
in `STATUS` (`align`). It does not change the alleles. `.flip_allele_stats()` then applies the
swaps and reverse complements it found. The outcomes are in the
[FASTA alignment table](#fasta-alignment).

!!! example
    ```python
    mysumstats.check_ref(ref_path="ref_genome.fa")
    mysumstats.flip_allele_stats()
    ```

With `remove=True`, variants that match neither allele order or are not on the reference are
removed.

## Assign rsID according to CHR, POS, REF/ALT

`.assign_rsid()` looks up rsIDs in a dbSNP VCF/BCF or a lookup table, by CHR, POS and the
allele pair in either order. See [Assign rsID](AssignrsID.md) for references, overwrite modes
and caching.

!!! example
    ```python
    mysumstats.assign_rsid(ref_name="1kg_dbsnp151_hg19_auto")          # common variants
    mysumstats.assign_rsid(ref_path="GCF_000001405.25.vcf.gz", threads=8)  # the rest from dbSNP
    ```

## Check palindromic SNPs or indistinguishable indels

`.infer_strand()` uses panel allele frequencies to resolve what the reference genome alone
cannot:

- **Palindromic SNPs** (A/T, C/G) with MAF ≤ `maf_threshold` in the sumstats and
  ≤ `ref_maf_threshold` in the panel: the strand is set by whether EAF is closer to the panel
  frequency of EA or to its complement.
- **Indels** whose both allele orders match the reference (`align=5 ambiguous`): the order is
  accepted when |EAF − panel frequency| < `daf_tolerance`.
- When the panel has both a direct (`REF`=NEA, `ALT`=EA) and a swapped (`REF`=EA, `ALT`=NEA)
  record at the same site, each record is compared using its own ALT frequency.

GWASLab reads the panel VCF/BCF once with **bcftools**, extracting only the needed positions
into a lookup table cached under `~/.gwaslab_agent/lookup/` (reused with `reuse_lookup=True`).
The result goes into `STATUS` fields `strand` and `panel` (and `align` for indels). See the
[frequency inference table](#frequency-inference) for every outcome. Like `check_ref`,
`infer_strand` only records the result; run `.flip_allele_stats()` to apply it.

!!! example
    ```python
    mysumstats.infer_strand(ref_path="1kg_eas_hg19.vcf.gz", ref_alt_freq="AF")
    mysumstats.flip_allele_stats()
    ```

!!! info "DAF in GWASLab"
    **DAF** in GWASLab is the difference between the effect allele frequency (**EAF**) in the
    sumstats and the frequency of the same allele in the reference panel. It is not the derived
    allele frequency of evolutionary genetics.

## Check the difference in allele frequency

`.check_af()` compares the sumstats EAF with a reference panel and writes the difference to a
`DAF` column:

- **DAF** = EAF (sumstats) − panel frequency of EA. When the panel record has EA as `REF`, the
  ALT frequency is complemented. See [Allele frequency](calculations/allele-frequency.md).
- `STATUS` field `panel` is `concordant` when |DAF| ≤ `daf_tolerance`, otherwise `discordant`.
  It is `af_missing` for rows without EAF and `not_found` for variants not in the panel.
- By default only variants with valid coordinates (`STATUS` preset `coords_ok`) are compared.
  `force=True` compares all.

Harmonize the sumstats first, so that EA and NEA are aligned with the reference.

!!! example
    ```python
    mysumstats.check_af(ref_path="1kg_eas_hg19.vcf.gz", ref_alt_freq="AF")
    ```

**Interpretation:**

- Positive DAF: EAF in the sumstats is higher than in the panel.
- Negative DAF: EAF in the sumstats is lower than in the panel.
- Large |DAF| (> 0.2) may indicate a population difference, an allele or strand error that
  was not corrected, or an error in the EAF column. Use the panel of the study's ancestry
  (`ref_alt_freq` selects the INFO field, for example `AF_EAS`).

## Allele frequency correlation plot

After `.check_af()`, `.plot_daf()` plots the sumstats EAF against the panel frequency (left)
and the distributions of both (right). The dotted lines mark |DAF| = `daf_threshold`
(0.16 by default), and variants beyond them are drawn separately.

!!! example
    ```python
    fig = mysumstats.plot_daf()
    ```

![DAF plot of the BBJ type 2 diabetes sample against 1000 Genomes EAS](images/tutorial/daf.png)

## Flip allele-specific statistics

`.flip_allele_stats()` applies the flips recorded in `STATUS` (`align`, `source`, `strand`):
it swaps EA/NEA, negates BETA and Z, complements EAF, and inverts OR and related
statistics. Run it after `.check_ref()` and after `.infer_strand()`. `.harmonize()` runs it for
you.

!!! example
    ```python
    mysumstats.check_ref(ref_path="ref_genome.fa")
    mysumstats.flip_allele_stats()

    mysumstats.infer_strand(ref_path="1kg_eas_hg19.vcf.gz")
    mysumstats.flip_allele_stats()
    ```

## Assign CHR and POS according to rsID and reference data

`.rsid_to_chrpos()` fills in missing CHR and POS from rsIDs, using HDF5 files built once from
a dbSNP VCF. See [Assign CHR/POS](AssignCHRPOS.md).

```python
mysumstats.rsid_to_chrpos(ref_path="dbsnp_h5/", threads=6)
```

## Changes from GWASLab 4.x

| 4.x | v5 |
| --- | --- |
| `.infer_strand2(vcf_path=...)` | `.infer_strand(ref_path=...)`. Every lookup now uses one bcftools pass |
| `.infer_strand(ref_infer=..., mode=..., remove_snp=..., remove_indel=..., cache_options=...)` | `.infer_strand(ref_path=...)`; `mode`, `remove_snp`, `remove_indel` and `cache_options` were removed |
| `.harmonize(sweep_mode=True)` | Always on; the option was removed |
| `.harmonize(ref_rsid_tsv=...)` | Call `.assign_rsid(ref_path=<table>)` separately |
| `.harmonize(checkref_args={}, assignrsid_args={}, ...)` | Removed; call the methods one at a time for other settings |
| `.check_ref(ref_seq_mode=...)` | Removed |
| `.check_af(column_name=..., suffix=...)` | Removed; the result is always `DAF` |
| `.rsid_to_chrpos2()` | `.rsid_to_chrpos()` |
| 7-digit `STATUS` (digit 6 for alignment, digit 7 for strand) | Named `STATUS` fields such as `align`, `strand` and `panel`. See [converting 7-digit codes](StatusCode.md#converting-7-digit-codes) |
