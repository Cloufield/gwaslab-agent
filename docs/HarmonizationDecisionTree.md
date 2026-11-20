# Harmonization Decision Tree

Trace one variant through v5 `Sumstats.harmonize()`. Follow the arrows from each blue decision box to the matching branch. Dashed arrows show the order of successive checks. The frequency stage links to separate trees for each variant type.

[Workflow overview](Harmonization.md#harmonization-workflow) · [STATUS field reference and v4 codes](StatusCode.md#the-field-code)

<nav class="hdt-map" aria-label="Harmonization stages">
  <a href="../QCDecisionTree/#basic-qc"><span>01</span>Basic QC</a>
  <a href="#fasta-alignment"><span>02</span>FASTA alignment</a>
  <a href="#frequency-inference"><span>03</span>Frequency inference</a>
  <a href="#rsid-assignment"><span>04</span>rsID assignment</a>
  <a href="../QCDecisionTree/#deduplication-and-sorting"><span>05</span>Deduplication</a>
</nav>

<div class="hdt-legend" aria-label="Decision tree legend">
  <span class="hdt-result hdt-continue">Continue</span>
  <span class="hdt-result hdt-corrected">Corrected</span>
  <span class="hdt-result hdt-unresolved">Unresolved</span>
  <span class="hdt-result hdt-removed">Removed</span>
</div>

Each leaf lists the fields written at that point. Other fields carry forward, subject to the [reset rules](#status-resets). **No status write** carries forward all existing values. A field on fresh input stays at `0` until written. The `fixed` values are additive bit flags. Removed rows have no output `STATUS`.

## 1. Basic QC {#basic-qc}

With `basic_check=True` (the default), the initial QC pass checks IDs,
coordinates, alleles and statistics, normalizes indels, and sorts before the
reference stages. With `basic_check=False`, the workflow skips this pass.
See the [Basic QC decision tree](QCDecisionTree.md#basic-qc) for each
branch and its status or removal outcome.

## 2. FASTA alignment and correction {#fasta-alignment}

EA is the effect allele, NEA the non-effect allele, and RC the reverse complement. A sequence match compares an allele against the FASTA starting at the same one-based POS, over that allele's length. Each recorded outcome in this stage writes `source=1 fasta`.

<div class="hdt" markdown="1">

- **Is `ref_seq` supplied, with CHR, POS, EA, NEA and STATUS present?**
    - **No.** Skip the FASTA check and its correction pass. No status write.
    - **Yes, but POS is missing or nonpositive, or EA or NEA is missing at this point.** Skip the reference comparison for this row. No new FASTA status. The correction pass still evaluates any existing status.
    - **Yes, but the chromosome has no loaded FASTA sequence.** <span class="hdt-result hdt-unresolved">Unresolved</span> Write `align=8 no_ref`. See [FASTA diagnostics](#fasta-diagnostics).
    - **Yes, with sequence available.** Compare the alleles in this order.
        - **Only NEA matches.** <span class="hdt-result hdt-continue">Continue</span> Write `align=1 match`. Keep the allele order.
        - **Only EA matches.** Write `align=2 flip`.
            - **Swap EA/NEA and flip statistics.** <span class="hdt-result hdt-corrected">Corrected</span> Write `align=1 match` and add `fixed=0x01 swapped`. See [statistic flips](#statistic-flips) for effect sizes and confidence intervals.
        - **Both match and their lengths differ.** <span class="hdt-result hdt-unresolved">Unresolved</span> Write `align=5 ambiguous`. Keep the alleles for possible frequency inference.
        - **Both match and their lengths are equal.** No FASTA outcome is written. An equal-allele row can reach this branch when retained by QC.
        - **Neither matches directly.** Check their reverse complements.
            - **Only RC(NEA) matches.** Write `align=3 rc`.
                - **Reverse-complement both alleles.** <span class="hdt-result hdt-corrected">Corrected</span> Write `align=1 match` and add `fixed=0x02 rc`.
            - **Only RC(EA) matches.** Write `align=4 rc_flip`.
                - **Reverse-complement and swap the alleles, then flip statistics.** <span class="hdt-result hdt-corrected">Corrected</span> Write `align=1 match` and add `fixed=0x01 swapped` and `fixed=0x02 rc`.
            - **Both reverse complements match and lengths differ.** <span class="hdt-result hdt-unresolved">Unresolved</span> Write `align=6 rc_ambiguous`. Keep the alleles.
            - **Neither reverse complement matches.** <span class="hdt-result hdt-unresolved">Unresolved</span> Write `align=7 not_on_ref`. Keep the alleles. See [FASTA diagnostics](#fasta-diagnostics).
            - **Both reverse complements match and lengths are equal.** No FASTA outcome is written.

</div>

### Flipping allele-specific statistics {#statistic-flips}

A statistic flip negates signed effects such as BETA and Z, replaces EAF with
`1 − EAF`, and takes the reciprocal of OR or HR. The new confidence interval is
`[1 / old upper, 1 / old lower]`. Both calculations use the original bounds.
For a reverse palindrome the same statistic flip runs with the allele labels
left in place. [#209](https://github.com/Cloufield/gwaslab/issues/209)

### FASTA diagnostics {#fasta-diagnostics}

The FASTA check inside this workflow retains reference mismatches even with
`harmonize(remove=True)`. With `align=8 no_ref`, check that the FASTA contains the
chromosome and that its contig label maps to the input CHR, especially for chrX.
With `align=7 not_on_ref`, the chromosome was loaded. Check the [genome build](InferBuild.md),
one-based POS, and the actual sequence at the site. After [liftover](LiftOver.md),
compare against the target build's FASTA. A low match rate alone does not establish
which of these caused the mismatch. [#208](https://github.com/Cloufield/gwaslab/issues/208) ·
[#212](https://github.com/Cloufield/gwaslab/issues/212)

## 3. Frequency inference and correction {#frequency-inference}

`MAF(x) = min(x, 1 − x)`. The study and reference MAF cutoffs both default to
`0.40`, with `1e-6` added at the boundary. The indel DAF tolerance defaults to
`0.20`.

<div class="hdt" markdown="1">

- **Is `ref_infer` supplied, with CHR, POS, EA, NEA, STATUS and EAF present?**
    - **No.** Skip inference and the second correction pass. No status write.
    - **Yes.** Use the selected [reference file](#reference-file-inputs). Follow [VCF candidate lookup](#vcf-candidate-lookup), then [dispatch by allele type](#af-dispatch).

</div>

### Reference file inputs {#reference-file-inputs}

`ref_infer` takes one VCF/BCF path for AF inference, or `"auto"` to select one
population panel for the study's ancestry and build. `ref_rsid_vcf` is a separate
input that takes one VCF/BCF path for rsID assignment. Both inputs can be used
in the same call. Each parameter accepts a single reference. There is no
file-list merge or fallback within either parameter. Reports of using dbSNP
releases in separate calls concern rsID assignment across references. [#192](https://github.com/Cloufield/gwaslab/issues/192)

### VCF candidate lookup {#vcf-candidate-lookup}

The lookup reads the VCF/BCF INFO tag named by `ref_alt_freq` (default `AF`).
In VCF, `Number=A` lists one value per ALT in ALT order. `Number=R` lists REF
first, then the ALTs. This workflow's comparison needs one numeric ALT
frequency per matched allele pair. [VCF format specification](https://samtools.github.io/hts-specs/VCFv4.3.pdf)

<div class="hdt" markdown="1">

- **Retrieve records at CHR:POS, then match the allele pair.**
    - **No record at the position, or no matching allele pair in either order.** No AF is assigned for the row. Continue with missing RAF if it was not already present. Lookup itself writes no `STATUS`.
    - **REF=NEA and ALT=EA.** Collect the direct candidate.
    - **REF=EA and ALT=NEA.** Collect the swapped candidate. Both order checks can succeed at the same site.
- **Does a lookup chunk contain duplicates for the same CHR:POS:REF:ALT?**
    - **Yes.** Keep the first row for that key in the chunk. DAF is not used at this step. Record order can change the selected AF and the inferred outcome. No duplicate status is written to the sumstats row.
    - **No.** Keep the candidates for their respective allele orders.
- **What reaches inference from the selected INFO tag?**
    - **Numeric scalar, including `0`.** <span class="hdt-result hdt-continue">Continue</span> Use the direct AF for RAF when available. Otherwise use the swapped record's ALT AF as stored. The swapped AF is also kept separately for the indel comparison.
    - **Pandas-missing AF after lookup.** Eligible rows with EAF and without RAF can reach `strand=5 not_in_panel` and `panel=4 not_found`. The status does not distinguish a missing record from a missing usable frequency.
    - <strong id="af-lookup-errors">Dot or missing INFO value retained as text, or a comma-separated AF vector.</strong> <span class="hdt-result hdt-unresolved">Known limitation</span> An unsplit multi-ALT row can yield expanded ALT rows that still carry the full AF vector. If inference tries to use that text as a frequency, the call can stop with `TypeError`. Earlier steps may already have written status. This error has no per-row inference code.

</div>

<strong id="reference-panel-history">Reference panel preparation.</strong> In a
historical EAS panel report, preprocessing retained a zero-frequency ALT and
lost a different ALT at the same position. A numeric zero is a usable value
for the record that carries it. A lookup against the already prepared panel
cannot recover the discarded ALT. Runtime lookup deduplicates by the whole
allele key within a chunk, so it can retain different ALTs at the same position.
The 1000 Genomes release and ancestry used to prepare the panel also determine
which records and frequencies it contains.
[#180](https://github.com/Cloufield/gwaslab/issues/180) ·
[#193](https://github.com/Cloufield/gwaslab/issues/193) ·
[#197](https://github.com/Cloufield/gwaslab/issues/197)

### Dispatch by allele type {#af-dispatch}

<div class="hdt" data-choice="Which allele pair reached frequency inference?" markdown="1">

- <strong id="non-palindromic-panel-coverage">Non-palindromic single-base pair with both alleles present and neither equal to `.`.</strong> Write `strand=1 not_applicable` whether or not there is a matching panel record. Preserve `align` and `panel`. A row can have `align=1 match` from FASTA and still have no usable RAF and `panel=0 unchecked`. [#207](https://github.com/Cloufield/gwaslab/issues/207)
- **Palindromic single-base pair (A/T or C/G, in either order).** Follow [Palindromic SNPs](#palindromic-snps).
- **At least one allele longer than one base, both present and neither equal to `.`.** Follow [Indel eligibility](#indel-eligibility).
- **No pair qualifies.** No inference status write.

</div>

### Palindromic SNPs {#palindromic-snps}

This branch compares EAF with RAF and `1 − RAF` after checking both study and
reference MAF. It uses that single RAF even when a separate swapped-record
ALT AF is also available. The smaller DAF determines orientation, with no
indel-style DAF cutoff. The v5 workflow forwards the supplied `maf_threshold`
and `ref_maf_threshold` to this check. Read the per-row `strand` and `panel`
fields to check the individual outcome. [#175](https://github.com/Cloufield/gwaslab/issues/175) ·
[#189](https://github.com/Cloufield/gwaslab/issues/189) ·
[#195](https://github.com/Cloufield/gwaslab/issues/195) ·
[#200](https://github.com/Cloufield/gwaslab/issues/200)

<div class="hdt" markdown="1">

- **Is EAF present and does its MAF exceed the study cutoff?**
    - **Yes.** <span class="hdt-result hdt-unresolved">Unresolved</span> Write `strand=4 maf_too_high` before evaluating alignment.
    - **No.** Check the existing alignment and strand.
        - **Alignment is other than `match` or the alignment source is `panel_af`, and strand is `unchecked` or `blocked`.** <span class="hdt-result hdt-unresolved">Unresolved</span> Write `strand=6 blocked`.
        - **Otherwise ineligible.** If alignment is unsuitable or strand is outside `unchecked`, `not_in_panel`, `blocked` and `af_missing`, leave the prior inference status in place.
        - **Eligible alignment and strand.** Check the frequencies.
            - **EAF is missing.** <span class="hdt-result hdt-unresolved">Unresolved</span> No inference status write.
            - **EAF exists but RAF is missing.** <span class="hdt-result hdt-unresolved">Unresolved</span> Write `strand=5 not_in_panel` and `panel=4 not_found`. A missing usable frequency can produce this result even when a panel record exists.
            - **RAF MAF exceeds the reference cutoff.** <span class="hdt-result hdt-unresolved">Unresolved</span> Write `strand=4 maf_too_high`.
            - **Both MAF checks pass, and `abs(EAF − RAF) ≤ abs(EAF − (1 − RAF))`.** Write `strand=2 forward`. This includes a tie. Keep alleles and statistics.
            - **Both MAF checks pass, and `abs(EAF − (1 − RAF))` is smaller.** Write `strand=3 reverse`.
                - **Flip statistics if the correction flag is clear.** <span class="hdt-result hdt-corrected">Corrected</span> Add `fixed=0x04 strand_flipped` when applying the flip. Keep the allele labels and `strand=3 reverse`.

</div>

### Indel eligibility {#indel-eligibility}

<div class="hdt" markdown="1">

- **Is `align=5 ambiguous` and either `strand=0 unchecked` or `panel` outside `concordant`, `discordant` and `found`?**
    - **No.** No inference status write. In particular, `rc_ambiguous` goes through this exit.
    - **Yes.** Check availability and MAF before choosing a comparison.
        - **EAF missing.** <span class="hdt-result hdt-unresolved">Unresolved</span> No inference status write.
        - **EAF present, neither order supplies AF and RAF is missing.** <span class="hdt-result hdt-unresolved">Unresolved</span> Write `strand=5 not_in_panel` and `panel=4 not_found`.
        - **Study MAF or annotated RAF MAF exceeds its cutoff.** <span class="hdt-result hdt-unresolved">Unresolved</span> Write `strand=4 maf_too_high`. See the [direct RAF MAF limitation](#direct-raf-maf-gate).
        - **Both MAF checks pass and only the direct record supplies AF.** Follow [Single-record indels](#single-record-indels).
        - **Both MAF checks pass and only the swapped record supplies AF.** Follow the [swapped-only path](#swapped-only-af).
        - **Both MAF checks pass and both directions supply AF.** Follow [Two-record indels](#two-record-indels).

</div>

### Single-record indels {#single-record-indels}

Use `D_direct = abs(EAF − RAF)` and `D_swap = abs(EAF − (1 − RAF))`. Apply these tests in order.

<div class="hdt" data-choice="Which frequency difference passes the tolerance?" markdown="1">

- **`D_direct < daf_tolerance`.** Use the [current-order exit](#indel-current-order), including when both differences pass.
- **`D_direct ≥ daf_tolerance` and `D_swap < daf_tolerance`.** Use the [swapped-order exit](#indel-swapped-order).
- **Both differences are ≥ the tolerance.** Use the [unresolved exit](#indel-unresolved). A difference exactly at the tolerance fails.

</div>

### Swapped-only AF {#swapped-only-af}

<div class="hdt" markdown="1">

- **Only the swapped record supplied numeric ALT AF, and its RAF passed the MAF gate.**
    - **Run the two-record comparison using the fallback RAF and the separate swapped AF.** <span class="hdt-result hdt-unresolved">Known limitation</span> Both inputs can contain the same value from the swapped record. The comparison can select the [current-order exit](#indel-current-order) even when the direct record is absent. It can also select the [swapped-order exit](#indel-swapped-order) or the [unresolved exit](#indel-unresolved) using the same comparison rules.

</div>

For example, with EAF `0.85` and only the swapped record at ALT AF `0.85`,
the fallback gives direct DAF `0` and swapped DAF `0.70`. The current code keeps
EA and NEA and writes `align=1 match` and `panel=1 concordant`.

### Two-record indels {#two-record-indels}

The direct record has REF=NEA and ALT=EA. The swapped record has REF=EA and
ALT=NEA. Calculate `D_direct = abs(RAF − EAF)` and
`D_swap = abs(AF_swapped − (1 − EAF))`. With AF from both records, RAF comes
from the direct record. Each difference then uses its own record's AF.
The earlier gate checks RAF MAF before the comparison. At comparison time,
the swapped candidate is excluded if its own MAF exceeds the reference cutoff.

<div class="hdt" data-choice="Which qualifying record has the smaller difference?" markdown="1">

- **Smallest remaining difference is ≥ `daf_tolerance`.** Use the [unresolved exit](#indel-unresolved).
- **Smallest remaining difference is below tolerance for the current order, or both qualifying differences tie.** Use the [current-order exit](#indel-current-order).
- **Smallest remaining difference is below tolerance for the swapped order alone.** Use the [swapped-order exit](#indel-swapped-order).

</div>

<div class="hdt" markdown="1">

- <strong id="issue-230-example">Example from issue #230.</strong> Input EA=T, NEA=TG and EAF=`0.845`. Direct ALT AF is approximately `0.862` and swapped ALT AF is `0`.
    - **Direct DAF ≈ `0.017`, swapped DAF = `0.155`.** Both are below the default tolerance. Select the [current-order exit](#indel-current-order) and retain EA=T, NEA=TG and the original statistics.
- <strong id="direct-raf-maf-gate">Direct RAF MAF exceeds the cutoff before the two-record comparison.</strong>
    - **The swapped candidate could pass on its own.** <span class="hdt-result hdt-unresolved">Known limitation</span> With EAF `0.85`, direct AF `0.50` and swapped AF `0.15`, the swapped DAF is `0`. The current workflow stops at the direct RAF MAF gate, leaving `align=5 ambiguous` and writing `strand=4 maf_too_high`. It does not write a new `panel` value.

</div>

[#230](https://github.com/Cloufield/gwaslab/issues/230)

### Indel status exits {#indel-status-exits}

<div class="hdt" data-choice="Which allele order did the panel support?" markdown="1">

- <strong id="indel-current-order">Current-order exit.</strong> <span class="hdt-result hdt-continue">Continue</span> Write `align=1 match`, `source=2 panel_af`, `strand=1 not_applicable` and `panel=1 concordant`. Keep alleles and statistics.
- <strong id="indel-swapped-order">Swapped-order exit.</strong> Write `align=2 flip`, `source=2 panel_af`, `strand=1 not_applicable` and `panel=1 concordant`.
    - **`allele` is insertion, deletion or indel, or is a SNP marked normalized.** <span class="hdt-result hdt-corrected">Corrected</span> Swap EA/NEA and flip statistics. Write `align=1 match` and add `fixed=0x01 swapped`.
    - **Other allele states.** <span class="hdt-result hdt-unresolved">Unresolved</span> Retain `align=2 flip` and the original allele order and statistics.
- <strong id="indel-unresolved">Unresolved exit.</strong> <span class="hdt-result hdt-unresolved">Unresolved</span> Write `strand=1 not_applicable` and `panel=3 found`. Keep `align=5 ambiguous`, the previous source, alleles and statistics.

</div>

The correction pass reads the row's current status, including an existing reverse-strand decision on a rerun. It applies the palindrome flip only when `align=1 match`, the source is other than `panel_af`, the strand is `reverse` or `assumed_reverse`, and `fixed` lacks `strand_flipped`. The `STRAND` annotation column and the `STATUS.strand` field are separate.

## 4. Rebuild SNPIDs and assign rsIDs {#rsid-assignment}

<div class="hdt" markdown="1">

- **Is `ref_rsid_vcf` supplied?**
    - **No.** Skip both ID steps. No status write.
    - **Yes, and `ref_seq` or `ref_infer` was supplied.** Run ID classification again and standardize separators before the lookup, even if a reference substep was skipped.
        - **Missing SNPID and existing rsID text has coordinate form.** Copy that text and write `snpid=1 chrpos`, unless the coordinate rebuild below replaces it.
        - **Coordinates pass `coords_ok` and row meets the `harmonised` preset.** Build `CHR:POS:NEA:EA` and write `snpid=3 built_full` when the ID is available.
        - **Coordinates pass `coords_ok` but row does not meet `harmonised`.** Build `CHR:POS` and write `snpid=4 built_chrpos` when the ID is available.
        - **Coordinates are ineligible.** Keep the result of ID checking or copying. No coordinate-based status write.
    - **Yes, without `ref_seq` or `ref_infer`.** Skip SNPID rebuild and proceed to rsID lookup.
- **Are CHR, POS, EA, NEA and STATUS present for rsID lookup?**
    - **No.** Skip lookup. No assignment status write.
    - **Yes, but row fails `coords_ok` or `alleles_ok`.** Skip assignment for this row. No assignment status write.
    - **Yes, and row is eligible.** Apply `overwrite` to decide whether to look it up.
        - **`empty` (default).** Look up missing IDs only.
        - **`invalid`.** Clear nonmissing values outside the form `rs` followed by digits, then look up missing IDs.
        - **`all`.** Clear existing eligible IDs and look them up again.
- **Does an eligible row still need a lookup after overwrite?**
    - **No.** Keep its ID and status.
    - **Yes, and reference lookup by position and allele pair returns an ID.** Write `rsid=2 assigned`.
    - **Yes, and the ID is still missing after lookup.** <span class="hdt-result hdt-unresolved">Unresolved</span> Write `rsid=3 missing`. See [rsID reference diagnostics](#rsid-reference-diagnostics).

</div>

`coords_ok` requires `chr=1 valid` and `pos=1 valid`. `alleles_ok` accepts SNP, insertion, deletion and unspecified indel. The [preset reference](StatusCode.md#reading-the-status-of-a-sumstats) explains how to inspect row-level status. For a full SNPID, `harmonised` also requires matching alignment and a resolved or inapplicable strand, including the recorded correction for a reverse palindrome.

### rsID reference diagnostics {#rsid-reference-diagnostics}

The lookup uses the VCF ID column. An empty chromosome lookup or unusually
low assignment rate can be a sign of an incomplete TBI/CSI index. This
warning is a heuristic and writes no additional `STATUS`. Validate the index
against the local VCF and check the position and both allele orders before
concluding the record is absent. Different dbSNP releases can also yield
different mappings when used in separate assignment calls. [#192](https://github.com/Cloufield/gwaslab/issues/192) ·
[#228](https://github.com/Cloufield/gwaslab/issues/228) ·
[#231](https://github.com/Cloufield/gwaslab/issues/231)

The old multithreaded rsID permutation in v4.2.0–4.2.1 was a historical
assignment bug. The v4 TSV-to-VCF overwrite report concerned a different
input path. See the [rsID assignment guide](AssignrsID.md#overwrite-modes)
for reference and overwrite options. [#225](https://github.com/Cloufield/gwaslab/issues/225) ·
[#228](https://github.com/Cloufield/gwaslab/issues/228)

## 5. Deduplication and final sorting {#deduplication-and-sorting}

After the reference stages, `remove=True` triggers the final deduplication pass.
The workflow then sorts by CHR/POS when available and reorders the columns.
When it finishes, it sets the object-level `is_harmonised` flag.
See the [deduplication and sorting tree](QCDecisionTree.md#deduplication-and-sorting)
for the rules and per-row status.

## Status resets {#status-resets}

See [QC status resets](QCDecisionTree.md#status-resets) for changes to coordinates or allele classification. A recorded alignment change normally clears `strand`. The correction passes that rewrite `align` to `match` preserve the strand decision and use `fixed` to record the correction.

Missing or unusable references that raise an error stop the call. Errors are reported as exceptions rather than encoded as per-variant statuses. To inspect the output of a completed call, use `mysumstats.lookup_status()` or decode the `STATUS` column by field with the [STATUS API](StatusCode.md#using-the-field-code).

## GitHub issue index {#github-issue-index}

| Reported case | Where to find it in the tree |
| --- | --- |
| [#230](https://github.com/Cloufield/gwaslab/issues/230) · Direct and swapped VCF records at one site | [Worked example](#issue-230-example), [swapped-only AF](#swapped-only-af) and [early RAF MAF gate](#direct-raf-maf-gate) |
| [#180](https://github.com/Cloufield/gwaslab/issues/180), [#193](https://github.com/Cloufield/gwaslab/issues/193), [#197](https://github.com/Cloufield/gwaslab/issues/197) · AF zero, panel versions and multiallelic preparation | [Candidate lookup](#vcf-candidate-lookup), [AF error exit](#af-lookup-errors) and [panel preparation](#reference-panel-history) |
| [#175](https://github.com/Cloufield/gwaslab/issues/175), [#189](https://github.com/Cloufield/gwaslab/issues/189), [#195](https://github.com/Cloufield/gwaslab/issues/195), [#200](https://github.com/Cloufield/gwaslab/issues/200) · Palindrome comparison, MAF cutoffs and missing information | [Palindromic SNPs](#palindromic-snps) |
| [#207](https://github.com/Cloufield/gwaslab/issues/207) · FASTA match without panel coverage | [Non-palindromic SNP exit](#non-palindromic-panel-coverage) |
| [#208](https://github.com/Cloufield/gwaslab/issues/208), [#212](https://github.com/Cloufield/gwaslab/issues/212) · Reference build and chrX matching | [FASTA diagnostics](#fasta-diagnostics) |
| [#209](https://github.com/Cloufield/gwaslab/issues/209) · Confidence interval reversal | [Statistic flips](#statistic-flips) |
| [#192](https://github.com/Cloufield/gwaslab/issues/192), [#225](https://github.com/Cloufield/gwaslab/issues/225), [#231](https://github.com/Cloufield/gwaslab/issues/231) · Mixed dbSNP releases, historical rsID permutation and low assignment rates | [File inputs](#reference-file-inputs) and [rsID diagnostics](#rsid-reference-diagnostics) |
| [#228](https://github.com/Cloufield/gwaslab/issues/228) · Historical sweep-mode strand flip, MAF options, index coverage and TSV-to-VCF overwrite | [Palindromic SNPs](#palindromic-snps) and [rsID diagnostics](#rsid-reference-diagnostics) |
