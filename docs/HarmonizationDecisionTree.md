# Harmonization Decision Tree

Trace one variant through v5 `Sumstats.harmonize()`. Follow the arrows from each blue decision box to the matching branch. Dashed arrows show the order of successive checks. The frequency stage links to separate trees for each variant type.

[Workflow overview](Harmonization.md#harmonization-workflow) · [STATUS field reference and v4 codes](StatusCode.md#the-field-code)

Look up a reference mismatch, frequency decision or unmapped position in the
[genome builds and harmonization checklist](DataValidationChecklist.md#group-05).

<nav class="hdt-map" aria-label="Harmonization stages">
  <a class="gl-diagram-card" href="QCDecisionTree.md#basic-qc"><span>01</span>Basic QC</a>
  <a class="gl-diagram-card" href="#fasta-alignment"><span>02</span>FASTA alignment</a>
  <a class="gl-diagram-card" href="#frequency-inference"><span>03</span>Frequency inference</a>
  <a class="gl-diagram-card" href="#rsid-assignment"><span>04</span>rsID assignment</a>
  <a class="gl-diagram-card" href="QCDecisionTree.md#deduplication-and-sorting"><span>05</span>Deduplication</a>
</nav>

<div class="hdt-legend gl-diagram-legend" aria-label="Decision tree legend">
  <span class="hdt-result gl-diagram-label" data-tone="info">Continue</span>
  <span class="hdt-result gl-diagram-label" data-tone="success">Corrected</span>
  <span class="hdt-result gl-diagram-label" data-tone="warning">Unresolved</span>
  <span class="hdt-result gl-diagram-label" data-tone="neutral">Removed</span>
</div>

Each leaf lists the fields written at that point. Other fields carry forward, subject to the [reset rules](#status-resets). **No status write** carries forward all existing values. A field on fresh input stays at `0` until written. The `fixed` values are additive bit flags. Removed rows have no output `STATUS`.
Use **Tests** on a result to see the variants that exercise that branch.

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
    - **No.** Skip the FASTA check and its correction pass. No status write. <a class="hdt-test-link" id="harm-fasta-skip" href="tests/index.md?branch=harm-fasta-skip" data-test-branch="FASTA stage skipped" aria-label="Tests for FASTA stage skipped">Tests</a>
    - **Yes, but POS is missing or nonpositive, or EA or NEA is missing at this point.** Skip the reference comparison for this row. No new FASTA status. The correction pass still evaluates any existing status. <a class="hdt-test-link" id="harm-fasta-row-skip" href="tests/index.md?branch=harm-fasta-row-skip" data-test-branch="Variant skipped during FASTA alignment" aria-label="Tests for Variant skipped during FASTA alignment">Tests</a>
    - **Yes, but the chromosome has no loaded FASTA sequence.** <span class="hdt-result gl-diagram-label" data-tone="warning">Unresolved</span> Write `align=8 no_ref`. See [FASTA diagnostics](#fasta-diagnostics). <a class="hdt-test-link" id="harm-fasta-no-reference" href="tests/index.md?branch=harm-fasta-no-reference" data-test-branch="No FASTA contig" aria-label="Tests for No FASTA contig">Tests</a>
    - **Yes, with sequence available.** Compare the alleles in this order.
        - **Only NEA matches.** <span class="hdt-result gl-diagram-label" data-tone="info">Continue</span> Write `align=1 match`. Keep the allele order. <a class="hdt-test-link" id="harm-fasta-match" href="tests/index.md?branch=harm-fasta-match" data-test-branch="NEA matches FASTA" aria-label="Tests for NEA matches FASTA">Tests</a>
        - **Only EA matches.** Write `align=2 flip`.
            - **Swap EA/NEA and flip statistics.** <span class="hdt-result gl-diagram-label" data-tone="success">Corrected</span> Write `align=1 match` and add `fixed=0x01 swapped`. See [statistic flips](#statistic-flips) for effect sizes and confidence intervals. <a class="hdt-test-link" id="harm-fasta-swap" href="tests/index.md?branch=harm-fasta-swap" data-test-branch="EA matches FASTA, swap and flip statistics" aria-label="Tests for EA matches FASTA, swap and flip statistics">Tests</a>
        - **Both match and their lengths differ.** <span class="hdt-result gl-diagram-label" data-tone="warning">Unresolved</span> Write `align=5 ambiguous`. Keep the alleles for possible frequency inference. <a class="hdt-test-link" id="harm-fasta-ambiguous" href="tests/index.md?branch=harm-fasta-ambiguous" data-test-branch="Both alleles match FASTA" aria-label="Tests for Both alleles match FASTA">Tests</a>
        - **Both match and their lengths are equal.** No FASTA outcome is written. An equal-allele row can reach this branch when retained by QC. <a class="hdt-test-link" id="harm-fasta-equal" href="tests/index.md?branch=harm-fasta-equal" data-test-branch="Equal direct FASTA matches" aria-label="Tests for Equal direct FASTA matches">Tests</a>
        - **Neither matches directly.** Check their reverse complements.
            - **Only RC(NEA) matches.** Write `align=3 rc`.
                - **Reverse-complement both alleles.** <span class="hdt-result gl-diagram-label" data-tone="success">Corrected</span> Write `align=1 match` and add `fixed=0x02 rc`. <a class="hdt-test-link" id="harm-fasta-rc" href="tests/index.md?branch=harm-fasta-rc" data-test-branch="Reverse-complement alleles" aria-label="Tests for Reverse-complement alleles">Tests</a>
            - **Only RC(EA) matches.** Write `align=4 rc_flip`.
                - **Reverse-complement and swap the alleles, then flip statistics.** <span class="hdt-result gl-diagram-label" data-tone="success">Corrected</span> Write `align=1 match` and add `fixed=0x01 swapped` and `fixed=0x02 rc`. <a class="hdt-test-link" id="harm-fasta-rc-swap" href="tests/index.md?branch=harm-fasta-rc-swap" data-test-branch="Reverse-complement and swap" aria-label="Tests for Reverse-complement and swap">Tests</a>
            - **Both reverse complements match and lengths differ.** <span class="hdt-result gl-diagram-label" data-tone="warning">Unresolved</span> Write `align=6 rc_ambiguous`. Keep the alleles. <a class="hdt-test-link" id="harm-fasta-rc-ambiguous" href="tests/index.md?branch=harm-fasta-rc-ambiguous" data-test-branch="Both reverse complements match" aria-label="Tests for Both reverse complements match">Tests</a>
            - **Neither reverse complement matches.** <span class="hdt-result gl-diagram-label" data-tone="warning">Unresolved</span> Write `align=7 not_on_ref`. Keep the alleles. See [FASTA diagnostics](#fasta-diagnostics). <a class="hdt-test-link" id="harm-fasta-mismatch" href="tests/index.md?branch=harm-fasta-mismatch" data-test-branch="Alleles do not match FASTA" aria-label="Tests for Alleles do not match FASTA">Tests</a>
            - **Both reverse complements match and lengths are equal.** No FASTA outcome is written. <a class="hdt-test-link" id="harm-fasta-rc-equal" href="tests/index.md?branch=harm-fasta-rc-equal" data-test-branch="Equal reverse-complement matches" aria-label="Tests for Equal reverse-complement matches">Tests</a>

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
    - **No.** Skip inference and the second correction pass. No status write. <a class="hdt-test-link" id="harm-af-skip" href="tests/index.md?branch=harm-af-skip" data-test-branch="Frequency stage skipped" aria-label="Tests for Frequency stage skipped">Tests</a>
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
    - **No record at the position, or no matching allele pair in either order.** No AF is assigned for the row. Continue with missing RAF if it was not already present. Lookup itself writes no `STATUS`. <a class="hdt-test-link" id="harm-af-no-match" href="tests/index.md?branch=harm-af-no-match" data-test-branch="No matching panel allele pair" aria-label="Tests for No matching panel allele pair">Tests</a>
    - **REF=NEA and ALT=EA.** Collect the direct candidate. <a class="hdt-test-link" id="harm-af-direct" href="tests/index.md?branch=harm-af-direct" data-test-branch="Direct AF candidate" aria-label="Tests for Direct AF candidate">Tests</a>
    - **REF=EA and ALT=NEA.** Collect the swapped candidate. Both order checks can succeed at the same site. <a class="hdt-test-link" id="harm-af-swapped" href="tests/index.md?branch=harm-af-swapped" data-test-branch="Swapped AF candidate" aria-label="Tests for Swapped AF candidate">Tests</a>
- **Does a lookup chunk contain duplicates for the same CHR:POS:REF:ALT?**
    - **Yes.** Keep the first row for that key in the chunk. DAF is not used at this step. Record order can change the selected AF and the inferred outcome. No duplicate status is written to the sumstats row. <a class="hdt-test-link" id="harm-af-duplicate" href="tests/index.md?branch=harm-af-duplicate" data-test-branch="Duplicate panel allele key" aria-label="Tests for Duplicate panel allele key">Tests</a>
    - **No.** Keep the candidates for their respective allele orders.
- **What reaches inference from the selected INFO tag?**
    - **Numeric scalar, including `0`.** <span class="hdt-result gl-diagram-label" data-tone="info">Continue</span> RAF is the panel frequency of EA. Use the direct record's ALT AF when available. Otherwise the swapped record's ALT AF is the NEA frequency, and RAF is `1 − AF`, as in `check_af`. The swapped AF is also kept separately for the indel comparison.
    - **Pandas-missing AF after lookup.** Eligible rows with EAF and without RAF can reach `strand=5 not_in_panel` and `panel=4 not_found`. The status does not distinguish a missing record from a missing usable frequency.
    - <strong id="af-lookup-errors">Dot INFO value, or a multi-ALT record with a comma-separated AF vector.</strong> <span class="hdt-result gl-diagram-label" data-tone="info">Continue</span> A multi-ALT record is expanded into one row per ALT, each with the AF value at its ALT's position in the vector (`Number=A`). A `.` value becomes a missing AF and follows the pandas-missing branch above.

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

<div class="hdt" markdown="1">
<p class="hdt-question"><strong>Which allele pair reached frequency inference?</strong></p>

- <strong id="non-palindromic-panel-coverage">Non-palindromic single-base pair with both alleles present and neither equal to `.`.</strong> Write `strand=1 not_applicable` whether or not there is a matching panel record. Preserve `align` and `panel`. A row can have `align=1 match` from FASTA and still have no usable RAF and `panel=0 unchecked`. [#207](https://github.com/Cloufield/gwaslab/issues/207) <a class="hdt-test-link" id="harm-af-non-pal" href="tests/index.md?branch=harm-af-non-pal" data-test-branch="Non-palindromic SNP" aria-label="Tests for Non-palindromic SNP">Tests</a>
- **Palindromic single-base pair (A/T or C/G, in either order).** Follow [Palindromic SNPs](#palindromic-snps).
- **At least one allele longer than one base, both present and neither equal to `.`.** Follow [Indel eligibility](#indel-eligibility).
- **No pair qualifies.** No inference status write.

</div>

### Palindromic SNPs {#palindromic-snps}

This branch compares EAF with RAF and `1 − RAF` after checking both study and
reference MAF. It uses that single RAF even when a separate swapped-record
ALT AF is also available. When only a swapped-order record (REF=EA, ALT=NEA)
matches, its AF is the NEA frequency and RAF is `1 − AF`. For example, with
FASTA `A`, a panel record REF=T, ALT=A, AF=`0.2` and a study EA=T, NEA=A,
EAF=`0.8`, RAF is `0.8` and the strand is forward. The smaller DAF determines orientation, with no
indel-style DAF cutoff. The v5 workflow forwards the supplied `maf_threshold`
and `ref_maf_threshold` to this check. Read the per-row `strand` and `panel`
fields to check the individual outcome. [#175](https://github.com/Cloufield/gwaslab/issues/175) ·
[#189](https://github.com/Cloufield/gwaslab/issues/189) ·
[#195](https://github.com/Cloufield/gwaslab/issues/195) ·
[#200](https://github.com/Cloufield/gwaslab/issues/200)

<div class="hdt" markdown="1">

- **Is EAF present and does its MAF exceed the study cutoff?**
    - **Yes.** <span class="hdt-result gl-diagram-label" data-tone="warning">Unresolved</span> Write `strand=4 maf_too_high` before evaluating alignment. <a class="hdt-test-link" id="harm-pal-study-maf" href="tests/index.md?branch=harm-pal-study-maf" data-test-branch="Palindrome with high study MAF" aria-label="Tests for Palindrome with high study MAF">Tests</a>
    - **No.** Check the existing alignment and strand.
        - **Alignment is other than `match` or the alignment source is `panel_af`, and strand is `unchecked` or `blocked`.** <span class="hdt-result gl-diagram-label" data-tone="warning">Unresolved</span> Write `strand=6 blocked`. <a class="hdt-test-link" id="harm-pal-blocked" href="tests/index.md?branch=harm-pal-blocked" data-test-branch="Palindrome blocked by alignment" aria-label="Tests for Palindrome blocked by alignment">Tests</a>
        - **Otherwise ineligible.** If alignment is unsuitable or strand is outside `unchecked`, `not_in_panel`, `blocked` and `af_missing`, leave the prior inference status in place. <a class="hdt-test-link" id="harm-pal-ineligible" href="tests/index.md?branch=harm-pal-ineligible" data-test-branch="Palindrome with prior strand decision" aria-label="Tests for Palindrome with prior strand decision">Tests</a>
        - **Eligible alignment and strand.** Check the frequencies.
            - **EAF is missing.** <span class="hdt-result gl-diagram-label" data-tone="warning">Unresolved</span> No inference status write. <a class="hdt-test-link" id="harm-pal-no-eaf" href="tests/index.md?branch=harm-pal-no-eaf" data-test-branch="Palindrome without EAF" aria-label="Tests for Palindrome without EAF">Tests</a>
            - **EAF exists but RAF is missing.** <span class="hdt-result gl-diagram-label" data-tone="warning">Unresolved</span> Write `strand=5 not_in_panel` and `panel=4 not_found`. A missing usable frequency can produce this result even when a panel record exists. <a class="hdt-test-link" id="harm-pal-no-raf" href="tests/index.md?branch=harm-pal-no-raf" data-test-branch="Palindrome without RAF" aria-label="Tests for Palindrome without RAF">Tests</a>
            - **RAF MAF exceeds the reference cutoff.** <span class="hdt-result gl-diagram-label" data-tone="warning">Unresolved</span> Write `strand=4 maf_too_high`. <a class="hdt-test-link" id="harm-pal-ref-maf" href="tests/index.md?branch=harm-pal-ref-maf" data-test-branch="Palindrome with high reference MAF" aria-label="Tests for Palindrome with high reference MAF">Tests</a>
            - **Both MAF checks pass, and `abs(EAF − RAF) ≤ abs(EAF − (1 − RAF))`.** Write `strand=2 forward`. This includes a tie. Keep alleles and statistics. <a class="hdt-test-link" id="harm-pal-forward" href="tests/index.md?branch=harm-pal-forward" data-test-branch="Forward palindrome" aria-label="Tests for Forward palindrome">Tests</a>
            - **Both MAF checks pass, and `abs(EAF − (1 − RAF))` is smaller.** Write `strand=3 reverse`.
                - **Flip statistics if the correction flag is clear.** <span class="hdt-result gl-diagram-label" data-tone="success">Corrected</span> Add `fixed=0x04 strand_flipped` when applying the flip. Keep the allele labels and `strand=3 reverse`. <a class="hdt-test-link" id="harm-pal-reverse" href="tests/index.md?branch=harm-pal-reverse" data-test-branch="Reverse palindrome with statistic flip" aria-label="Tests for Reverse palindrome with statistic flip">Tests</a>

</div>

### Indel eligibility {#indel-eligibility}

<div class="hdt" markdown="1">

- **Is `align=5 ambiguous` and either `strand=0 unchecked` or `panel` outside `concordant`, `discordant` and `found`?**
    - **No.** No inference status write. In particular, `rc_ambiguous` goes through this exit. <a class="hdt-test-link" id="harm-indel-ineligible" href="tests/index.md?branch=harm-indel-ineligible" data-test-branch="Indel is ineligible for AF inference" aria-label="Tests for Indel is ineligible for AF inference">Tests</a>
    - **Yes.** Check availability and MAF before choosing a comparison.
        - **EAF missing.** <span class="hdt-result gl-diagram-label" data-tone="warning">Unresolved</span> No inference status write. <a class="hdt-test-link" id="harm-indel-no-eaf" href="tests/index.md?branch=harm-indel-no-eaf" data-test-branch="Indel without EAF" aria-label="Tests for Indel without EAF">Tests</a>
        - **EAF present, neither order supplies AF and RAF is missing.** <span class="hdt-result gl-diagram-label" data-tone="warning">Unresolved</span> Write `strand=5 not_in_panel` and `panel=4 not_found`. <a class="hdt-test-link" id="harm-indel-no-raf" href="tests/index.md?branch=harm-indel-no-raf" data-test-branch="Indel without matching AF" aria-label="Tests for Indel without matching AF">Tests</a>
        - **Study MAF or annotated RAF MAF exceeds its cutoff.** <span class="hdt-result gl-diagram-label" data-tone="warning">Unresolved</span> Write `strand=4 maf_too_high`. See the [direct RAF MAF limitation](#direct-raf-maf-gate). <a class="hdt-test-link" id="harm-indel-maf" href="tests/index.md?branch=harm-indel-maf" data-test-branch="Indel with high MAF" aria-label="Tests for Indel with high MAF">Tests</a>
        - **Both MAF checks pass and only the direct record supplies AF.** Follow [Single-record indels](#single-record-indels). <a class="hdt-test-link" id="harm-indel-direct-only" href="tests/index.md?branch=harm-indel-direct-only" data-test-branch="Only direct indel AF supplied" aria-label="Tests for Only direct indel AF supplied">Tests</a>
        - **Both MAF checks pass and only the swapped record supplies AF.** Follow the [swapped-only path](#swapped-only-af). <a class="hdt-test-link" id="harm-indel-swapped-only" href="tests/index.md?branch=harm-indel-swapped-only" data-test-branch="Only swapped indel AF supplied" aria-label="Tests for Only swapped indel AF supplied">Tests</a>
        - **Both MAF checks pass and both directions supply AF.** Follow [Two-record indels](#two-record-indels). <a class="hdt-test-link" id="harm-indel-two-records" href="tests/index.md?branch=harm-indel-two-records" data-test-branch="Both indel records supplied" aria-label="Tests for Both indel records supplied">Tests</a>

</div>

### Single-record indels {#single-record-indels}

Use `D_direct = abs(EAF − RAF)` and `D_swap = abs(EAF − (1 − RAF))`. Apply these tests in order.

<div class="hdt" markdown="1">
<p class="hdt-question"><strong>Which frequency difference passes the tolerance?</strong></p>

- **`D_direct < daf_tolerance`.** Use the [current-order exit](#indel-current-order), including when both differences pass.
- **`D_direct ≥ daf_tolerance` and `D_swap < daf_tolerance`.** Use the [swapped-order exit](#indel-swapped-order).
- **Both differences are ≥ the tolerance.** Use the [unresolved exit](#indel-unresolved). A difference exactly at the tolerance fails.

</div>

### Swapped-only AF {#swapped-only-af}

<div class="hdt" markdown="1">

- **Only the swapped record supplied numeric ALT AF, and its MAF passed the gate.**
    - **Run the [two-record comparison](#two-record-indels) with no direct candidate.** The swapped record's AF is the NEA frequency. `D_swap = abs(AF_swapped − (1 − EAF))` below `daf_tolerance` selects the [swapped-order exit](#indel-swapped-order). Otherwise use the [unresolved exit](#indel-unresolved). The current order is never kept on this path.

</div>

For example, with EA=T, NEA=TG, EAF `0.875` and only the swapped record
(REF=T, ALT=TG) at ALT AF `0.875`, the panel frequency of EA is `0.125`. The
swapped DAF is `abs(0.875 − 0.125) = 0.75`, so the indel is unresolved. With
EAF `0.125` the swapped DAF is `0`, and the alleles are swapped to EA=TG,
NEA=T with EAF `0.875` and flipped statistics. RAF records `1 − AF_swapped`.

### Two-record indels {#two-record-indels}

The direct record has REF=NEA and ALT=EA. The swapped record has REF=EA and
ALT=NEA. Calculate `D_direct = abs(RAF − EAF)` and
`D_swap = abs(AF_swapped − (1 − EAF))`. With AF from both records, RAF comes
from the direct record. Each difference then uses its own record's AF.
The earlier gate checks RAF MAF before the comparison. At comparison time,
the swapped candidate is excluded if its own MAF exceeds the reference cutoff.

<div class="hdt" markdown="1">
<p class="hdt-question"><strong>Which qualifying record has the smaller difference?</strong></p>

- **Smallest remaining difference is ≥ `daf_tolerance`.** Use the [unresolved exit](#indel-unresolved).
- **Smallest remaining difference is below tolerance for the current order, or both qualifying differences tie.** Use the [current-order exit](#indel-current-order).
- **Smallest remaining difference is below tolerance for the swapped order alone.** Use the [swapped-order exit](#indel-swapped-order).

</div>

<div class="hdt" markdown="1">

- <strong id="issue-230-example">Example from issue #230.</strong> Input EA=T, NEA=TG and EAF=`0.845`. Direct ALT AF is approximately `0.862` and swapped ALT AF is `0`.
    - **Direct DAF ≈ `0.017`, swapped DAF = `0.155`.** Both are below the default tolerance. Select the [current-order exit](#indel-current-order) and retain EA=T, NEA=TG and the original statistics.
- <strong id="direct-raf-maf-gate">Direct RAF MAF exceeds the cutoff before the two-record comparison.</strong>
    - **The swapped candidate could pass on its own.** <span class="hdt-result gl-diagram-label" data-tone="warning">Known limitation</span> With EAF `0.85`, direct AF `0.50` and swapped AF `0.15`, the swapped DAF is `0`. The current workflow stops at the direct RAF MAF gate, leaving `align=5 ambiguous` and writing `strand=4 maf_too_high`. It does not write a new `panel` value.

</div>

[#230](https://github.com/Cloufield/gwaslab/issues/230)

### Indel status exits {#indel-status-exits}

<div class="hdt" markdown="1">
<p class="hdt-question"><strong>Which allele order did the panel support?</strong></p>

- <strong id="indel-current-order">Current-order exit.</strong> <span class="hdt-result gl-diagram-label" data-tone="info">Continue</span> Write `align=1 match`, `source=2 panel_af`, `strand=1 not_applicable` and `panel=1 concordant`. Keep alleles and statistics. <a class="hdt-test-link" id="harm-indel-keep" href="tests/index.md?branch=harm-indel-keep" data-test-branch="Current indel order retained" aria-label="Tests for Current indel order retained">Tests</a>
- <strong id="indel-swapped-order">Swapped-order exit.</strong> Write `align=2 flip`, `source=2 panel_af`, `strand=1 not_applicable` and `panel=1 concordant`.
    - **`allele` is insertion, deletion or indel, or is a SNP marked normalized.** <span class="hdt-result gl-diagram-label" data-tone="success">Corrected</span> Swap EA/NEA and flip statistics. Write `align=1 match` and add `fixed=0x01 swapped`. <a class="hdt-test-link" id="harm-indel-swap" href="tests/index.md?branch=harm-indel-swap" data-test-branch="Indel swaps alleles and statistics" aria-label="Tests for Indel swaps alleles and statistics">Tests</a>
    - **Other allele states.** <span class="hdt-result gl-diagram-label" data-tone="warning">Unresolved</span> Retain `align=2 flip` and the original allele order and statistics.
- <strong id="indel-unresolved">Unresolved exit.</strong> <span class="hdt-result gl-diagram-label" data-tone="warning">Unresolved</span> Write `strand=1 not_applicable` and `panel=3 found`. Keep `align=5 ambiguous`, the previous source, alleles and statistics. <a class="hdt-test-link" id="harm-indel-unresolved" href="tests/index.md?branch=harm-indel-unresolved" data-test-branch="Indel orientation unresolved" aria-label="Tests for Indel orientation unresolved">Tests</a>

</div>

The correction pass reads the row's current status, including an existing reverse-strand decision on a rerun. It applies the palindrome flip only when `align=1 match`, the source is other than `panel_af`, the strand is `reverse` or `assumed_reverse`, and `fixed` lacks `strand_flipped`. The `STRAND` annotation column and the `STATUS.strand` field are separate.

## 4. Rebuild SNPIDs and assign rsIDs {#rsid-assignment}

<div class="hdt" markdown="1">

- **Is `ref_rsid_vcf` supplied?**
    - **No.** Skip both ID steps. No status write. <a class="hdt-test-link" id="harm-rsid-skip" href="tests/index.md?branch=harm-rsid-skip" data-test-branch="rsID stage skipped" aria-label="Tests for rsID stage skipped">Tests</a>
    - **Yes, and `ref_seq` or `ref_infer` was supplied.** Run ID classification again and standardize separators before the lookup, even if a reference substep was skipped.
        - **Missing SNPID and existing rsID text has coordinate form.** Copy that text and write `snpid=1 chrpos`, unless the coordinate rebuild below replaces it.
        - **Coordinates pass `coords_ok` and row meets the `harmonised` preset.** Build `CHR:POS:NEA:EA` and write `snpid=3 built_full` when the ID is available. <a class="hdt-test-link" id="harm-snpid-full" href="tests/index.md?branch=harm-snpid-full" data-test-branch="SNPID rebuilt with alleles" aria-label="Tests for SNPID rebuilt with alleles">Tests</a>
        - **Coordinates pass `coords_ok` but row does not meet `harmonised`.** Build `CHR:POS` and write `snpid=4 built_chrpos` when the ID is available. <a class="hdt-test-link" id="harm-snpid-coordinates" href="tests/index.md?branch=harm-snpid-coordinates" data-test-branch="SNPID rebuilt with coordinates only" aria-label="Tests for SNPID rebuilt with coordinates only">Tests</a>
        - **Coordinates are ineligible.** Keep the result of ID checking or copying. No coordinate-based status write. <a class="hdt-test-link" id="harm-snpid-ineligible" href="tests/index.md?branch=harm-snpid-ineligible" data-test-branch="SNPID coordinate rebuild ineligible" aria-label="Tests for SNPID coordinate rebuild ineligible">Tests</a>
    - **Yes, without `ref_seq` or `ref_infer`.** Skip SNPID rebuild and proceed to rsID lookup.
- **Are CHR, POS, EA, NEA and STATUS present for rsID lookup?**
    - **No.** Skip lookup. No assignment status write.
    - **Yes, but row fails `coords_ok` or `alleles_ok`.** Skip assignment for this row. No assignment status write. <a class="hdt-test-link" id="harm-rsid-ineligible" href="tests/index.md?branch=harm-rsid-ineligible" data-test-branch="rsID lookup ineligible" aria-label="Tests for rsID lookup ineligible">Tests</a>
    - **Yes, and row is eligible.** Apply `overwrite` to decide whether to look it up.
        - **`empty` (default).** Look up missing IDs only. <a class="hdt-test-link" id="harm-rsid-empty" href="tests/index.md?branch=harm-rsid-empty" data-test-branch="Overwrite missing rsIDs" aria-label="Tests for Overwrite missing rsIDs">Tests</a>
        - **`invalid`.** Clear nonmissing values outside the form `rs` followed by digits, then look up missing IDs. <a class="hdt-test-link" id="harm-rsid-invalid" href="tests/index.md?branch=harm-rsid-invalid" data-test-branch="Overwrite invalid rsIDs" aria-label="Tests for Overwrite invalid rsIDs">Tests</a>
        - **`all`.** Clear existing eligible IDs and look them up again. <a class="hdt-test-link" id="harm-rsid-all" href="tests/index.md?branch=harm-rsid-all" data-test-branch="Overwrite all eligible rsIDs" aria-label="Tests for Overwrite all eligible rsIDs">Tests</a>
- **Does an eligible row still need a lookup after overwrite?**
    - **No.** Keep its ID and status. <a class="hdt-test-link" id="harm-rsid-kept" href="tests/index.md?branch=harm-rsid-kept" data-test-branch="Existing rsID kept" aria-label="Tests for Existing rsID kept">Tests</a>
    - **Yes, and reference lookup by position and allele pair returns an ID.** Write `rsid=2 assigned`. <a class="hdt-test-link" id="harm-rsid-assigned" href="tests/index.md?branch=harm-rsid-assigned" data-test-branch="Reference rsID assigned" aria-label="Tests for Reference rsID assigned">Tests</a>
    - **Yes, and the ID is still missing after lookup.** <span class="hdt-result gl-diagram-label" data-tone="warning">Unresolved</span> Write `rsid=3 missing`. See [rsID reference diagnostics](#rsid-reference-diagnostics). <a class="hdt-test-link" id="harm-rsid-missing" href="tests/index.md?branch=harm-rsid-missing" data-test-branch="No matching reference rsID" aria-label="Tests for No matching reference rsID">Tests</a>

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
| [#180](https://github.com/Cloufield/gwaslab/issues/180), [#193](https://github.com/Cloufield/gwaslab/issues/193), [#197](https://github.com/Cloufield/gwaslab/issues/197) · AF zero, panel versions and multiallelic preparation | [Candidate lookup](#vcf-candidate-lookup), [multi-ALT AF values](#af-lookup-errors) and [panel preparation](#reference-panel-history) |
| [#175](https://github.com/Cloufield/gwaslab/issues/175), [#189](https://github.com/Cloufield/gwaslab/issues/189), [#195](https://github.com/Cloufield/gwaslab/issues/195), [#200](https://github.com/Cloufield/gwaslab/issues/200) · Palindrome comparison, MAF cutoffs and missing information | [Palindromic SNPs](#palindromic-snps) |
| [#207](https://github.com/Cloufield/gwaslab/issues/207) · FASTA match without panel coverage | [Non-palindromic SNP exit](#non-palindromic-panel-coverage) |
| [#208](https://github.com/Cloufield/gwaslab/issues/208), [#212](https://github.com/Cloufield/gwaslab/issues/212) · Reference build and chrX matching | [FASTA diagnostics](#fasta-diagnostics) |
| [#209](https://github.com/Cloufield/gwaslab/issues/209) · Confidence interval reversal | [Statistic flips](#statistic-flips) |
| [#192](https://github.com/Cloufield/gwaslab/issues/192), [#225](https://github.com/Cloufield/gwaslab/issues/225), [#231](https://github.com/Cloufield/gwaslab/issues/231) · Mixed dbSNP releases, historical rsID permutation and low assignment rates | [File inputs](#reference-file-inputs) and [rsID diagnostics](#rsid-reference-diagnostics) |
| [#228](https://github.com/Cloufield/gwaslab/issues/228) · Historical sweep-mode strand flip, MAF options, index coverage and TSV-to-VCF overwrite | [Palindromic SNPs](#palindromic-snps) and [rsID diagnostics](#rsid-reference-diagnostics) |
