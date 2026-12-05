---
title: Palindromic SNPs
kind: procedure
definition: Decide the strand of an A/T or C/G SNP by comparing the study EAF with the reference frequency of the same allele.
interpretation: The comparison is informative only when both minor allele frequencies are clearly below 0.5. Above the cutoff the strand stays unresolved.
implementation:
  - gwaslab_agent.harmonize.infer_af._infer_strand
  - gwaslab_agent.algorithm.allele.palindrome.is_palindromic_alleles
ops: [harmonize.harmonize, harmonize.infer_strand]
---

**Definition** A SNP is palindromic when its two alleles are complements of
each other: A/T or C/G, in either order. The reverse complement of the pair is
the same pair, so the allele letters cannot show whether a study reported the
forward or the reverse strand. A reference genome check cannot settle it
either: both orientations put an allele on the reference base. Allele
frequency can. On the reverse strand the effect allele's letter names the
other allele, so its reported frequency is the frequency of the other allele.

## Rule

Let EAF be the study frequency of the effect allele and RAF the reference
panel frequency of the same allele label. When the matched panel record lists
the alleles in the opposite order (REF = EA), RAF is $1-\mathrm{AF}$ of that
record. With the minor allele frequency
$\mathrm{MAF}(f)=\min(f,1-f)$:

1. The SNP must already match the reference genome (`align` `match` from the
   FASTA check, not from panel frequencies).
2. Both $\mathrm{MAF}(\mathrm{EAF})\le$ `maf_threshold` and
   $\mathrm{MAF}(\mathrm{RAF})\le$ `ref_maf_threshold`. Both default to 0.40
   and are compared with a $10^{-6}$ allowance, so 0.40 itself passes.
3. If $|\mathrm{EAF}-\mathrm{RAF}|\le|\mathrm{EAF}-(1-\mathrm{RAF})|$ the
   strand is forward, and alleles and statistics are kept. A tie counts as
   forward.
4. Otherwise the strand is reverse. GWASLab keeps the allele labels and flips
   the allele-dependent statistics: BETA and Z change sign, OR and its
   interval are inverted, and EAF becomes $1-\mathrm{EAF}$.

A row that fails a step keeps its alleles and statistics and records why
(`maf_too_high`, `not_in_panel` or `blocked`). The
[harmonization decision tree](../HarmonizationDecisionTree.md#palindromic-snps)
lists the STATUS value written in each case.

<!-- implementation -->

## Choosing the cutoff

The two candidate frequencies, $\mathrm{RAF}$ and $1-\mathrm{RAF}$, approach
each other as the minor allele frequency approaches 0.5. A small difference
in allele frequency between the study and reference populations, or
sampling error, can then put EAF closer to the wrong candidate. The cutoff
excludes SNPs where this is likely. Hartwig et al. (2016) require the minor
allele frequency to be substantially below 50% and give no fixed value. The
0.40 default is GWASLab's choice. Use a lower cutoff when the study and
reference populations differ, and prefer a reference panel from the study's
ancestry.

## Worked example

The study reports EA = T, NEA = A and EAF = 0.8 at a site whose reference
base is A. The panel record is REF = A, ALT = T with AF = 0.2, so RAF, the
panel frequency of T, is 0.2. Both minor allele frequencies are 0.2, below
0.40. The forward distance is $|0.8-0.2|=0.6$ and the reverse distance is
$|0.8-(1-0.2)|=0$, so the strand is reverse. GWASLab keeps T/A, negates BETA
and Z, inverts OR and sets EAF to 0.2.

With EAF = 0.45 the study MAF exceeds 0.40 and the strand is not inferred,
whatever the panel says.

## Indels with an ambiguous orientation

An insertion or deletion whose orientation the reference genome cannot settle
uses the same frequency comparison with an absolute tolerance instead of the
closer candidate. With both minor allele frequencies within their cutoffs,
the indel is forward if $|\mathrm{EAF}-\mathrm{RAF}|<0.20$ and otherwise
reverse if $|\mathrm{EAF}-(1-\mathrm{RAF})|<0.20$. If neither holds it stays
unresolved. `daf_tolerance` sets 0.20. See
[indel eligibility](../HarmonizationDecisionTree.md#indel-eligibility) for
the cases with two panel records.

## Related operations

<!-- entry-points -->

## References

- [Hartwig FP, Davies NM, Hemani G, Davey Smith G (2016)](https://pubmed.ncbi.nlm.nih.gov/28338968/). Two-sample Mendelian randomization: avoiding the downsides of a powerful, widely applicable but potentially fallible technique. International Journal of Epidemiology, 45(6), 1717–1726.
