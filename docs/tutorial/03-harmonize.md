---
title: "3. Harmonize"
summary: Confirm the genome build, fill in rsIDs, align the alleles to the reference genome and compare allele frequencies with a reference panel.
---

# 3. Harmonize

Two studies can report the same variant with the alleles in a different order, on the
other strand, or under different IDs. Before you compare, meta-analyse or look up
variants, every study has to be expressed against the same reference: the same genome
build, NEA equal to the reference base, EA the other allele. That is harmonization.

The references used here cover chromosome 7 only
([Data](index.md#0-data)), so the other chromosomes are left as they are.

## Confirm the genome build

We passed `build="19"` when loading. `infer_build` checks it against the HapMap3 variants,
whose positions are known in both builds:

```python
--8<-- "examples/tutorial/ch03_harmonize.py:build"
```

```text
 -Matching variants for hg19: num_hg19 = 1092430
 -Matching variants for hg38: num_hg38 = 10807
 -More variants match hg19 than hg38: genome build set to hg19.
```

99 % of the variants sit at their GRCh37 position. A few match GRCh38 by chance.
If the counts were close, the file would mix builds, or most of its variants would not be
HapMap3 variants. In that case give the build yourself. To convert between builds, see
[liftover](../LiftOver.md).

## Fill in rsIDs

After the QC of chapter 2, 9,816 variants have no rsID. `assign_rsid` looks them up by
chromosome, position and alleles in a table or a dbSNP VCF:

```python
--8<-- "examples/tutorial/ch03_harmonize.py:rsid"
```

```text
 -Filled 7260 rsIDs...
 -rsID count: 1092430 → 1099690 / 1102246...
```

The table holds HapMap3 variants only, so the rest of the chr7 variants stay without an
rsID. With a full dbSNP VCF the same call fills almost all of them
([rsIDs and positions](../AssignrsID.md)). By default only empty rsIDs are filled.
Existing ones are kept.

## Align to the reference genome

```python
--8<-- "examples/tutorial/ch03_harmonize.py:harmonize"
```

`harmonize` runs three steps (`basic_check=False` because chapter 2 already did that).

**1. Compare the alleles with the reference base at each position.**

```text
 -Variants allele on given reference sequence :  34784
 -Variants flipped :  32527
  -Raw Matching rate :  98.99%
 -Both allele on genome + unable to distinguish :  690
 -Variants not on given reference sequence :  0
```

For 34,784 chr7 variants NEA already is the reference base. For 32,527 it is EA: the
study counted the other allele. None needed the reverse complement, so the study reports
the forward strand. For 690 indels both alleles fit the genome sequence, so the reference
alone cannot tell which allele is which. No variant fits neither allele. A low matching
rate here usually means a wrong build or wrong allele columns.

**2. Flip the statistics of swapped variants.**

```text
 -Flipping 32,527 variants...
 -Swapping column: EA <=> NEA...
 -Flipping column: EAF = 1 - EAF...
 -Flipping column: BETA = - BETA...
```

The data stay the same, only expressed for the other allele. Afterwards every chr7
variant has NEA = reference base.

**3. Use allele frequencies for what the sequence cannot decide.** The 1000 Genomes EAS
VCF resolves palindromic SNPs (A/T, C/G, where the other strand gives the same pair) and
the ambiguous indels by comparing EAF with the panel frequency. This only works where the
VCF has data, the 2-Mb window on chr7.

The STATUS codes record the outcome of each variant. Grouped by alignment:

```python
--8<-- "examples/tutorial/ch03_harmonize.py:align"
```

```text
align
match          67931
ambiguous         70
no_ref       1034245
```

- `match`: NEA is the reference base, 32,799 of them after a swap (`fixed = swapped`).
  The panel frequencies resolved 620 of the 690 ambiguous indels.
- `ambiguous`: 70 indels still undecided. For 68 the frequency is too close to 0.5 to
  tell the alleles apart (`strand = maf_too_high`), and 2 are not in the panel.
  Palindromic SNPs have the same limit: 1,013 were confirmed on the forward strand, and 98
  were too common to decide.
- `no_ref`: variants on chromosomes the FASTA does not cover. They are kept as they are.

To keep only the aligned variants for a downstream tool, filter on STATUS:
`s.filter_value(expr="status_align = 'match'")`.

## Compare allele frequencies

If the alleles are aligned and the populations are similar, the study's EAF should follow
the reference panel's frequency of the same allele. `check_af` adds `DAF`, the difference
of the two, and `plot_daf` plots it:

```python
--8<-- "examples/tutorial/ch03_harmonize.py:af"
```

![EAF against reference allele frequency](../images/tutorial/daf.png){ width="560" }

How to read it:

- **Left:** each point is a variant in the VCF window, EAF against the 1000 Genomes EAS
  frequency. They follow the diagonal closely (R² = 0.988). All lie inside the dotted
  ±0.16 lines. Points along the anti-diagonal (EAF ≈ 1 − reference AF) would mean alleles
  that were not aligned, or palindromic SNPs on the wrong strand.
- **Right:** the frequency distributions of study and panel. They match, which says the
  panel suits this study (both East Asian). A European panel would show a wider cloud and
  more variants beyond the lines. That is a population difference, not an error.

The mean DAF is −0.004 and the largest |DAF| 0.13 (`s.data["DAF"].describe()`).

## Save

```python
--8<-- "examples/tutorial/ch03_harmonize.py:save"
```

`t2d_hm.gsf` keeps the new columns (`AF` of the panel, `DAF`) and the updated STATUS.

## Next

[4. Genome-wide view](04-genome-wide.md): Manhattan and QQ plots.

See also: [Harmonization](../Harmonization.md) · [Infer genome build](../InferBuild.md) ·
[Allele frequency](../calculations/allele-frequency.md) · [Status codes](../StatusCode.md)

!!! note "External tool"
    Reading the VCF needs [bcftools](https://samtools.github.io/bcftools/) on `PATH`
    (`conda install -c bioconda bcftools`).
