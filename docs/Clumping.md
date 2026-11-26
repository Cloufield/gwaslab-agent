# LD clumping

`Sumstats.clump()` selects index variants by association significance and linkage disequilibrium with a reference panel. `SumstatsMulti.clump_multi()` selects instruments using the first study's association statistics.

See [LD clumping calculations](calculations/ld-clumping.md) for the selection and reporting rules.

## Run with the built-in backend

```python
leads = study.clump(
    bfile="reference/EUR",
    backend="native",
    clump_p1=5e-8,
    clump_p2=1e-5,
    clump_r2=0.1,
    clump_kb=250,
    threads=4,
    out="leads.tsv",
)
report = study.clumps["clumps_raw"]
```

```sh
gwaslab-agent loci clump --in study.gsf --bfile reference/EUR --backend native \
  --clump-p1 5e-8 --clump-p2 1e-5 --clump-r2 0.1 --threads 4 --out leads.tsv
```

Provide one of `bfile`, `pfile` or `vcf`. A path containing `@` resolves a separate file for each chromosome. `vcf="auto"` selects the panel using the study's ancestry and build.

The built-in backend reads biallelic autosomal variants directly. Packed BED reads are included with GWASLab. PGEN uses `gwaslab-agent[plink]` and decodes dosage only when the file may contain dosage tracks. Unphased PGEN with only hardcalls uses the same compact layout as BED. VCF uses `gwaslab-agent[ref]` and retains GT phase, matching PLINK 2's default VCF-to-PGEN import. Both backends use the reference founders for LD. The default `backend="plink2"` uses the PLINK 2 executable and supports a wider range of inputs, including sex chromosomes. [PLINK 2 VCF import](https://www.cog-genomics.org/plink/2.0/input)

`clump_p1` controls eligibility to be an index variant. `clump_p2` controls which members appear in `SP2`. `TOTAL` and the P-value bins also count assigned members above `clump_p2`. Use `scaled=True` to read `MLOG10P` directly. The clump table uses GWASLab SNP IDs for index variants and reference IDs in `SP2`. [PLINK 2 clumping rules](https://www.cog-genomics.org/plink/2.0/postproc)

`threads` controls parallel LD work. The built-in backend uses `memory` as its genotype workspace budget in MiB and can use temporary memory-mapped storage for larger panels. Summary statistics, reference metadata and the returned report also use process memory.

Pass the table returned by `Sumstats.clump()` as `weights` to `calculate_prs()`, or pass the table returned by `SumstatsMulti.clump_multi()` as `instruments` to `run_two_sample_mr()`. Enable `require_outcome=True` for pairwise clumping to restrict candidates to rows with finite outcome effects and finite positive outcome standard errors. [PRS workflow](guides/analysis/prs.md#score-target-genotypes-with-plink-2) · [MR workflow](guides/analysis/mendelian-randomization.md#quick-start)

## Initial PRS tutorial benchmark

The installed macOS arm64 wheel ran both backends five times in alternating order on the same machine. Each call used four threads, 499,617 summary-statistic rows, 489,805 reference variants and 483 founders. The run used `clump_p1=1`, `clump_p2=0.01`, `clump_r2=0.1` and `clump_kb=250`. The timer started with summary statistics already loaded.

| Median measurement | Built-in | PLINK 2 |
|---|---:|---:|
| Full `Sumstats.clump()` call | 1.07 s | 4.24 s |
| Peak RSS of the GWASLab process | 774 MiB | 600 MiB |
| Peak RSS of the largest child process | 0 MiB | 80 MiB |

The built-in call spent 0.38 s on reference loading and matching, 0.45 s on genotype decoding and packing, 0.08 s on LD selection and 0.06 s on report assembly, reported as separate medians. Both backends produced the same 193,758 index variants and all 11 clump report columns agreed to PLINK 2's display precision. [PRS tutorial data and settings](guides/analysis/prs.md#clumping-performance-on-the-tutorial-data)

The plots compare member counts from the built-in backend and PLINK 2
`v2.0.0-b.1.4 M1` on the same QC'd height tutorial data. Marker area grows
logarithmically with the number of clumps at each coordinate. Both runs
returned the same lead variants and the same `SP2` member lists for every
lead. [Height tutorial inputs and QC](guides/analysis/prs.md#compare-clumping-and-thresholding-with-plink-19)

![Paired PLINK 2 and GWASLab member counts for 193,758 clumps. Total and all five P-value bins agree exactly.](images/guides/clumping/plink2-agreement.png)

From a source checkout with `gwaslab-agent[viz]`, the compiled clumping extension
and PLINK 2 available, pass the QC'd base table and target BED prefix.

```bash
python scripts/plot_port_agreement.py clumping \
  --base /path/to/base.qc.tsv.gz --bfile /path/to/EUR.QC
```

## Shared reader benchmark

The native backend was rerun before and after the shared read optimization on the same machine and data, with three alternating runs per build. The PGEN panel was converted from the same BED and contained unphased hardcalls. Times are medians in seconds.

| Reference | Decode and pack before | Decode and pack after | Full call before | Full call after |
|---|---:|---:|---:|---:|
| BED | 0.452 | 0.031 | 1.112 | 0.676 |
| Hardcall PGEN | 2.561 | 0.213 | 3.559 | 1.059 |

Both formats produced identical reports before and after the change, covering all 193,758 lead variants and all 11 report columns. The installed wheel also ran native BED clumping in an environment with neither `pgenlib` nor PLINK 2 installed.
