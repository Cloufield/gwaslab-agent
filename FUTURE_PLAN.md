# GWASLab future improvements

Ideas recorded for after v5 lands. Not scheduled; each item lists the problem, the proposed
approach and what has to be true before starting. Add new items as new sections.

| # | Item | Status | Recorded |
|---|---|---|---|
| 1 | [Rust kernels for harmonize](#1-rust-kernels-for-harmonize) | idea | 2026-11-17 |
| 2 | [polars reader for `load`](#2-polars-reader-for-load) | deferred | 2026-11-17 |
| 3 | [QTL, gene-based, rare-variant and single-cell data](#3-qtl-gene-based-rare-variant-and-single-cell-data) | idea | 2026-11-17 |
| 4 | [SumstatsMulti as a keyed study collection](#4-sumstatsmulti-as-a-keyed-study-collection) | idea | 2026-11-17 |
| 5 | [PRS-CS: parallel LD blocks and float32](#5-prs-cs-parallel-ld-blocks-and-float32) | idea | 2026-11-20 |

## 1. Rust kernels for harmonize

**Decision: no full rewrite in Rust.** About 95k lines of Python, most of the heavy numeric
work already runs in numpy/pandas/polars/pyarrow (C/C++/Rust underneath), and `viz/`
(~26k lines, matplotlib/seaborn) has no Rust equivalent and would gain nothing. Users work
from Python/Jupyter and the extension layer depends on Python.

**Where Rust would pay off** — code that is bound by the Python interpreter, not by numpy:

- `harmonize/harmonize.py` `_check_ref`: per-variant allele comparison against FASTA.
- Strand / AF inference that iterates VCF records through pysam in Python
  (`_record_alt_af`, `harmonize/strand_cache.py` `CacheBuilder`).
- Possibly the status-code bit operations in `_fast_check_status` / `check_status`.
- Already partly optimized, lower priority: rsID assignment (bcftools + parquet lookup),
  strand cache (h5py + multiprocessing).

Expected gain on the per-record paths: roughly 10–100x. Vectorized column operations: ~1–3x,
not worth it.

**Approach — optional separate package with Python fallback:**

- New Rust crate built with PyO3 + maturin, published as its own wheel (e.g. `gwaslab-rs`).
  gwaslab stays a pure setuptools package; its `pyproject.toml` does not change.
- gwaslab does `try: from gwaslab_rs import ... except ImportError:` and falls back to the
  existing Python implementation.
- Interface is column-wise: pass whole arrays (chr, pos, ea, nea as numpy/Arrow) plus the
  reference path in one call; Rust reads FASTA/VCF (`noodles` or `rust-htslib`), matches by
  sorted position, optionally multithreaded; returns status-code and flip arrays. Never call
  Rust once per row.
- Tests run both paths on the same data and require identical status codes, digit by digit.

**Before starting:**

1. v5 refactor finished (do not change language and architecture at the same time).
2. Profile a typical pipeline (load → basic_check → harmonize → plot) on ~10M variants and
   confirm which functions dominate. If the time is in bcftools or disk IO, Rust will not help.
3. Try the cheap fixes first: vectorize `apply(axis=1)` / `iterrows` loops (41 / 73 sites
   repo-wide when recorded) or move them to polars. Only what is still slow goes to Rust.
4. Someone available to maintain a small (~hundreds to ~2k lines) Rust crate and its wheel
   builds for macOS / Linux / Windows.

## 2. polars reader for `load`

**Status:** deferred by the user (2026-11-17), after v5. Candidate code is kept in
`benchmarks/load_candidate/`; measurements and the failed gate are in V5_PLAN.md step 8
(`io/sumstats/load` row).

**Why:** plain-text loading is 3.7–4.5× faster with `pl.read_csv` (column projection,
multithreaded parsing); it passed 41 equality cases against `pd.read_table`.

**What blocks it today:**

1. gzip at 10M rows is only 1.9× (single-threaded decompression dominates) — consider
   parallel/bgzip-aware decompression or reading bgzipped input block-wise.
2. Peak memory 2.5–3.0× the loaded frame (polars frame and the pandas columns coexist),
   above the 1.5× rule; needs the rule restated relative to pandas (which is 2.0–2.8×) or
   a column-by-column handoff that frees polars buffers as it goes.
3. Floats are parsed exactly by polars, while pandas' default parser differs by up to
   ~1e-12 relative; accept "round_trip" precision as the new reference output.

**Before starting:** decide on (2) and (3); then port the candidate behind the existing
fallback to `pd.read_table`, keep the load log identical, and rerun the step 8 benchmark.


## 3. QTL, gene-based, rare-variant and single-cell data

**Problem.** `Sumstats` assumes one row = one variant and one file = one trait. QTL, rare-variant
gene tests, gene-based tests and single-cell results all break that assumption in the same way:
they have an *analysis unit* plus *grouping keys*, so the same unit appears on several rows.

| Data | Unit | Grouping keys (same unit, several rows) |
|---|---|---|
| GWAS | variant | — |
| QTL / sc-eQTL | variant | gene / molecular trait, tissue / cell type |
| Rare-variant single-variant (SAIGE, REGENIE) | variant | trait |
| Rare-variant burden / SKAT | gene × mask | test (BURDEN/SKAT/SKAT-O/ACAT-V), max MAF, mask |
| Common-variant gene-based (MAGMA, …) | gene / gene set | method |
| Single-cell downstream (scDRS, LDSC-SEG) | cell / cell type | gene-set source |

Solve it once in the data model instead of special-casing each data type.

**Current support (when recorded):**

- Formats: five tensorQTL formats (`phenotype_id` → `TRAIT`), `regenie_gene`, `saige`
  (single-variant only). Reserved headers include `GENENAME`, `GENEID`, `CIS/TRANS`, `TRAIT`,
  `TEST`, `PIP`, `CREDIBLE_SET_INDEX`.
- QTL: `ops.check_cis`, `viz.plot_gwheatmap`; R wrappers for coloc (SuSiE), hyprcoloc, SuSiE,
  MESuSiE, TwoSampleMR; ABF and multisusie in Python.
- Gene-based: MAGMA wrapper only (`analysis/magma.py`); output is not read back into a
  GWASLab object.
- Single-cell: `run_scdrs` (h5ad + MAGMA gene sets) and LDSC-SEG (`.ldcts`).

**Known defects caused by the one-row-per-variant assumption:**

1. `qc/fix_sumstats.py` `remove_dup` dedups by SNPID / rsID / CHR-POS-EA-NEA, ignoring `TRAIT`.
   A tensorQTL nominal file with many genes loses every row except the best-P gene per variant.
2. `regenie_gene` rows have `ID` = `GENE.mask.maf` and `ALLELE1` = mask name, not alleles:
   allele checks and harmonization mark them invalid, and dedup collapses the BURDEN / SKAT /
   ACAT rows of the same gene × mask.
3. `SumstatsMulti` merges studies wide (one column block per study) — fine for tens of GWAS,
   not for 10k+ genes or proteins.
4. Lead finding, clumping and cis filtering are not grouped per molecular trait.

**Proposed design (layers):**

1. *Data model (foundation).*
   - `Sumstats` gets optional grouping keys declared in the schema (`TRAIT`, `GENEID`,
     `TISSUE`, `CELL_TYPE`, …). Dedup, lead extraction, clumping and cis filtering run per
     group when keys are present; STATUS still applies per variant; step records note the keys.
   - New feature-level table (working name `FeatureSumstats`) for gene / region / mask / gene
     set units. Required: `FEATURE_ID`, `FEATURE_TYPE`, `CHR`/`START`/`END`, P or MLOG10P.
     Optional: `TEST`, `MASK`, `MAX_MAF`, `N_VAR`, `MAC`, `BETA`/`SE`. Own QC (coordinates,
     P range, test/mask completeness); no allele/STATUS machinery.
   - Link table (mask → variants, gene → variant set) so feature results can go back to
     variants for conditioning and regional plots.
   - Storage: long format, parquet partitioned by CHR and trait/gene, lazy polars scans; extend
     GSF to hold several tables in one file.
2. *IO.* SAIGE-GENE region output, `regenie_gene` read as features, MAGMA `genes.out`, fastBAT,
   Genebass-style portals; QTL: eQTL Catalogue, GTEx v8–v10, SMR BESD, QTLtools, major pQTL
   releases (Olink, SomaScan). Metadata: data type (common / rare / QTL / gene), mask
   definitions, annotation source and version, tissue / cell type, platform.
3. *Analysis.*
   - Variant → gene: ACAT-gene and fastBAT/VEGAS-style tests in GWASLab; MAGMA stays external.
   - Summary-statistic burden and rare-variant meta-analysis (REMETA / RAREMETAL style; needs
     LD or covariance reference).
   - Combine tests and masks per gene with ACAT / Cauchy.
   - Common + rare integration: rare-variant genes inside GWAS loci, conditioning on common
     signals, effect-direction concordance (allelic series).
   - QTL: batch coloc / SuSiE-coloc of one GWAS against all cis genes, SMR/HEIDI, TWAS
     (FUSION / S-PrediXcan), per-gene conditional / independent signals.
   - Variant-to-gene evidence table (locus × gene × evidence type × tissue/cell type × metric):
     coloc, SMR, TWAS, nearest gene, coding variants, rare burden, scDRS / LDSC-SEG. This is
     where all the data types meet; rule-based scoring or export to L2G-style tools.
4. *Reference.* Gene annotation (GENCODE, TSS, cis windows, canonical transcripts), variant
   consequence (VEP / LOFTEE / AlphaMissense), gene sets (MSigDB / GO), probe / UniProt → gene
   maps, cis-QTL panels — in the existing reference/download system, versions in provenance.
5. *Visualization.* Gene-level Manhattan and QQ faceted by `TEST`/`MASK`; test × mask heatmap;
   regional plot with rare-variant masks and gene models overlaid on common signals; evidence
   heatmap (locus × evidence type); multi-tissue / cell-type forest plots.

Single-cell scope: statistics only, not expression matrices (leave those to scanpy). sc-eQTL is
QTL with a `CELL_TYPE` key; interaction / dynamic eQTL results get cross-cell-type effect
comparison; scDRS, LDSC-SEG and MAGMA gene-property results feed the evidence table.

**Suggested order:**

1. Grouping keys + grouped QC (fixes defects 1, 2 and 4; smallest change, biggest payoff).
2. `FeatureSumstats` + gene-level IO and plots (SAIGE-GENE, REGENIE gene, MAGMA).
3. Evidence table + batch coloc / SMR (QTL meets GWAS).
4. In-house ACAT, summary-statistic burden, common/rare integration.
5. Single-cell: sc-eQTL via the `CELL_TYPE` key; scDRS / LDSC-SEG into the evidence table.

**Before starting:** v5 finished, in particular the polars accelerators (step 8) and GSF;
decide whether grouping keys live on `Sumstats` or on a subclass, and whether
`FeatureSumstats` shares the op registry and step records with `Sumstats`.
See §4: the preferred answer is that grouping keys live on `SumstatsMulti` (one study per
key value), so `Sumstats` stays single-study; only the per-row dedup fix is needed on
`Sumstats` for files loaded before splitting.

## 4. SumstatsMulti as a keyed study collection

**Current design (when recorded).** `ops/merge.py` `merge_studies` joins N studies (polars) into
one wide table: shared SNPID/rsID/CHR/POS/EA/NEA, every other column suffixed `_1…_N`.
`.studies` keeps the component `Sumstats` in memory as well, so the data is held about twice.
Ops are either pairwise (`n_inputs=2`: clump, coloc, MR, CC-GWAS, MESuSiE, Miami, AF/effect
comparison — `UsageError` when N != 2) or N-way (meta-analysis, hyprcoloc, MTAG, multisusie,
stacked plots). Studies are identified only by name and position; there is no study metadata
table. Adding a study means re-merging everything; `to_long` only exports from the wide table.

**Problem.** Fine for a few to tens of GWAS. With many studies (QTL datasets, tissues, cell
types, masks, PheWAS scale) the wide table's column count and memory grow with N, pairwise ops
cannot run one-vs-many or all pairs, and studies cannot be selected by what they are.

**Proposed design:**

1. *Star schema; wide is a view.*
   - Variant index: `VID, CHR, POS, EA, NEA`; alleles aligned once when a study is added.
   - Long value table: `VID, STUDY_ID, BETA, SE, P, EAF, N, …`, parquet partitioned by CHR
     and study, scanned lazily with polars.
   - Study metadata table: `STUDY_ID, name, trait, ancestry, N, build, data_type, tissue,
     cell_type, test, mask, source, QC summary, …`.
   - `ms.wide(cols=["BETA", "SE"], studies=…)` materializes on demand. `.data` stays for
     compatibility: cached wide table when N is small, warning when large. `.studies` becomes
     lazy slices of the long table instead of resident copies.
2. *Select and group by metadata.* `ms.select(trait="LDL", ancestry="EAS")`,
   `ms.select(tissue=["Liver", "Blood"])` return views without copying; `ms.groupby("trait")`
   for per-group meta-analysis or plots.
3. *Pairwise ops generalized.* `pairs=` on every pairwise op: `"all"`, one-vs-many
   (`("GWAS", "*")`, e.g. one GWAS against every gene for coloc), or an explicit list. Results
   are concatenated with `STUDY_A`/`STUDY_B`. Enables batch coloc, many-exposure MR, rg
   matrices. `_require_n(2)` remains only for the bare call without `pairs`.
4. *Per-study ops.* `ms.apply("basic_check", …, n_jobs=8)` runs a single-study op (QC,
   harmonize, get_lead, check_cis) on every study, in parallel, with step records per study and
   results written back to the long table — load → QC → merge in one pipeline.
5. *Incremental.* `add_study` / `drop_study` align only the new study to the variant index;
   the index is append-only and versioned for provenance.
6. *Cross-study QC (none today).* AF consistency (strand / reference-allele problems, ancestry
   mismatch), effect-direction concordance, heterogeneity (I², Q), sample-overlap estimate
   (LDSC intercept or null-Z correlation) stored in metadata and used by meta-analysis, MR and
   MTAG; per-study build / N / λGC summary table.
7. *Unify with §3.* A tensorQTL file grouped by `TRAIT` is itself a multi:
   `SumstatsMulti.from_long(df, keys=["TRAIT"])`, one study per gene, tissue / cell type in the
   metadata table. Grouping keys then live on the collection rather than on `Sumstats`
   (`Sumstats` = one study; Multi = studies organized by metadata dimensions). A
   `FeatureSumstats` collection (gene / mask level) reuses the same metadata, `select` and
   `pairs` machinery.
8. *Visualization.* Study × lead heatmap, rg / coloc matrix heatmap, PheWAS-style plot for one
   variant across studies, upset across studies; `plot_stacked` / `plot_effect_multi` facet and
   order by metadata columns.
9. *Scale tiers.* N ≤ ~50: in-memory pandas, wide table cached (today's behaviour).
   N from 50 to ~100k: lazy partitioned parquet, wide only for the selected subset.

**Suggested order:**

1. Study metadata table + long table as primary storage + on-demand wide (`.data` compatible).
2. `select` / `groupby` + `pairs=` + `apply` (batch coloc and MR become possible).
3. Cross-study QC (sample overlap, AF consistency).
4. Lazy parquet storage + incremental add/drop.
5. `from_long` for QTL; fold the §3 grouping-key design into the collection.

**Before starting:** v5 finished (step 7 one multi-study class, step 8 polars, GSF); decide the
multi-GSF layout for three tables (variant index, values, study metadata) and how step records
are stored per study versus per collection.

## 5. PRS-CS: parallel LD blocks and float32

**Problem.** After the numpy rewrite (`algorithm/prs/prscs`), each Gibbs iteration is one
Cholesky factorisation and two triangular solves per LD block, run one block after another.
With large blocks (UK Biobank, 1000 Genomes EUR) these dominate; a rewrite in Rust would
call the same LAPACK and gain little (estimated 1.5–2×, mostly per-block Python overhead).

**Approach.**

1. *Blocks in parallel.* Given psi and sigma, the block updates of one iteration are
   independent. scipy's LAPACK releases the GIL, so a thread pool over blocks runs them on
   all cores; draw each block's noise from one array drawn before the pool, so results do
   not depend on the thread count. About 20 lines; combine with `threads` (chromosomes) so
   processes × threads does not exceed the cores.
2. *float32 option.* `spotrf`/`strtrs` for the block update, about 2× on large blocks;
   off by default, as the posterior changes slightly. Check the agreement with
   `examples/guides/prs_vs_prscs.py`.

**Before starting:** a genome-wide timing of the current sampler (1000 Genomes EAS, all
chromosomes, `threads=8`) as the baseline.

