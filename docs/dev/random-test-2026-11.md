# Overnight random test, November 2026

An unattended stress test of GWASLab v5 on real GWAS Catalog files, run on 27 November 2026. It
records what was run, how results were checked, and the issues it found. Every issue except
the slow and cosmetic items (I-15) and chrX-only build inference (part of I-10) was fixed in the
commits below, merged in `f046073f`.

| Commit | Fixes |
|---|---|
| `ccf49359` | Op column contracts and table schema: I-4, I-7, I-8, I-9, I-12, I-14 |
| `91f81365` | `fmt="auto"` loading and Catalog downloads: I-1, I-5, I-10 (build from `-meta.yaml`) |
| `dfa8c7d3` | Export precision and GWAS-SSF rsIDs: I-2, I-6 |
| `7951ad30` | `fill_data` sources, P = 0, SNPR2 ≥ 1: I-3, I-11, I-13 |

The sections below describe the code as tested (commit `93c76781`). **Proposed fix** is what the
run suggested; the **Resolution** column in [Issues](#issues) says what was changed.

## Summary

Overnight, 10 rounds ran without supervision on 19 randomly drawn GWAS Catalog studies, 0.1–2.6 M variants each, for 445 ops in total. **361 ran OK (passing the independent check where one exists), and 14 confirmed issues were found.** No result that passed a check was numerically wrong: leads, λGC, CLI parity, liftover, harmonization and the IVW arithmetic all agreed. The problems are in loading, export, error paths and edge cases.

**Most important:**

1. **Loading real files (I-1, I-5).** On a plain TSV, `fmt="auto"` picked the wrong separator, silently dropped P and POS, and labelled OR CIs as BETA CIs. `download_sumstats(harmonised=False)` failed on 3 of 7 submitted-file studies because it ignores `.csv` originals, then claimed no file exists.
2. **Export precision (I-2).** Text formats write BETA, SE and OR with 4 decimals, so 0.00015 is written as 0.0001. A plink2 round trip changed BETA in 1,101 rows.
3. **Empty results (I-4).** When `basic_check` removes every row, it also drops STATUS and P, and later errors point at the wrong cause.
4. **Inconsistent fills (I-3).** One `fill_data` call can take CHISQ from P and Z from BETA/SE, so CHISQ ≠ Z² in up to 99.7 % of rows. The differences are small, but the result contradicts the documented priority.

The rest are smaller:

- Raw KeyErrors instead of InputError in the meta-analysis and `summary()` (I-7, I-8).
- SSF export writing invalid rsIDs (I-6).
- `plot_phenogram` refusing P-only data (I-9).
- Build not read from `-meta.yaml` (I-10).
- SNPR2 > 1 with negative F (I-11).
- The recombination path (I-12), P = 0 giving inf (I-13), and a pandas FutureWarning (I-14).

Three issues found in shorter runs just before were fixed before this run started: allele-aware ID dedup and the P consistency check (`218617c1`), and the GCST block padding (`93c76781`).

## Setup

Each of the 10 rounds ran in a fresh Python process against branch `fix/qc-dedup-alleles-and-p-consistency` (commit 93c76781, on top of `main` e1c9aa32), conda env `gwaslab-v5`, macOS arm64.

**Study sampling.** Each round drew 2 studies from the GWAS Catalog `harmonised_list.txt` (162,542 files). 40 % of draws came from the older `GCST00`/`GCST01` accessions, the rest from the whole list. 70 % used the harmonised file and 30 % the submitted file. Only files of 2–80 MB were accepted. Studies were downloaded with `gl.download_sumstats`.

**Analyses.** Every study was loaded with `fmt="auto"`, then went through `basic_check` (random `remove`, `remove_dup`, `normalize`), `lookup_status`, `fill_data` (random columns), `infer_build`, `get_gc` and `get_lead` (random threshold and window). After that, 10–16 analyses were drawn at random from 23: filters, density, per-SNP r², gene annotation, novel loci, 7 plot types, save/reload in a random format, liftover, harmonization (`check_ref`, `infer_strand`, `check_af`, `infer_af`, `assign_rsid`), regional and LD-block plots, LDSC h², native clumping, ABF fine-mapping, ancestry inference, HTML report, CLI–Python parity and pipeline export. Each pair was then merged into a `SumstatsMulti`, and 6–12 two-study analyses were drawn: Miami plot, effect and allele-frequency comparisons, meta-analysis, joint leads, lead overlap, rg, two-sample MR, coloc, long table, multi filter and stacked plot.

**Independent checks.** Results were compared with a separate implementation where one exists:

- Z = BETA/SE, OR = exp(BETA), MAF = min(EAF, 1−EAF).
- MLOG10P from BETA/SE in log space.
- CHISQ from Z², or from P when there is no Z.
- λGC from the median P.
- Lead counts by the documented chaining of significant variants.
- `filter_value` against `pandas.query`.
- Region filters by coordinates.
- Known leads never marked novel.
- Liftover followed by `infer_build`.
- Median |DAF| after harmonization.
- Save/reload of rows, BETA and P.
- CLI against Python results.
- Meta-analysis against inverse-variance weighting.
- ABF posteriors summing to 1.

**References.** hg38 UCSC FASTA, 1000 Genomes 30x EUR VCF (hg38), Ensembl 109 GTF, recombination map, 38↔19 chains and HapMap3 EAF, all fetched with `gl.download_ref`. LDSC used the EAS LD scores bundled in `test/ref/eas_ldscores`. These are rsID-keyed with hg19 positions, so the h² and rg values themselves are not meaningful for European studies.

**Statuses.** Each op got one status:

| Status | Meaning |
|---|---|
| OK | Ran, and its result passed the independent check |
| FAIL | gwaslab raised an exception |
| CHECK | An independent check disagreed with gwaslab |
| INPUT | gwaslab raised `InputError` (a precondition such as a missing column), triaged by hand |
| SKIP | Missing reference, build or column |
| HARNESS | A bug in the test script |

One op was limited to 15 minutes and one round to 2.5 hours.

## Rounds

The 10 rounds ran from 03:07 to 04:41 on 27 Nov 2026 and executed 445 ops on 19 different studies. GCST011323 was drawn twice, and 3 studies could not be downloaded (I-5). 6 rounds also tried a two-study `SumstatsMulti` (round 6 refused one because a study had no CHR or POS). Downloading a study took between 12 s and 366 s.

| Status | Count |
|---|---|
| OK | 361 |
| SKIP | 38 |
| INPUT | 32 |
| FAIL | 8 |
| CHECK | 6 |
| HARNESS | 0 |

All 32 INPUT results were correct refusals except those listed under Issues. In most cases the study had only P, or only OR and its CI.

| Round | Studies (file, rows loaded) | Ops | What did not pass, and the verdict |
|---|---|---|---|
| 1 | GCST011344 (harmonised, 63 MB, 2,348,640); GCST001255 (harmonised, 24 MB, 2,060,881) | 41 | GCST001255: `basic_check` removed every row and also dropped STATUS → [I-4](#issues). Multi: `run_meta_analysis` KeyError → [I-7](#issues). `plot_phenogram` needs MLOG10P → [I-9](#issues). |
| 2 | GCST006656 (harmonised, 37 MB, 572,175); GCST005898 (harmonised, 20 MB, 417,513) | 59 | GCST005898: `infer_build` returned 99 on a chrX-only study → [I-10](#issues). SNPR2 > 1 → [I-11](#issues). Meta KeyError → I-7. |
| 3 | GCST006231 (submitted, 6.8 MB); GCST006652 (harmonised, 35 MB, 533,321) | 30 | GCST006231: download says the study has no file, but it ships `.csv` originals → [I-5](#issues). GCST006652: everything passed. |
| 4 | GCST001592 (submitted, 22 MB); GCST90178410 (harmonised, 2.8 MB, 149,227) | 31 | GCST001592: `fmt="auto"` picked `,` as the separator, and with a tab separator P and POS were silently dropped → [I-1](#issues). GCST90178410: everything passed, including 366 s of harmonization. |
| 5 | GCST90178620 (submitted, 5.6 MB); GCST005540 (harmonised, 4.0 MB, 116,338) | 30 | GCST90178620: `.csv` original not found → I-5. GCST005540 has only OR and its CI, so the refusals were correct. |
| 6 | GCST005185 (submitted, 45 MB, 2,627,850); GCST90079175 (harmonised, 12 MB, 248,201) | 36 | GCST005185: `summary()` raised KeyError 'CHR' → [I-8](#issues). The file uses custom column names (MainEffects, MainSE, MainP), so `auto` could not map them. |
| 7 | GCST000759 (harmonised, 79 MB, 2,642,540); GCST003372 (submitted, 24 MB) | 28 | GCST003372: `.csv.gz` original not found → I-5. |
| 8 | GCST011323 (harmonised, 63 MB, 2,331,053); GCST90177465 (harmonised, 5.3 MB, 167,830) | 64 | Meta KeyError → I-7. All other results were correct refusals on P-only or OR-only studies. |
| 9 | GCST90080472 (submitted, 17 MB, 509,922); GCST90726778 (harmonised, 46 MB, 1,180,144) | 66 | plink2 save/reload changed BETA in 1,101 rows → [I-2](#issues). SSF output failed `validate_ssf` → [I-6](#issues). CHISQ ≠ Z² → [I-3](#issues). SNPR2 > 1 and negative F → I-11. Meta KeyError → I-7. |
| 10 | GCST006094 (harmonised, 26 MB, 559,104); GCST011323 again | 60 | CHISQ ≠ Z² in 557,324 rows → I-3. `save(fmt="fuma")` failed because of a harness bug (fuma is not an output format). Meta KeyError → I-7. |


## Issues

Each issue was reproduced in a few lines outside the harness. I-2, I-3, I-11 and I-13 change written or filled values; the maintainer agreed those changes before they were made.

| # | Issue | Severity | Area | Resolution |
|---|---|---|---|---|
| I-1 | `fmt="auto"` misreads a plain TSV: wrong separator, P and POS dropped, OR CI labelled as BETA CI | Medium | io / load | `91f81365`: a tab that splits every line evenly wins; headers match ignoring case; L95/U95 beside an OR read as OR_95L/U; a warning when no column maps to a P value, POS, EA or NEA |
| I-2 | Default text export keeps 4 decimals, so small effects lose up to 33 % | Medium | io / save | `dfa8c7d3`: `{:.6g}` by default |
| I-3 | `fill_data` takes each column from a different source in one call | Low–medium | qc / fill | `7951ad30`: targets filled in dependency order; CHISQ and P can come from BETA/SE |
| I-4 | `basic_check` that removes every row also drops STATUS and P | Medium | qc / sanity | `ccf49359`: STATUS is never dropped; checks skip empty tables; QC warns which step emptied the table |
| I-5 | `download_sumstats(harmonised=False)` cannot see `.csv` originals and says the study has no file | Medium | reference / download | `91f81365`: `.csv`/`.csv.gz` accepted; with several candidates the first is taken and all are named in a warning; the error lists the directory's files |
| I-6 | SSF export writes rsIDs that GWASLab marks invalid, and the file fails `validate_ssf` | Low–medium | io / ssf | `dfa8c7d3`: non-`rs<number>` IDs written as `#NA`, with a warning |
| I-7 | `run_meta_analysis` raises a raw KeyError when N or EAF is missing | Low | ops / meta | `ccf49359`: InputError naming each missing study column (N and EAF are still required) |
| I-8 | `summary()` raises KeyError 'CHR' on a table without CHR | Low | sumstats | `ccf49359` |
| I-9 | `plot_phenogram` requires MLOG10P although `get_lead` works from P | Low | viz | `ccf49359`: P is accepted |
| I-10 | Build is not read from the downloaded `-meta.yaml`, and `infer_build` cannot handle chrX-only studies | Low–medium | build | `91f81365`: build taken from `-meta.yaml` when `build` is not given; chrX-only inference still open |
| I-11 | `get_per_snp_r2` returns SNPR2 > 1 and negative F without warning | Low | ops / h2 | `7951ad30`: F is NA where SNPR2 ≥ 1, with a warning |
| I-12 | `download_ref("recombination_hg38")` records a directory that does not exist | Low | reference | `ccf49359` |
| I-13 | `fill_data(MLOG10P)` from P = 0 writes inf with a raw numpy warning | Low | qc / fill | `7951ad30`: MLOG10P stays inf; a GWASLab warning replaces numpy's |
| I-14 | pandas FutureWarning in `harmonize/check_af.py:430` | Low (future break) | harmonize | `ccf49359` |
| I-15 | Slow or cosmetic items from the earlier runs | Low | various | Open |

### I-1 — `fmt="auto"` misreads a plain tab-separated file

**Seen on:** GCST001592 (Zeggini 2012, hip OA), round 4. The header is `CHR RSID POSITION NEA,EA INFO PVALUE OR L95 U95`, tab-separated, and the alleles column holds values like `C,T`.

1. **Separator.** `csv.Sniffer` in `io/sumstats/detect.py:sniff_delimiter` returns `,` because every line has exactly one comma. Loading then fails with “No column … maps to a GWASLab column (… sep=',')”. It should be a tab, which appears 8 times per line.
2. **Column names.** With `sep="\t"`, the auto map in `data/formatbook.json` turns out to be case-sensitive. It has `Pvalue` and `PVAL` but not `PVALUE`, and nothing for `POSITION`. The load succeeds with only rsID, CHR, INFO, OR, BETA_95L and BETA_95U. P, POS and both alleles are dropped without a warning.
3. **CI scale.** `L95`/`U95` always map to `BETA_95L`/`BETA_95U`, even when the effect column is OR. A one-row repro gives OR 0.97 with BETA_95L 0.91 and BETA_95U 1.04. After `fill_data(cols=["BETA"])`, BETA is −0.0305, outside its own “CI”. `fill_data` derives SE only from OR together with OR_95L/OR_95U, so SE can no longer be filled. With the correct labels it would be (ln 1.04 − ln 0.91)/(2·1.96) = 0.0341.

**Proposed fix:**

- Prefer the delimiter that gives the most columns when several are consistent.
- Look up headers case-insensitively, and add `POSITION` and `PVALUE`.
- Map L95/U95 to the OR CI when OR is present and BETA is not.
- Warn when P, POS, EA and NEA are all missing after a load.

### I-2 — Default text export keeps 4 decimals

`io/sumstats/export.py:_format_float_statistics` formats BETA, SE, Z, CHISQ, OR and its CI, INFO and MLOG10P as `{:.4f}`, and switches to scientific notation only when a value would round to 0. Calling it directly on BETA gives:

| Input | Written | Relative error |
|---|---|---|
| 0.03154846 | 0.0315 | 0.15 % |
| −0.0012345 | −0.0012 | 2.8 % |
| 0.00015 | 0.0001 | 33 % |
| 0.00004 | 4.0000e-05 | 0 |

Precision is worst just above the point where it switches to scientific notation. In round 9, a plink2 save and reload of GCST90080472 changed BETA in 1,101 rows by more than a relative 1e-3. The source file had 6 significant digits. This affects every text format, and users can only avoid it by passing `float_formats=`.

**Proposed fix:** default to significant digits (`{:.6g}`) instead of fixed decimals. This changes written files, so golden outputs need maintainer sign-off.

### I-3 — `fill_data` fills each target from a different source in one call

**Repro:** BETA 0.5, SE 0.1, P 6e-7. `fill_data(cols=["MLOG10P","CHISQ"])` gives MLOG10P 6.2416, taken from BETA/SE, and CHISQ 24.912, taken from P. Those correspond to P = 5.73e-7 and P = 6.0e-7.

When Z is itself a target, CHISQ is still taken from P in the same round. For GCST006094 (round 10), `fill_data(cols=["MLOG10P","CHISQ","BETA","Z","SE"])` gave CHISQ ≠ Z² in 557,324 of 559,104 rows. For example, rs3094315 has Z 0.43850, Z² 0.19228 and CHISQ 0.19231. GCST90726778 showed the same in 940,033 of 1,180,144 rows.

The differences are the file's P rounding, but columns filled in one call disagree, and the documented priority (CHISQ from Z² first) is not honoured.

**Proposed fix:** derive everything in a call from a single source, BETA/SE → Z → CHISQ/MLOG10P/P, or fill Z before CHISQ.

### I-4 — Removing every row also drops STATUS and the statistics

**Repro:** SNPID rs1/rs2, CHR 1, POS 10/20, EA = NEA = `?`, P 0.1/0.2. `gl.Sumstats(fmt="gwaslab").basic_check(remove=True)` leaves shape (0, 5) with SNPID, CHR, POS, EA and NEA. The log says “Dropping column 'STATUS' as all values are NA”. After that, `get_lead` reports “needs MLOG10P or P” and `lookup_status` reports “needs column(s) STATUS”, so the error points at the wrong cause.

**Real case:** GCST001255 (2011). Every row has `hm_code` 14 and `?` alleles, and the table went from 2,060,881 rows to 0 and from 13 columns to 5.

**Cause:** `qc/sanity_check.py:check_na_columns` runs `isna().all()`, which is True for an empty column.

**Proposed fix:**

- Never drop STATUS.
- Skip the all-NA drop when the table is empty.
- Warn loudly when `basic_check` removes 100 % of rows.

### I-5 — Download cannot see `.csv` originals

`gl.download_sumstats(id, harmonised=False)` raised “the GWAS Catalog lists no summary statistics file for this study” for 3 of the 7 submitted-file draws, after 32–43 s each.

| Study | Files on FTP |
|---|---|
| GCST006231 | 4 × `MAP_*_CHARGE_lookup_dbGap2.csv`, plus `harmonised/` |
| GCST90178620 | one `GCST90178620_buildGRCh38.csv` with its `-meta.yaml`, plus `harmonised/` |
| GCST003372 | one `formatted_round3meta_eGFRcrea_…_b37.csv.gz` with its `-meta.yaml`, plus `harmonised/` |

**Cause:** `reference/gwascatalog/sumstats_download.py:_is_likely_sumstats_file` accepts only `.tsv`, `.txt` and `.vcf`, plain or gzipped.

**Proposed fix:**

- Accept `.csv` and `.csv.gz`.
- When there are several candidates, list them and ask for one.
- Otherwise say “no original file in a supported format; a harmonised file is available”.

### I-6 — SSF export writes invalid rsIDs

**Repro:** rsID `rs1` and `TMP_ESP_1_100_100`, plus the required columns. After `basic_check`, the rsid STATUS of the second ID is `invalid`. `save(fmt="ssf")` still writes it into the rsid column, and `gl.validate_ssf(file)` then fails with “Line 3: invalid rsid”.

**Real case:** GCST90726778, a harmonised Catalog file whose rsid column contains `TMP_ESP_*` values.

**Proposed fix:** write `#NA` for rsIDs that GWASLab marks invalid.

### I-7 — `run_meta_analysis` raises a raw KeyError

**Repro:** two identical studies with BETA and SE.

| Columns present | Result |
|---|---|
| BETA, SE | `KeyError "['N_1', 'EAF_1', 'N_2', 'EAF_2'] not in index"` |
| BETA, SE, N | KeyError on EAF |
| BETA, SE, EAF | KeyError on N |
| BETA, SE, N, EAF | Correct: SE = 0.05/√2 = 0.03536 |

The docstring does say N and EAF are required. But the `@op` has no `needs=`, and `ops/meta.py:120` uses `.loc`, so users get a raw pandas error. It failed in all 5 multi runs that drew it, so the harness never compared it with IVW. The comparison above was done by hand.

**Proposed fix:** raise InputError that names the missing columns. Optionally allow a missing N or EAF, since they do not enter the IVW BETA or SE.

### I-8 — `summary()` without CHR

**Repro:** `gl.Sumstats(DataFrame(rsID, EA, NEA, P)).summary()` raises KeyError 'CHR' at `sumstats/summary.py:129`. It happened on GCST005185, a 2.6 M-row file with only rsIDs.

**Proposed fix:** skip the chromosome block when there is no CHR column.

### I-9 — `plot_phenogram` requires MLOG10P

**Repro:** a 3-row table with only P (1e-10, 1e-9, 0.5). `get_lead()` returns 2 leads, but `plot_phenogram()` raises “needs column(s) MLOG10P”. It works after `fill_data(cols=["MLOG10P"])`. This happened in 7 of the 10 rounds, on P-only studies.

**Cause:** `check_needs(self, ["MLOG10P"])` in `sumstats/mixins/viz.py`.

**Proposed fix:** accept P, as `get_lead` does.

### I-10 — Build is not taken from `-meta.yaml`

Every downloaded study loads with build 99 until `infer_build` runs, even though `download_sumstats` saves a `-meta.yaml` that contains `genome_assembly`. Inference agreed with the metadata in every study but one. The exception was GCST005898, a chrX-only T2D study, where HapMap3 matching found nothing and returned 99. That blocked LDSC and harmonization for the study.

**Proposed fix:** read `genome_assembly` from the sidecar file, and fall back to inference only when it is missing.

### I-11 — SNPR2 > 1 and negative F

The values follow the documented formula (2f(1−f)β²/var_y) and match an independent computation. But the function gives no warning.

- **GCST005898:** 71 rows have SNPR2 > 1, up to 4.75. These are rare chrX variants with log-OR around ±16 and SE around 135.
- **GCST90726778:** 13 rows at EAF ≈ 0.5 with β between −2.6 and −6.7 have SNPR2 of 3.4–22.6, which gives **F between −45,573 and −62,189**.

**Proposed fix:** warn when SNPR2 ≥ 1 and set F to NA in those rows.

### I-12 — Recombination map path

The tarball holds `./genetic_map_GRCh38_chr*.txt.gz` at its root, so the files land in `<dir>/`. But `common/download.py:unpack` returns `<dir>/recombination_hg38/`, which never exists, and `gl.get_path("recombination_hg38")` returns False. `recombination_hg19` has the same layout. Plots are unaffected, because `get_recombination_rate` reads `data_directory/recombination/hg38/` directly. A map downloaded to a custom `directory=` is ignored, though.

**Proposed fix:** set `extract_dir` to `.` for both registry entries.

### I-13 — P = 0

The P = 0 sanity warning is documented and does fire. After it, `fill_data(cols=["MLOG10P"])` turns those rows into `inf`, and the only message is numpy’s “divide by zero encountered in log10” from `conversions.py:303`. GCST011344 has 15 rows with P = 0 at CETP (chr16:56.95 Mb) and no BETA/SE to recompute them from.

**Proposed fix:** log a GWASLab warning instead, and document whether these rows should become inf or NA.

### I-14 — pandas FutureWarning

`annotated_sumstats.loc[to_update, eaf] = inferred_eaf` triggers “Setting an item of incompatible dtype is deprecated”. It happened in rounds 1 and 10, during EAF inference from the 1KG VCF, and it will become an error in a future pandas.

**Proposed fix:** cast the values to the EAF column's dtype.

### I-15 — Slow and cosmetic items

- Each EBI directory listing takes about 12 s, so picking 2 studies took 8–267 s, and the sidecar files add 1–2 min to every download.
- `basic_check` re-infers the build from HapMap3 on every run, which takes about 2.9 s even when the build is known.
- The first call that needs the GTF parses it, so `get_lead(anno=True)` and `report` take 45 s or more cold.
- In the QQ plot, the λGC label overlaps capped points.
- Format detection logs `gwascatalog_hm` while loading the original (non-`hm_`) columns.

## Not issues

These anomalies were investigated and explained by the data, the environment or the harness.

- **Refusals on P-only and OR-only studies.** Most of the 32 INPUT results came from these. Many harmonised Catalog files have `beta` and `standard_error` entirely NA, with only OR and its CI (for example GCST005540, GCST90079175, GCST011323) or only P (GCST011344). In those cases the refusals of `plot_effect`, `plot_trumpet`, LDSC, ABF, MR, coloc and `plot_compare_effect` are correct and name the missing columns. Running `fill_data(cols=["BETA","SE"])` from OR and its CI would enable most of them.
- **GCST001255 losing every row.** The file is unusable: every row has `hm_code` 14 and `?` for both alleles. Removing all rows is right. Only the side effects are a bug (I-4).
- **GCST005185 loading 5 columns.** The file uses custom column names (`MainEffects`, `MainSE`, `MainP`), which no auto map could guess. The user has to pass a format.
- **`infer_build` agreement.** It matched the `-meta.yaml` build in 12 of 13 checked studies. The one miss was the chrX-only study (I-10).
- **`get_lead` and `get_gc`.** Lead counts matched the documented chaining in every study, and λGC matched an independent median-based value in every study.
- **Meta-analysis numbers.** With BETA, SE, N and EAF present, the result equals inverse-variance weighting exactly. Only the error path is wrong (I-7).
- **`save(fmt="fuma")` in round 10.** fuma is not an output format and is not in `gl.list_formats()`. The harness hard-coded it, so this is a harness bug.
- **Native clumping skipped.** The compiled `_packed_bed` and clumping kernels are not built in this environment, so clumping raises DependencyError. This was already known: 20 tests fail at `main` for the same reason.
- **LDSC h² and rg values.** They ran, but against EAS LD scores with hg19 positions, so only the code path was tested, not the numbers.
- **Slow first calls.** Earlier, 35 s for `basic_check` and 17 s for the LDSC save were measured cold and under concurrency. Warm, they take 6 ms and 1.4 s.
- **The earlier T1D, Crohn's, JIA and MS findings.** P vs BETA/SE differences at tiny P are rounding. λ of 2.96 comes from the data's own P. JIA has 2 loci. MS reads its consistent original columns. These were reported before and are unchanged.

## Coverage and limits

Each of the 35 analyses in the harness ran at least once. For the ones with an independent check, here is how they ended:

| Analysis | OK | Not run, or refused |
|---|---|---|
| `get_lead` vs documented chaining | 14 | — |
| `get_gc` vs independent λ | 14 | — |
| CLI `qc check` vs Python | 12 | — |
| `get_novel` (known leads never novel) | 9 | 4 skipped (no leads) |
| Liftover 38→19, then `infer_build` | 6 | — |
| Save/reload | 6 | 3: I-2, I-6, harness bug |
| Harmonization (`check_ref` … `assign_rsid`) | 5 | 1 skipped (build 99) |
| `plot_region` and `plot_ld_block` (1KG VCF + GTF) | 4 | 1 skipped |
| `infer_ancestry` | 4 | 6 skipped (no EAF) |
| HTML report | 7 | — |
| coloc ABF | 2 | 1 refused (no BETA/SE) |
| LDSC rg | 1 | 1 refused (no BETA/SE) |
| Meta-analysis vs IVW | 0 | 5 failed (I-7); checked by hand |
| Native clumping | 0 | all skipped: kernel not built |

**Limits:**

- **Data mix.** Of the 19 studies, 13 were harmonised Catalog files. Many of those have only P, or only OR and its CI, so the BETA/SE paths (effect plots, MR, meta-analysis, trumpet, per-SNP r²) ran less often than the rest.
- **Save formats.** Only 6 formats were drawn: gsf, ldsc, metal, regenie (twice), bgenie and vcf, plus plink2 and ssf in the failures. SSF validation ran once.
- **Not tested.** Native clumping, PGS, the Polars backend switch and the agent/LLM layer. The compiled extensions are not built here.
- **Reference data.** LDSC used EAS LD scores with hg19 positions, so the h² and rg values are not meaningful. No liftover result was compared with an external tool.
- **Builds and species.** Every study was human. All 14 studies with a `-meta.yaml` were GRCh38; GCST001592 and GCST005185 had none. Nothing ran on hg19 input apart from the liftover output.
- **Network.** Download time (12–366 s per study) was dominated by EBI directory listings. Time limits were never hit: the longest op was harmonization at 412 s.
