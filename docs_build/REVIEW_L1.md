# L1 review record (2026-11-26)

L1 of the layer-by-layer review (the plan has been deleted; see [REVIEW_OPEN.md](REVIEW_OPEN.md)): `io/` (including `io/sumstats/` and `io/formats/`) and `reference/`, cross-checking code, docs and tests.
Three read-only reviews (sumstats read/write, genome file formats, reference), plus 7 known xfails. Fixes were split by file among three agents; the reference part I did myself. Each item is marked with its handling:

- **Fixed**: fixed in this layer, with tests (expected values are written directly from the inputs, not computed by the code under test).
- **Maintainer decision**: would change existing results; the maintainer has been asked.
- **To Lx / TODO**: the problem is in another layer, or the change is too broad; left for later.

## Maintainer decisions (2026-11-26)

| Issue | Decision |
|---|---|
| When reading NEAF, rows with missing values are also dropped | Keep these rows with EAF recorded as missing; values outside [0, 1] and non-numeric values are still dropped. `DataValidationChecklist.md` 01.006 updated |
| PLINK contig 25 is treated as MT and 26 becomes missing; `region="MT:…"` returns PAR variants | Follow PLINK encoding: 26 → MT (CHR 25), 25 → a separate `XY` label with no chromosome number |
| SSF metadata `minor_allele_freq_lower_limit` and `sample_size` were always written as Unknown | Now filled with actual values; the lower limit is min(min(EAF, 1−EAF)), i.e. the true MAF |
| The bundled `data/config.json` is the maintainer's own download registry (21 entries of absolute local paths) | Cleared to `{"downloaded": {}}`, so the migration logic skips it |

## Known xfails (7, all unmarked)

- `read_ldsc` / `parse_ldsc_summary` / `parse_partitioned_ldsc_summary` (5): now parsed by label. Liability scale, constrained intercept (`Intercept: constrained to 1` → `("1.0", "NA")`), and `Ratio` being NA or "Ratio < 0" all parse; the `--sfile` regex is fixed.
- `update_config` on corrupt JSON (1): previously raised UnboundLocalError; now moves the bad file to `config.json.invalid`, warns, and creates an empty registry.
- New-style Dropbox links `?rlkey=..&st=..&dl=1` (1): whenever the query string contains `dl=1`, the whole query string is removed.

## reference/

- Fixed: a file that failed the MD5 check was left in place, after which `scan_downloaded_files` would register it by file name, and `check_and_download` would keep rechecking the same bad file. It is now moved to `<file>.md5_failed`, and a retry downloads it again. The original test asserted that the bad file was still there; updated.
- Fixed: `dbsnp_v151_hg19` and `dbsnp_v151_hg38` were both stored as `00-All.vcf.gz`, so downloading hg19 then hg38 registered hg38 as the hg19 file. Catalog entries gained `local_filename` (`00-All.b151.hg{19,38}.vcf.gz`), which scanning also matches on. New test: all local file names in the bundled catalog are unique.
- Fixed: `.tbi` was downloaded only for `*.vcf.gz`, so dbSNP v157's `GCF_*.gz` got no index. Now it checks whether the catalog entry has `tbi`.
- Fixed: for `.fa.gz` and archives, the first `download_ref` returned the compressed file path, while the registry and later calls gave the decompressed path. Now the decompressed path is always returned.
- Fixed: `get_recombination_rate` extracted again after downloading, using `extractall` without `filter="data"`. Removed, since `download_ref` already extracts safely. Docstring changed to: unsupported builds return an empty table, and a failed download raises `NetworkError`.
- Fixed: `get_gtf` silently returned and cached an empty table for unsupported builds/sources (`"hg19"`, `19`, `"Ensembl"`). It now raises `InputError` (the caller `viz_data` already normalizes the build). The build default "19" in `GTF.md` does not exist; corrected. Added offline tests for `get_gtf` and `get_recombination_rate`.
- Fixed: `reference/ancestry.py` and `analysis/infer_ancestry.py` raised `ValueError`; changed to `InputError` (§5.4).
- Fixed (docs): `InferAncestry.md` now explains that panel frequencies are for the allele in the `REF` column, which is not necessarily the genome reference allele (for rs12913832 `REF`=G, which is the hg19 ALT); custom files derived from VCF `AF` need attention to direction. The code's logic is consistent with the data.
- Fixed (docs): `Download.md` listed nonexistent `1kg_*_tbi` keywords and omitted `19to38`, `38to19`, `19to38_bridge` and `testlink`; the Ensembl release 87 link in `Reference.md` pointed to release-109.
- TODO: after extracting the recombination-rate archive, the registered folder `recombination_hg19/` does not exist (the archive is flat), so `update_config` removes this registry entry; reading is unaffected (files are looked up directly by path).
- TODO: `hapmap3.py` treats every build other than `"19"` as hg38; callers already validate, so this does not currently cause errors.
- TODO: `gwascatalog` raises bare `RuntimeError`/`ValueError` on MD5 mismatch and missing URL; the whole `test_gwascatalog.py` module is skipped with no reason given; `pgscatalog` does not verify `.md5sum.txt` when scanning.

## io/sumstats/ (reading)

- Fixed: `|` in GSF `filters=` was actually evaluated as AND, and both examples in the docs returned 0 rows. Changed to "OR of several AND groups", with `&` binding tighter than `|`, consistent with pandas `query`. Assertions previously wrapped in `if len(...) > 0` are now unconditional.
- Fixed: when a filter condition failed after type conversion, it only warned and returned all rows unfiltered. It now raises `InputError`.
- Fixed: reading GSF did not check the format version. Writing already stores `gwaslab_version="1.0"`; reading a newer version now warns. Documented in `GSF_Format.md`.
- Fixed: `gl.load("x.gsf", build=, study=, nrows=)` silently ignored these parameters. It now applies `nrows`, `study` and other metadata; a build/species conflict raises `InputError`, consistent with `read_sumstats`; column parameters that do not apply to GSF raise `InputError`.
- Fixed: parquet input ignored `chrom_pat`/`snpid_pat`, and `nrows` raised TypeError. Both are now supported; DataFrame input also ignored these two parameters and is fixed too. For text files given both parameters, only `chrom_pat` was used before.
- Fixed: using `chrom_pat` when no column maps to CHR raised UnboundLocalError; it now raises `InputError` (likewise for `snpid_pat`).
- Fixed: a wrong delimiter produced a 0×2 table with only a warning. Now, when no column can be mapped, it raises `InputError` and suggests checking the delimiter (which is what `load.md` describes).
- Fixed: an empty file raised pandas' `EmptyDataError`; changed to `InputError`; a header-only file still reads as 0 rows.
- Fixed: with duplicate column names (`BETA BETA`) the second column was silently dropped; it now warns.
- Fixed: P read as the string `1e-400` became 0 without notice. It now warns with the number of rows where P = 0 (values unchanged; true zeros cannot be distinguished from underflow).
- Fixed (docs): `load.md` restricted `chrom_pat` to `chr@` files, but it actually applies to all text files and parquet.
- TODO: GSF `nrows` truncates after reading everything (`load_gsf` is in L4's `sumstats/sumstats.py`).
- TODO: when a parent directory name contains `@`, reading treats the path as a per-chromosome split pattern and raises IndexError (read_table.py).

## io/sumstats/ (writing)

- Fixed: `save(verbose=False)` still printed about 20 lines of log (`deepcopy(log)` lost the silenced state).
- Fixed: rows with P = 0 and missing MLOG10P were written with an empty P. The cause was backfilling over the whole index. Now only rows that were actually backfilled are replaced.
- Fixed: `ssf_meta=True` used a shallow copy and modified the object's own meta (`variant_number` became the number of exported rows).
- Fixed: GWAS-VCF wrote missing values as `nan`; it now writes `.`. EAF is also written to FORMAT `AF` and reads back as EAF.
- Fixed: when both alleles are longer than 1 and differ in length (GCC>AT), the bed row was empty. It is now treated as a substitution over the NEA span; the vep MNP interval is also corrected to POS to POS+len−1.
- Fixed: per-chromosome split export with `@` in the file name did not work at all (gwaslab/plink raised InputError, ssf raised KeyError).
- Fixed: the formatbook `plink2` wrote `CHROM` instead of `#CHROM` and had no NEA column, so reading back lost NEA. Changed to `#CHROM`, with NEA written as `OMITTED`.
- Fixed (docs): `save.md` said every output has a `.log` beside it; GSF does not write one, and also ignores `write_log` and `include_status`.
- Added: write-then-read-back tests for 12 formats, with EA/NEA/BETA/SE/P (or MLOG10P) preserved; known losses (ldsc has no SE, regenie/vcf store only MLOG10P) are stated in the parameters.
- TODO: metal, fastgwa and bolt_lmm lose N on write-then-read-back; `io.write_sumstats` returns the pattern path containing `@` for split exports; in text formats 23 reads back as the string "X" (by design, before basic_check).

## io/formats/

- Fixed: `_build_reference_chr` mapped a number to the last alias, so when the reference VCF contig was `chrM` it produced `chrMt`, and fetching by it returned nothing. It now maps to the label actually present in the reference file. The two existing tests passed as long as the result was `chr`+`MT|M` case-insensitively; they now assert the exact label.
- Fixed: PLINK 25/26; see "Maintainer decisions".
- Fixed: BED/BEDPE split on `\s+`, so a name containing spaces misaligned all later columns; `usecols` renamed by position; an empty file or one with only a `track` line raised EmptyDataError; only `.gz` compression was recognized. Now it splits on tabs (falling back to whitespace when the first record has no tab), names columns by their original column numbers, returns an empty BED3/BEDPE6 for empty files, and lets `open_text` determine compression.
- Fixed: in GTF, unmappable contigs became the string `"nan"` (`KI270728.1` was lost); attributes were split on `;` ignoring quotes; GFF3 `key=value` attributes were not parsed at all; a `.` in `frame` became 0; `gtf_to_*` assumed paths ending in `.gtf.gz`. All fixed; GFF3 now parses `ID`/`Name`/`biotype`.
- Fixed: `_flanked_0based((1,100,200), 0)` gave `(99,199)`, so bigWig/bigBed queries missed the last base; it is now `(99,200)`.
- Fixed: `build_fasta_records({})` raised; it now returns an empty array.
- Fixed (docs): the `chr_dict`, `chr_dict_keys` and `verbose` parameters described in `FASTA.md` do not exist; `VCF.md` passed `verbose=` to `check_vcf_*` and described the nonexistent `_get_ld_matrix_from_vcf`.
- Added: BED/BEDPE coordinate conversion tests, (0,100] → START 1, END 100, with zero-length intervals tested separately.
- To L3: `analysis/ld_sources.py` also passes the .bim CHR straight through `contig_number`, so PLINK 25/26 are wrong there too.
- TODO: `contigs.BED_SUFFIXES` has only `.bed` and `.bed.gz`, so `io.read_intervals` does not recognize `.bgz`/`.zst` unless `format=` is given.
- TODO: §5.3 requires `log` to be keyword-only with no default; `read_bed`, `read_bedpe`, bigWig/bigBed read/write, FASTA loading, `gtf_to_*`, tracks, regional, `io.table.write_table` and `vcf.check_*` do not comply. The change is broad; do it separately.
- TODO: readers raise different errors for a missing file: BED raises `FileNotFoundError`, GTF raises `ValueError`, VCF/PLINK/chain raise `InputError`; an empty `.bim` raises `EmptyDataError`.

## No issues found

- GWAS-VCF genotype decoding (multi-allelic, missing, phasing, haploid chrX, DS, region queries), PLINK BED (consistent with `plink2 --export A`), PGEN, BGEN 1.2/1.3, `GenomicInterval.parse`, `chain.py`.
- The formatbook delimiter and `format_na` take effect on both read and write; gzip level and md5sum match the docs; STATUS v4→v5 conversion; `Sumstats(df)` and `save` do not modify inputs.
- Download staging and rollback in `pgscatalog` and `catalog_data`; parsing and pagination in `gwascatalog`.

## Checks

- `pytest test -n 8 -m 'not network and not manual_io'`: 5188 passed, 116 skipped, 0 failed. On the first run `test_run_plan.py::TestRunProgressTracker::test_log_progress` failed once; it passed 3 times run alone and on a full rerun. It is unrelated to this layer's changes and recorded as flaky.
- All 7 original L1 xfails are removed; the full run has no known failures other than xfails.
- `gwaslab-agent dev manifest`, `dev docs` and `dev skill-ref` regenerated; `gwaslab-agent dev check` ok.
- `gwaslab-agent dev structure --check` ok (baseline rewritten with only shortenings and deletions; `chromosome_mapper.py` brought back under 1000 lines).
- `lint-imports`: 8 kept, 0 broken.
- `test/contract`: 1232 passed. The module-mapping baseline dropped entries such as `bed.py`, `tracks.py`, `common_data.py` and `gene_annotation.py` that now have tests; new test files are named after modules (`test_load_edge_cases.py`, `test_export_findings.py`, `test_export_roundtrip.py`, `test_gene_annotation.py`, `test_common_data_recombination.py`).
- Not run: `zensical build`, network tests.
