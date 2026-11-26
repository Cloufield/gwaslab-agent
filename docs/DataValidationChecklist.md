# Data validation checklist

Use the rule numbers to trace a warning, a changed value, a missing row or a failed call. Each number links directly to its rule. Start with the [operation index](#operation-index) if you know the Python or CLI entry point.

**What runs by default?** Loading a study maps columns, converts types and initializes STATUS. Calling `basic_check()` runs the ID, coordinate, allele, statistic and consistency checks, normalizes eligible indels and sorts the table. Deduplication is opt-in. `harmonize()` starts with basic QC by default and runs reference stages when their inputs are supplied. The [qc-standard pipeline](#rule-10-018) enables removal and deduplication by default. Phenotype, LD and analysis checks run at their own entry points.

**Where did my row go?** For a coordinate outside the permitted interval, see [02.010](#rule-02-010). For a statistic outside its range, the outcome depends on whether *any other row* passes for that column. Compare [04.001](#rule-04-001) and [04.002](#rule-04-002). For an individual excluded from an analysis sample, see [06.004](#rule-06-004).

Use `lookup_status()` for surviving variants and the processing log for row removals and skipped steps. A file-level rejection, a failed fit or a phenotype exclusion has no variant STATUS code. [Status codes](StatusCode.md) · [QC decision tree](QCDecisionTree.md) · [Harmonization decision tree](HarmonizationDecisionTree.md)


## 01 · Input formats and schemas {#group-01}

| Rule | What to look for | When it runs and what happens | Evidence |
| --- | --- | --- | --- |
| <a id="rule-01-001" href="#rule-01-001">01.001</a> | A required column is absent | `@op` checks declared columns on single- and multi-study inputs before calling the operation. It raises `InputError`, listing missing names and a producer hint when available. Follow the entry in the operation index to its list of required columns. | [`registry`][src-common-registry] |
| <a id="rule-01-002" href="#rule-01-002">01.002</a> | Input cannot be identified or opened | `io.load` tries the compressed/uncompressed counterpart for tabular input. A missing file, or an unmatched wildcard or chromosome pattern, raises `InputError` naming the path; only an `@` in the file name (not in a directory name) is a chromosome pattern. An unreadable table or incompatible separator fails during parsing. | [`read_table`][src-io-sumstats-read_table] |
| <a id="rule-01-003" href="#rule-01-003">01.003</a> | Two headers map to one reserved name | `io.load` rejects ambiguous mappings with `InputError` naming the columns. Supply an explicit mapping or select the intended columns. Accepted columns are renamed, ordered and passed through dtype conversion. | [`load`][src-io-sumstats-load] |
| <a id="rule-01-004" href="#rule-01-004">01.004</a> | Neither SNPID nor rsID is present | `io.load` constructs SNPID from CHR:POS:NEA:EA when available, or CHR:POS with coordinates alone. Without both coordinates it creates a missing SNPID column and logs a warning. | [`load`][src-io-sumstats-load] |
| <a id="rule-01-005" href="#rule-01-005">01.005</a> | Missing, legacy or invalid STATUS on load | `io.load` initializes absent STATUS, converts seven-digit legacy codes and replaces invalid values with unchecked codes. A known input build fills eligible rows. Inspect STATUS and the invalid-value warning. | [`load`][src-io-sumstats-load] |
| <a id="rule-01-006" href="#rule-01-006">01.006</a> | The input supplies non-effect allele frequency | When `io.load` converts NEAF, it drops rows with nonnumeric or out-of-range values, accepting both 0 and 1, and keeps rows with a missing NEAF (their EAF is missing). It writes EAF = 1 − NEAF and removes the NEAF input column when present. | [`load`][src-io-sumstats-load] |
| <a id="rule-01-007" href="#rule-01-007">01.007</a> | Unrecognized or ambiguous genomic file format | Typed `io` readers and writers resolve the requested file kind via an explicit format, a signature, fileset or suffix. Unsupported formats or multiple remaining candidates raise `InputError` with the kind or candidates. | [`registry`][src-io-registry] |
| <a id="rule-01-008" href="#rule-01-008">01.008</a> | SSF filename, header or row width is invalid | `io.validate_ssf` requires .tsv or .tsv.gz, distinct nonblank headers and the positional first eight columns (chromosome, location, two alleles, effect, SE, EAF, significance). A malformed record or wrong field count fails validation. The public call raises `InputError` with up to ten line diagnostics for row errors. | [`validate_ssf`][src-extension-gwas_sumstats_tools-validate_ssf] · [`io`][src-api-io] |
| <a id="rule-01-009" href="#rule-01-009">01.009</a> | SSF chromosome, position or allele text is invalid | `io.validate_ssf` accepts chromosome strings 1–25, positive integer positions and uppercase A/C/G/T sequences for both alleles. It reports the offending field and physical line. | [`validate_ssf`][src-extension-gwas_sumstats_tools-validate_ssf] |
| <a id="rule-01-010" href="#rule-01-010">01.010</a> | SSF effect, SE or EAF is invalid | `io.validate_ssf` requires a finite effect, nonnegative OR/HR and finite EAF in [0, 1]. The z-score layout requires literal `#NA` for SE. Other effect layouts require finite numeric SE. A failed check rejects the file. | [`validate_ssf`][src-extension-gwas_sumstats_tools-validate_ssf] |
| <a id="rule-01-011" href="#rule-01-011">01.011</a> | SSF significance is invalid | `io.validate_ssf` checks decimal tokens, preserving tiny positive P values. Require 0 < P ≤ 1, or 0 ≤ P ≤ 1 with `pval_zero=True`. Negative log10 P must be ≥ 0. An invalid token rejects the file. | [`validate_ssf`][src-extension-gwas_sumstats_tools-validate_ssf] |
| <a id="rule-01-012" href="#rule-01-012">01.012</a> | SSF optional fields are malformed | `io.validate_ssf` checks supplied rsid, variant_id, ref_allele (EA/OA), finite CI bounds, info in [0, 1] and n ≥ 0. Optional fields accept `#NA`. Invalid values produce field-level diagnostics. | [`validate_ssf`][src-extension-gwas_sumstats_tools-validate_ssf] |
| <a id="rule-01-013" href="#rule-01-013">01.013</a> | SSF has insufficient rows or chromosome coverage | `io.validate_ssf` defaults to ≥100,000 data rows. It requires all autosomes 1–22, with a separate exception for chromosome 23 alone. Lowering `minimum_rows` changes only the count check. Success returns `valid` and `message`. | [`validate_ssf`][src-extension-gwas_sumstats_tools-validate_ssf] |
| <a id="rule-01-014" href="#rule-01-014">01.014</a> | Genomic interval table is malformed | `io.read_bed` requires an existing file and at least three columns. The BED reader warns about start ≥ end when checking coordinates. Inspect the returned table and log. | [`bed`][src-io-formats-bed] |
| <a id="rule-01-015" href="#rule-01-015">01.015</a> | Metadata disagree about the genome build | `Sumstats.validate_meta()` checks agreement among object build, metadata build and species-specific assembly. It also flags a completed basic check with recorded QC substeps if none is marked performed. It returns `valid`, `issues` and `build` for inspection. | [`meta`][src-sumstats-meta] |
| <a id="rule-01-016" href="#rule-01-016">01.016</a> | A composite QC stage lacks required columns | In `basic_check` and the initial QC pass of `harmonize`, a substep records its required columns or “not requested” as a skip reason. Other eligible steps continue. Use the log or `check_sumstats_qc_status()` to see what ran. | [`pipeline`][src-qc-pipeline] |
| <a id="rule-01-017" href="#rule-01-017">01.017</a> | An input column keeps an unexpected dtype | After conversion, `load` compares recognized headers to supported dtypes. The log shows T, F or NA per column and suggests the relevant fix for incompatible ID, coordinate, allele or statistic fields. | [`dtypes`][src-schema-dtypes] |
| <a id="rule-01-018" href="#rule-01-018">01.018</a> | Input has REF and ALT but no EA or NEA | `load` copies REF to NEA and ALT to EA on this input path, then removes the source allele columns. Inspect the resulting allele coding before reference alignment. | [`load`][src-io-sumstats-load] |
| <a id="rule-01-019" href="#rule-01-019">01.019</a> | An interval pair or annotation file is incomplete | `read_bedpe` requires six interval columns and reports an empty input when detected. `read_gtf` raises on a missing file. | [`bedpe`][src-io-formats-bedpe] · [`gtf`][src-io-formats-gtf] |
| <a id="rule-01-020" href="#rule-01-020">01.020</a> | A registry record or local reference cannot be used | Registry filters reject unsupported data kinds. Scanning logs file-specific verification errors and skips those files. Inspect the accepted records with check_downloaded_ref and the available inventory with check_available_ref. | [`download`][src-reference-download] |
| <a id="rule-01-021" href="#rule-01-021">01.021</a> | Effect or significance column occupies the wrong SSF slot | In the required header, column 5 must be beta, odds_ratio, hazard_ratio or z-score, and column 8 p_value or neg_log_10_p_value. Check the literal names in the schema. The built-in validator rejects the file at line 1 before reading data rows. | [`ssf`][src-schema-ssf] |
| <a id="rule-01-022" href="#rule-01-022">01.022</a> | A required reference has two competing sources | Reference-backed methods using the shared resolver reject both ref_path and ref_name together. When a reference is required, omitting both raises UsageError. Method-specific defaults such as a cached lookup can supply the input. | [`steps`][src-harmonize-steps] |
| <a id="rule-01-023" href="#rule-01-023">01.023</a> | A local reference registration or lookup points to a missing file | `add_local_data` returns false if its main file is missing. It registers optional TBI/CSI paths only when they exist. `get_path` normally logs and returns false for an unavailable local file. | [`download`][src-reference-download] |

## 02 · Variant identifiers and coordinates {#group-02}

| Rule | What to look for | When it runs and what happens | Evidence |
| --- | --- | --- | --- |
| <a id="rule-02-001" href="#rule-02-001">02.001</a> | SNPID contains a missing token or an unexpected pattern | `fix_id` normalizes recognized missing strings (including `.` and `-`) and classifies present SNPID as coordinate form (chrpos), other, or missing in STATUS. An absent ID column gets no classification. `Sumstats.check_id()` is a placeholder. Use `fix_id` for the implemented check. | [QC branch](QCDecisionTree.md#qc-id-chrpos) |
| <a id="rule-02-002" href="#rule-02-002">02.002</a> | rsID contains a missing token or fails the rs-number pattern | `fix_id` records original, invalid or missing rsID status. An rsID gwaslab assigned stays `assigned` while it is still an rs number. The classification itself keeps the row. | [QC branch](QCDecisionTree.md#qc-rsid-original) |
| <a id="rule-02-003" href="#rule-02-003">02.003</a> | An ID encodes missing coordinates or alleles | `fix_id(fixchrpos=True)` extracts CHR/POS from recognized IDs. `fixeanea=True` reads NEA:EA from SNPID, with `fixeanea_flip=True` for EA:NEA order. `overwrite` controls replacement of existing fields. | [`fix_sumstats`][src-qc-fix_sumstats] |
| <a id="rule-02-004" href="#rule-02-004">02.004</a> | A coordinate ID needs rebuilding | `fix_id(fixid=True)` builds SNPID on eligible rows. Harmonized rows can receive the full ID, other eligible coordinates a position-only ID. `forcefixid` permits a full ID before harmonization. Check SNPID and its STATUS field. | [`fix_sumstats`][src-qc-fix_sumstats] |
| <a id="rule-02-005" href="#rule-02-005">02.005</a> | An ID has a prefix, suffix, alternative separator or reversed allele text | `strip_snpid` extracts a recognized four-part ID. `flip_snpid` exchanges the two allele tokens in matching IDs. `fix_id` also offers fixprefix, fixsep and reversea. Editing SNPID text alone leaves effect estimates in their original orientation. | [`fix_sumstats`][src-qc-fix_sumstats] |
| <a id="rule-02-006" href="#rule-02-006">02.006</a> | A chromosome uses an alternative label | `fix_chr` normalizes recognized labels using the species chromosome table, including `chr` prefixes, leading zeros (`01`), a zero fraction (`1.0`) and `M` for `MT`. Inspect the numeric CHR and valid chromosome status. | [QC branch](QCDecisionTree.md#qc-chr-valid) |
| <a id="rule-02-007" href="#rule-02-007">02.007</a> | Numeric CHR is below the species minimum | `fix_chr` removes an unsigned integer CHR below the minimum (such as `0`) even with `remove=False`. A negative label such as `-1` is unrecognized ([02.008](#rule-02-008)). It reports the count in the processing log. | [QC branch](QCDecisionTree.md#qc-chr-bounds) |
| <a id="rule-02-008" href="#rule-02-008">02.008</a> | CHR is missing or unrecognized | `fix_chr` keeps an unresolved row and marks CHR invalid by default. With `remove=True` it removes that row, including a numeric label outside the species table (such as `26` or `300`) when every label is already numeric. | [QC branch](QCDecisionTree.md#qc-chr-keep) |
| <a id="rule-02-009" href="#rule-02-009">02.009</a> | POS has separators or a fractional part | `fix_pos` strips supported separators and converts to integer position. Whole numbers written as `13.0` or `1.5e+06` convert; a fractional position such as `13.5` cannot be parsed ([02.011](#rule-02-011)). Parsed positions inside the configured bounds receive valid position status. | [`fix_chr_pos`][src-qc-fix_chr_pos] |
| <a id="rule-02-010" href="#rule-02-010">02.010</a> | Parsed POS hits or crosses a bound | `fix_pos` drops POS ≤ 0 or POS ≥ 250,000,000 by default, including with `remove=False`. Set `lower_limit` and `upper_limit` for different exclusive bounds. | [QC branch](QCDecisionTree.md#qc-pos-bounds) |
| <a id="rule-02-011" href="#rule-02-011">02.011</a> | POS is missing or cannot be parsed | `fix_pos(remove=False)` writes invalid position status for a previously nonmissing value that fails parsing, including infinite or too large values (`inf`, `1e20`), which become missing. A value already missing gets no new status. With `remove=True` it drops both kinds. | [`fix_chr_pos`][src-qc-fix_chr_pos] |
| <a id="rule-02-012" href="#rule-02-012">02.012</a> | A correction invalidates an earlier reference decision | Changing a checked CHR, POS or allele state, or trimming an indel, clears dependent alignment, strand, panel, duplicate and generated-ID states as specified by the status reset rules. | [QC branch](QCDecisionTree.md#status-resets) |

## 03 · Alleles and duplicate variants {#group-03}

| Rule | What to look for | When it runs and what happens | Evidence |
| --- | --- | --- | --- |
| <a id="rule-03-001" href="#rule-03-001">03.001</a> | EA or NEA is missing | `fix_allele` uppercases alleles. With default retention it represents a missing allele as N and classifies unchecked rows as missing. With removal enabled it drops the row. | [QC branch](QCDecisionTree.md#alleles) |
| <a id="rule-03-002" href="#rule-03-002">03.002</a> | Alleles contain non-ACGT characters or are equal | `fix_allele` classifies unchecked rows in order (missing, non-ACGT, same), or removes invalid rows with `remove=True`. A retained, previously checked allele classification is preserved. | [QC branch](QCDecisionTree.md#alleles) |
| <a id="rule-03-003" href="#rule-03-003">03.003</a> | Alleles differ in length or span multiple bases | `fix_allele` records SNP, insertion, deletion, MNP, long indel or unspecified indel according to the lengths of EA and NEA. Classification alone retains the row. | [QC branch](QCDecisionTree.md#alleles) |
| <a id="rule-03-004" href="#rule-03-004">03.004</a> | Long alleles share a prefix or suffix | `normalize_allele` trims eligible MNP/long-indel pairs, increments POS by the trimmed prefix length, updates EA/NEA and reclassifies the result. Changed rows acquire the normalized flag. Enabled by default in `basic_check`. | [QC branch](QCDecisionTree.md#statistics-normalization-and-initial-sorting) |
| <a id="rule-03-005" href="#rule-03-005">03.005</a> | Duplicate identifiers or duplicate coordinate/allele keys | `remove_dup` checks selected keys in order (SNPID, rsID, CHR/POS/EA/NEA), within TRAIT when present. Passes can be selected separately with s (SNPID), r (rsID) or c (coordinates and alleles). Default stable ranking prefers smaller P; for multiple zero P values it ranks by the existing MLOG10P, else by a temporary −log10 P derived from Z or BETA/SE, without writing any column. Default `keep="first"` drops the other rows. Inspect survivor status and counts. | [QC branch](QCDecisionTree.md#deduplication-and-sorting) |
| <a id="rule-03-006" href="#rule-03-006">03.006</a> | Same site has multiple surviving allele pairs | The default `remove_dup(mode="dm")` also groups by CHR/POS, drops additional rows and marks the survivor multiallelic. Incomplete keys bypass that pass unless missing-key removal is requested. `keep="none"` removes every member of repeated groups. | [`fix_sumstats`][src-qc-fix_sumstats] |
| <a id="rule-03-007" href="#rule-03-007">03.007</a> | Deduplication or sorting occurs at a different point in a workflow | `basic_check` runs deduplication before sorting only with `remove_dup=True`. `harmonize(remove=True)` runs its final deduplication after reference steps. Sorting orders available CHR/POS and then column names in schema order. | [QC branch](QCDecisionTree.md#deduplication-and-sorting) |

## 04 · Summary statistics and filtering {#group-04}

| Rule | What to look for | When it runs and what happens | Evidence |
| --- | --- | --- | --- |
| <a id="rule-04-001" href="#rule-04-001">04.001</a> | A selected statistic is absent, all missing or all invalid | `check_sanity` skips absent columns and drops a selected all-NA column. If no remaining row passes a column's range, it drops that column and preserves those rows for subsequent checks. Read the column name in the log. | [`sanity_check`][src-qc-sanity_check] |
| <a id="rule-04-002" href="#rule-04-002">04.002</a> | Only some rows fail a statistic's range | `check_sanity` coerces values, treats missing/unparseable values as invalid and drops failing rows by default. Direct `check_sanity(remove=False)` retains them and writes the corresponding STATUS.stats bit. The composite workflows use the sanity stage's removal default even when outer `remove=False`. Checks run successively on surviving rows. | [`sanity_check`][src-qc-sanity_check] |
| <a id="rule-04-003" href="#rule-04-003">04.003</a> | Sample counts fall outside the supported integer range | `check_sanity` floors N, N_CASE and N_CONTROL and accepts [0, 2147483647] inclusively. Flag-only mode sets n_range. Bounds can be overridden with `ranges`. | [`sanity_check`][src-qc-sanity_check] |
| <a id="rule-04-004" href="#rule-04-004">04.004</a> | P is outside its numeric range | For P, the nominal range is [0, 1]. For all float ranges below except T, `check_sanity` uses strict comparisons after expanding finite bounds by float_tolerance (default 1e−7). Apply [04.001](#rule-04-001)–[04.002](#rule-04-002) for column removal, row removal or flagging. Flag-only mode sets p_range. | [`sanity_check`][src-qc-sanity_check] · [Column ranges](reference/columns.md) |
| <a id="rule-04-005" href="#rule-04-005">04.005</a> | An additive effect exceeds its supported range | For BETA the nominal range is [−100, 100], with the tolerance in [04.004](#rule-04-004). A failing effect sets effect_range in flag-only mode. The action for invalid cells versus an entirely invalid column follows [04.001](#rule-04-001)–[04.002](#rule-04-002). | [`sanity_check`][src-qc-sanity_check] · [Column ranges](reference/columns.md) |
| <a id="rule-04-006" href="#rule-04-006">04.006</a> | P is zero or many rows share the minimum P | `check_sanity` warns when P = 0 and suggests MLOG10P. It separately warns when >1% of nonmissing P values equal a positive minimum. Both diagnostics are written to the log without a separate deletion step. | [`sanity_check`][src-qc-sanity_check] |
| <a id="rule-04-007" href="#rule-04-007">04.007</a> | INFO is unusually high or outside its numeric range | `check_sanity` logs a count and maximum for INFO > 1. Its nominal numeric range is [0, 2], with the tolerance in [04.004](#rule-04-004). For example, INFO = 1.3 warns and passes the default range check. Flag-only mode sets n_range for a failing value. | [`sanity_check`][src-qc-sanity_check] · [Column ranges](reference/columns.md) |
| <a id="rule-04-008" href="#rule-04-008">04.008</a> | A reported significance value disagrees with BETA/SE | `check_data_consistency` derives MLOG10P or P from BETA/SE when the corresponding column is available. MLOG10P uses isclose. For positive P pairs the first test accepts a symmetric fold change ≤ 1 + rtol, with an isclose fallback. Both rtol and atol default to 0.001. Read the discrepancy count in the log. | [`sanity_check`][src-qc-sanity_check] |
| <a id="rule-04-009" href="#rule-04-009">04.009</a> | N differs from N_CASE + N_CONTROL | `check_data_consistency` compares the three columns for equality, reports discrepant counts and a largest difference when available. The diagnostic uses SNPID when present and otherwise expects rsID to name a discrepant variant. This check does not recalculate N. | [`sanity_check`][src-qc-sanity_check] |
| <a id="rule-04-010" href="#rule-04-010">04.010</a> | A statistic is absent but can be derived | `fill_data` uses available inputs to derive requested columns (for example Z from BETA/SE, OR from BETA, or MAF from EAF). Only the requested columns are written: intermediates such as Z used for MLOG10P are dropped, OR_95L/OR_95U are separate targets, and existing columns are never removed. A non-integer DOF is used as given; a missing DOF gives a missing P. Inspect the requested output columns and the conversion log. | [Conversion guide](Conversion.md) |
| <a id="rule-04-011" href="#rule-04-011">04.011</a> | A value or status expression cannot select rows | `filter_value` requires a per-row boolean expression and treats null results as false. Referencing decoded status needs STATUS. `filter_status` needs a valid preset or conditions. Invalid requests raise an input or usage error. | [`filter`][src-ops-filter] |
| <a id="rule-04-012" href="#rule-04-012">04.012</a> | Region, flanking IDs or variant-kind inputs are unusable | `filter_region` takes one region or BED file. `filter_flanking` errors on requested IDs it cannot find, and raises InputError for a centre variant without CHR or POS; CHR is compared as chromosome numbers. Allele-based kinds need EA/NEA, and HapMap3 selection needs build 19 or 38. HapMap3 matching uses rsID where a row has one and falls back to CHR:POS per row when rsID is missing. Successful filters return the selected rows. | [`filter`][src-ops-filter] |
| <a id="rule-04-013" href="#rule-04-013">04.013</a> | Requested random sample is infeasible | `random_variants` accepts one of n or frac. Require 0 ≤ frac ≤ 1 and 0 ≤ n ≤ available rows. Invalid requests raise `UsageError`. | [`filter`][src-ops-filter] |
| <a id="rule-04-014" href="#rule-04-014">04.014</a> | A fill target already exists, is unknown or cannot be calculated | `fill_data` skips existing columns by default, including existing columns with missing cells. Use overwrite to recompute a target. Unknown target names raise UsageError. After iterative derivation the log lists targets it still could not produce. | [`fill`][src-qc-fill] |
| <a id="rule-04-015" href="#rule-04-015">04.015</a> | MAF is known but the effect-allele frequency is unknown | `fill_data(cols=["EAF"], ref_path=…)` uses a matched panel frequency to orient MAF; without `ref_path` it raises UsageError, and without CHR/POS/EA/NEA/MAF it raises InputError. Reference EA frequency ≥0.5 gives 1 − MAF, otherwise MAF. Inspect missing EAF on unmatched rows. | [`fill`][src-qc-fill] |
| <a id="rule-04-016" href="#rule-04-016">04.016</a> | No usable coordinates for density | `get_density` converts POS to numeric before sorting and computes density within chromosome on valid locations (text positions such as `"9000"` are counted by numeric order). In signal mode CHR on both sides is matched as chromosome numbers (`"1"`, `"chrX"`). In all-variants mode invalid locations retain missing DENSITY. With a separate signal list, unmatched locations retain the initialized zero. | [`density`][src-ops-density] |
| <a id="rule-04-017" href="#rule-04-017">04.017</a> | A variant lookup has no matching ID or allele pair | `search` tries available SNPID/rsID columns and recognized coordinate keys, accepting either allele order for a four-part key. It returns matching rows. A lookup with no matches returns an empty selection. | [`filter`][src-ops-filter] |
| <a id="rule-04-018" href="#rule-04-018">04.018</a> | A reference filter is used on the wrong species | Human-only reference operations validate species before using human HapMap3, HLA or LDSC resources. For export this applies when selecting the corresponding options. Inspect the operation's species error before choosing reference data. | [`analysis_ldsc`][src-sumstats-mixins-analysis_ldsc] · [`io`][src-sumstats-mixins-io] |
| <a id="rule-04-019" href="#rule-04-019">04.019</a> | MLOG10P is out of range or capped | `check_sanity` checks the nominal range [0, 99999] with the tolerance in [04.004](#rule-04-004) and p_range in flag-only mode. A maximum shared by >1% of nonmissing values generates a separate warning even when all values pass. | [`sanity_check`][src-qc-sanity_check] · [Column ranges](reference/columns.md) |
| <a id="rule-04-020" href="#rule-04-020">04.020</a> | EAF or MAF is outside its frequency range | `check_sanity` checks EAF against [0, 1]. MAF needs explicit selection in cols and its nominal range is [0, 0.5]. Use the tolerance in [04.004](#rule-04-004). The flag-only bit is eaf_range. | [`sanity_check`][src-qc-sanity_check] · [Column ranges](reference/columns.md) |
| <a id="rule-04-021" href="#rule-04-021">04.021</a> | An odds or hazard ratio or its confidence limit is invalid | `check_sanity` checks OR and HR against nominal [0, 100]. Their four CI limits OR_95L/U and HR_95L/U have nominal lower bound 0 and accept finite values above it, with the tolerance in [04.004](#rule-04-004). Flag-only mode sets effect_range. | [`sanity_check`][src-qc-sanity_check] · [Column ranges](reference/columns.md) |
| <a id="rule-04-022" href="#rule-04-022">04.022</a> | SE, CHISQ or F is out of range | `check_sanity` uses nominal [0, ∞) and the tolerance in [04.004](#rule-04-004) for SE, CHISQ and F. Positive infinity fails the strict upper comparison. Flag-only mode sets effect_range. | [`sanity_check`][src-qc-sanity_check] · [Column ranges](reference/columns.md) |
| <a id="rule-04-023" href="#rule-04-023">04.023</a> | Z or T exceeds its signed range | `check_sanity` checks Z against nominal [−9999, 9999] with the tolerance in [04.004](#rule-04-004). T requires explicit selection in cols and uses strict bounds (−99999, 99999) without tolerance. Flag-only mode sets effect_range. | [`sanity_check`][src-qc-sanity_check] · [Column ranges](reference/columns.md) |
| <a id="rule-04-024" href="#rule-04-024">04.024</a> | P and MLOG10P disagree | `check_data_consistency` compares P to 10 raised to −MLOG10P. For positive pairs it checks the fold ratio in both directions, then applies isclose to the remaining pairs with default rtol and atol of 0.001. It reports a discrepancy count and an example in the log without rewriting either column. | [`sanity_check`][src-qc-sanity_check] |

## 05 · Genome builds and harmonization {#group-05}

| Rule | What to look for | When it runs and what happens | Evidence |
| --- | --- | --- | --- |
| <a id="rule-05-001" href="#rule-05-001">05.001</a> | Genome build is unknown | `infer_build` counts CHR/POS matches against GRCh37 and GRCh38 HapMap3. More matches wins, fewer than 10,000 in the better panel triggers a low-confidence warning, and a tie returns unknown. Only unchecked/unknown row builds are filled when a build wins. | [`infer_build`][src-ops-infer_build] |
| <a id="rule-05-002" href="#rule-05-002">05.002</a> | A declared build is incompatible with the species | `set_build` normalizes recognized aliases, supports unknown and raises a usage error for an unsupported build. A recognized build is written to STATUS except for unmapped rows. Coordinates are not converted by this operation. | [`build`][src-qc-build] |
| <a id="rule-05-003" href="#rule-05-003">05.003</a> | A coordinate cannot be lifted to the target chromosome | `liftover` defaults to checking valid CHR/POS status. It chooses the highest-scoring chain block. Gaps, other-chromosome or alternate-contig hits fail. By default failed mappings are removed. With `remove=False`, failed attempts have missing coordinates and unmapped status. With no eligible rows the input build is preserved. | [Mapping rules](LiftOver.md#mapping-rules) |
| <a id="rule-05-004" href="#rule-05-004">05.004</a> | Converted and source coordinates coexist, or target positions coincide | `liftover` marks a mixed study build unknown while retaining per-row builds. Distinct sources landing on one target coordinate remain available and are counted in the log. | [Mapping rules](LiftOver.md#mapping-rules) |
| <a id="rule-05-005" href="#rule-05-005">05.005</a> | No FASTA sequence is available for the row | `harmonize` runs FASTA alignment only with ref_seq and the required columns. Missing/nonpositive POS or missing alleles skip comparison. An unloaded chromosome records no_ref. A loaded chromosome with neither direct nor reverse-complement match records not_on_ref. Both mismatch states survive the composite's remove option. | [Harmonization branch](HarmonizationDecisionTree.md#fasta-diagnostics) |
| <a id="rule-05-006" href="#rule-05-006">05.006</a> | Only one allele matches the FASTA directly | `check_ref` records match for NEA or flip for EA. In `harmonize` the correction step swaps EA/NEA and flips allele-specific statistics on the latter branch, recording match and the swapped flag. | [Harmonization branch](HarmonizationDecisionTree.md#fasta-alignment) |
| <a id="rule-05-007" href="#rule-05-007">05.007</a> | Only the reverse complement matches the FASTA | `check_ref` records rc or rc_flip. In `harmonize`, NEA-only RC match reverse-complements both alleles. EA-only RC match also swaps the pair and transforms the statistics. Inspect align, source and fixed. | [Harmonization branch](HarmonizationDecisionTree.md#fasta-alignment) |
| <a id="rule-05-008" href="#rule-05-008">05.008</a> | Both alleles match the FASTA | For unequal lengths `check_ref` records ambiguous for direct matches or rc_ambiguous for reverse-complement matches. For equal lengths a double match yields no new FASTA outcome. Inspect align before frequency inference. | [Harmonization branch](HarmonizationDecisionTree.md#fasta-alignment) |
| <a id="rule-05-009" href="#rule-05-009">05.009</a> | A swap changes effect sizes, uncertainty bounds, frequencies or counts | `flip_allele_stats` uses the existing STATUS and the reserved-column flip rules. It swaps EA/NEA and paired EAC/NEAC, negates BETA/Z/T, complements EAF, reverses DIRECTION signs, and inverts OR/HR. Paired CI bounds use opposite original bounds. An unpaired transformed bound can become missing. A reverse palindrome flips statistics once while retaining allele labels. | [Harmonization branch](HarmonizationDecisionTree.md#statistic-flips) · [`flip`][src-qc-flip] · [`headers`][src-schema-headers] |
| <a id="rule-05-010" href="#rule-05-010">05.010</a> | A panel record or its frequency is unusable | `infer_strand` / `harmonize(ref_infer=…)` matches position and allele pair in either order. Within a lookup chunk the first exact duplicate key wins. RAF is the panel frequency of EA: a record matched in swapped order (REF = EA, ALT = NEA) gives RAF = 1 − AF. Missing usable RAF can set not_in_panel/not_found. A multi-ALT record gives each ALT its own AF from the vector, and a `.` AF is missing. The default INFO field is AF. | [Harmonization branch](HarmonizationDecisionTree.md#vcf-candidate-lookup) |
| <a id="rule-05-011" href="#rule-05-011">05.011</a> | A non-palindromic SNP reaches strand inference | `infer_strand` writes strand=not_applicable for an eligible single-base pair, including when the panel lacks the variant. Existing align and panel states carry forward. | [Harmonization branch](HarmonizationDecisionTree.md#af-dispatch) |
| <a id="rule-05-012" href="#rule-05-012">05.012</a> | A palindrome is too common, unaligned or missing frequency | For A/T or C/G, study and reference MAF cutoffs default to 0.40 with a 1e−6 boundary allowance. High MAF writes maf_too_high. An unsuitable alignment can write blocked. Missing EAF yields no decision on the eligible branch. Missing RAF with EAF present writes not_in_panel/not_found. | [Harmonization branch](HarmonizationDecisionTree.md#palindromic-snps) |
| <a id="rule-05-013" href="#rule-05-013">05.013</a> | A palindrome's frequencies support the opposite strand | For eligible palindromes `infer_strand` compares distances of EAF to RAF (the panel frequency of EA, see [05.010](#rule-05-010)) and to 1 − RAF. Ties are forward. A smaller reverse distance records reverse. The correction pass flips statistics when eligible and sets strand_flipped. | [Harmonization branch](HarmonizationDecisionTree.md#palindromic-snps) |
| <a id="rule-05-014" href="#rule-05-014">05.014</a> | An ambiguous indel has one direct panel frequency | After eligibility and MAF checks, retain the current order when its distance is strictly below daf_tolerance (default 0.20). Otherwise try the swapped order against the same cutoff. If neither passes, retain ambiguous alignment and mark the panel found. | [Harmonization branch](HarmonizationDecisionTree.md#single-record-indels) |
| <a id="rule-05-015" href="#rule-05-015">05.015</a> | Both allele orders have an AF, or only the swapped record has one | `infer_strand` compares direct and swapped distances using the two records, subject to MAF gates. Ties favor the current order. With only the swapped record, its AF is the NEA frequency and only the swapped order is tested: a match swaps, otherwise the indel stays unresolved (the current order is never kept). The supported order sets panel concordant. A supported swap runs only on eligible allele states. | [Harmonization branch](HarmonizationDecisionTree.md#two-record-indels) |
| <a id="rule-05-016" href="#rule-05-016">05.016</a> | Effect frequency disagrees with a panel | `check_af` computes DAF from study EAF minus matched reference frequency. On comparable rows, absolute DAF ≤ daf_tolerance + 1e−6 is concordant, otherwise discordant (default tolerance 0.2). Default checking uses eligible coordinate status. Inspect DAF and STATUS.panel. | [`check_af`][src-harmonize-check_af] |
| <a id="rule-05-017" href="#rule-05-017">05.017</a> | A reference rsID is absent or needs replacing | `assign_rsid` and the harmonization rsID stage match eligible coordinates and alleles. Default empty mode fills missing IDs, invalid mode also clears malformed IDs, all mode reassigns existing eligible IDs. Inspect rsID and assigned/missing status. Supplying reference sequence or inference alongside the rsID VCF also triggers an ID rebuild. | [Harmonization branch](HarmonizationDecisionTree.md#rsid-assignment) |
| <a id="rule-05-018" href="#rule-05-018">05.018</a> | An rsID needs a reference position | `rsid_to_chrpos` uses the numeric suffix after the first two characters for its index lookup. An unparseable suffix bypasses the lookup. If all fail, it logs zero valid rsIDs and returns those rows without the temporary key. Missing reference inputs or an empty HDF5 reference directory fail the call. | [`rsid_to_chrpos`][src-harmonize-rsid_to_chrpos] · [`harmonize`][src-sumstats-mixins-harmonize] |
| <a id="rule-05-019" href="#rule-05-019">05.019</a> | Ancestry inference has no comparable variants | `infer_ancestry` requires a build and overlap with compatible alleles and valid EAF. Empty overlap or no defined population Fst raises an input error. Check the matched count and per-population comparison. | [`infer_ancestry`][src-analysis-infer_ancestry] |
| <a id="rule-05-020" href="#rule-05-020">05.020</a> | FASTA mismatch removal was explicitly requested | Standalone `check_ref(remove=True)` drops rows marked not_on_ref or rc_ambiguous. The FASTA pass inside `harmonize` retains its reference mismatches. Check the retained count separately from the number of sites lacking a reference chromosome. | [`check_ref`][src-harmonize-check_ref] |
| <a id="rule-05-021" href="#rule-05-021">05.021</a> | The reference supplies a missing frequency or annotation | `infer_af` fills missing EAF from the matched effect allele, restricting to coords_ok unless force=True. `annotate_sumstats` fills missing requested VCF fields, checks both allele orders and records ALLELE_FLIPPED for swapped matches. | [`harmonize`][src-sumstats-mixins-harmonize] |
| <a id="rule-05-022" href="#rule-05-022">05.022</a> | The requested chain or bridge cannot be used | `liftover(bridge_chain=True)` supports GRCh37 to GRCh38. Other directions raise UsageError. Failure to obtain the requested chain raises DependencyError. The log counts how many positions the optional bridge recovers. | [`liftover`][src-harmonize-liftover] |

## 06 · Phenotypes, samples and covariates {#group-06}

| Rule | What to look for | When it runs and what happens | Evidence |
| --- | --- | --- | --- |
| <a id="rule-06-001" href="#rule-06-001">06.001</a> | A sample ID is missing or repeated | `Phenotype.check_ids` returns the key, one-based data-row number and missing/duplicate reason. Construction and keyed joins require IID, or FID/IID when available, and reject incomplete or repeated keys. | [`samples`][src-schema-samples] · [`phenotype`][src-qc-phenotype] |
| <a id="rule-06-002" href="#rule-06-002">06.002</a> | Phenotype fields, missing codes or labels conflict | `Phenotype` requires existing, distinct non-ID fields with supported trait/covariate types. Declared missing codes are masked. Quantitative values must then be finite numeric, and binary values must map unambiguously to the two labels (default 0/1). Invalid input raises InputError. | [`phenotype`][src-schema-phenotype] |
| <a id="rule-06-003" href="#rule-06-003">06.003</a> | A covariate or genotype sample list cannot be joined uniquely | `add_covariates` left-joins selected fields. `select_samples(samples=…)` intersects the sample lists. Joining on IID alone requires uniqueness on both sides. Duplicate keys, repeated fields or absent requested fields raise InputError. | [`samples`][src-ops-samples] |
| <a id="rule-06-004" href="#rule-06-004">06.004</a> | Individuals lack the chosen outcome or covariates | `select_samples` drops incomplete rows after matching, recording input, matched and complete sample counts in history. `export_gwas` requires a nonempty complete sample, encodes internal binary 0/1 as PLINK 1/2 in the output, and writes each categorical covariate as 0/1 indicator columns `<field>_<level>` against the same reference level (first sorted level) that `residualize` uses. | [`phenotype`][src-phenotype-phenotype] |
| <a id="rule-06-005" href="#rule-06-005">06.005</a> | Field missingness or an outlier needs inspection | `qc` reports N, missing rate, unique values and type-specific summaries. `outliers` returns sample keys and observed values outside user-supplied inclusive ranges. Missing or inverted bounds raise InputError. These reports retain the cohort. | [`phenotype`][src-qc-phenotype] |
| <a id="rule-06-006" href="#rule-06-006">06.006</a> | Study source declarations or visits conflict | `PhenotypeStudy.from_tables/from_config` checks required fields, roles, source names, sample/visit keys and the visit date. Assembly counts matches and rows outside the participant roster. Conflicts and incomplete required dates raise InputError. | [`study`][src-phenotype-study] |
| <a id="rule-06-007" href="#rule-06-007">06.007</a> | Several equally recent visits qualify | `to_phenotype(rule="latest_complete")` selects complete rows at the latest date. A tie requires a unique tie-break key. Baseline selects its specified visit and mean aggregates observed values per quantitative trait with contributing counts/dates. | [`visits`][src-ops-visits] |
| <a id="rule-06-008" href="#rule-06-008">06.008</a> | A transformation has no observations, no variance or missing batch labels | `transform` raises InputError on no observations and on constant input for z-scoring. `median_center` subtracts the observed within-batch median per trait, leaving missing measurements or unknown groups missing and recording counts. | [`phenotype`][src-ops-phenotype] |
| <a id="rule-06-009" href="#rule-06-009">06.009</a> | Medication adjustment is undefined | `adjust_medication` accepts add, divide or exclude. Numeric corrections must be finite and a divisor positive. Unknown treatment gives missing outcome. Exclusion sets treated measurements missing. History records treated, untreated and unknown counts. | [`phenotype`][src-ops-phenotype] |
| <a id="rule-06-010" href="#rule-06-010">06.010</a> | OLS residualization is underdetermined | `residualize` fits complete records only, optionally by stratum. Insufficient individuals relative to fitted coefficients, nonfinite data or a rank-deficient design fails with InputError. The derived trait retains missingness for incomplete records. | [`phenotype`][src-ops-phenotype] · [`phenotype`][src-algorithm-core-phenotype] |
| <a id="rule-06-011" href="#rule-06-011">06.011</a> | PCA traits are constant, incomplete or linearly dependent | `phenotype.pca` / `Phenotype.pca` fits complete samples, requiring ≥2 such samples and ≥2 finite traits. A constant trait or requested component count outside 1 through numerical rank fails before scores are returned. | [`phenotype`][src-algorithm-core-phenotype] |
| <a id="rule-06-012" href="#rule-06-012">06.012</a> | Plot groups, samples or phenotype PC axes cannot be aligned | Phenotype plot methods require declared fields. Fitted PC axes must be distinct with complete scores and matching cohort keys, and variance fractions must be in [0, 1]. Missingness needs an individual. Correlation uses pairwise complete N and ≥2 quantitative fields. | [`phenotype`][src-phenotype-phenotype] |
| <a id="rule-06-013" href="#rule-06-013">06.013</a> | GWAS preparation receives conflicting adjustment options | `phenotype.prepare_gwas` requires distinct adjustment covariates, a declared categorical grouping field when stratifying, and a residualization or transform step to use that group. External PCs require both the source and distinct PC fields. Invalid requests raise UsageError. | [`phenotype`][src-api-phenotype] |
| <a id="rule-06-014" href="#rule-06-014">06.014</a> | A derived trait would overwrite an existing field | Phenotype transformation, residualization and medication adjustment validate the new column name. A collision or reserved ID name raises InputError before a derived table is returned. | [`phenotype`][src-phenotype-phenotype] |

## 07 · Genotypes, reference panels and LD {#group-07}

| Rule | What to look for | When it runs and what happens | Evidence |
| --- | --- | --- | --- |
| <a id="rule-07-001" href="#rule-07-001">07.001</a> | A PLINK prefix is ambiguous or a companion file is missing | `io.open_genotypes` resolves BED/BIM/FAM or PGEN/PVAR/PSAM. A conflicting explicit format, two possible filesets or missing components raises a usage/input error. Indexed reads require increasing unique integer indices in range. | [`plink`][src-io-formats-plink] |
| <a id="rule-07-002" href="#rule-07-002">07.002</a> | BGEN samples or probabilities are unreadable | On the BGEN path of `io.open_genotypes`, a supplied sample sidecar needs ID_2. Invalid genotype block dimensions, phase, precision or incomplete packed probabilities fail with InputError when decoded. | [`bgen`][src-io-bgen] |
| <a id="rule-07-003" href="#rule-07-003">07.003</a> | A matrix file is inconsistent with its declared layout | `io.read_ld` and matrix readers check square shape and variant count. Binary precision must be 4 or 8 bytes and size must fit the stated layout. Triangular text rows need the expected number of entries. Invalid matrices raise InputError. | [`matrix`][src-io-formats-matrix] |
| <a id="rule-07-004" href="#rule-07-004">07.004</a> | A locus or LD source cannot be matched | `calculate_ld_matrix` requires one reference source and unique sumstats IDs. Matching rejects duplicate reference keys. A precomputed bundle needs a supported coding and compatible build. A declared r² matrix cannot supply signed r. PLINK's returned ID order is checked before use. | [`ld_sources`][src-analysis-ld_sources] · [`ld_matrix`][src-analysis-ld_matrix] |
| <a id="rule-07-005" href="#rule-07-005">07.005</a> | An LD file list lacks paths or contains invalid variants | Locus fitters require a LOCUS or historical SNPID field, LD_R_MATRIX and LOCUS_SUMSTATS. Require nonempty IDs, distinct EA/NEA and unique SNPIDs in each nonempty locus table. Unreadable inputs raise InputError with locus/study context. | [`ld_validation`][src-analysis-ld_validation] |
| <a id="rule-07-006" href="#rule-07-006">07.006</a> | LD coding or order disagrees with sumstats | Fitters using a file list check supplied LD_STATISTIC=r, LD_ALLELE_CODING=ea and the exact ordered SNPID_LIST. Explicit conflicts raise InputError. Single-study SuSiE warns on missing legacy declarations. MultiSuSiE rejects them by default and accepts verified legacy inputs with assume_aligned_ld=True. | [`ld_validation`][src-analysis-ld_validation] |
| <a id="rule-07-007" href="#rule-07-007">07.007</a> | LD matrix is empty, nonfinite, asymmetric or wrongly scaled | Correlation validation requires an n × n matrix with n > 0. Signed r is in [−1, 1], r² in [0, 1], with absolute tolerance 1e−5 on bounds, symmetry and unit diagonal. Violations raise InputError before fitting. | [`ld_validation`][src-analysis-ld_validation] |
| <a id="rule-07-008" href="#rule-07-008">07.008</a> | LD contains missing entries | `fillldna=True` permits paired off-diagonal NaNs, replaces them by zero and logs the pair count. A missing diagonal, one-sided NaN, or missing values with filling disabled fails validation. | [`ld_validation`][src-analysis-ld_validation] |
| <a id="rule-07-009" href="#rule-07-009">07.009</a> | Multi-study LD inputs disagree at a locus | MultiSuSiE/MESuSiE check one ordered file-list row per input study, ordered SNPIDs, identical EA/NEA and matching CHR/POS when both are present. Finite BETA and finite positive SE are required. Errors identify the locus or study. | [`ld_validation`][src-analysis-ld_validation] |
| <a id="rule-07-010" href="#rule-07-010">07.010</a> | A VCF lookup has no LD matches or proxies | `get_ld_matrix_from_vcf` warns and returns an empty matrix for no matching variants. `get_proxy` uses strict RSQ > ld_threshold and can return an empty table. `extract_with_ld_proxy` searches for eligible replacements in the other study. | [`ld_proxy`][src-analysis-ld_proxy] · [`ld`][src-ops-ld] |
| <a id="rule-07-011" href="#rule-07-011">07.011</a> | A scoring file has ambiguous fields or invalid weights | `io.read_score` rejects conflicting headers, duplicate/missing columns, wrong row widths, incomplete harmonized position fields, invalid positions, missing effect alleles and nonfinite weights. Inspect the named field or row in InputError. | [`score`][src-io-score] |
| <a id="rule-07-012" href="#rule-07-012">07.012</a> | A PGS or GWAS Catalog download does not match its metadata | PGS downloads check accession, requested build, gzip header contents, required scoring fields and nonempty rows. Summary statistics downloads check nonempty files and verify MD5 when supplied. Invalid files fail verification before successful registration. | [`catalog_data`][src-reference-catalog_data] |
| <a id="rule-07-013" href="#rule-07-013">07.013</a> | Selected genotype samples cannot be identified uniquely | Select by IDs or indices on supported readers. Unknown or ambiguous IDs fail. A VariantCallBlock checks the dimensions of calls against its variant and sample tables and raises InputError on mismatch. | [`genomic`][src-schema-genomic] · [`genotypes`][src-io-formats-genotypes] |
| <a id="rule-07-014" href="#rule-07-014">07.014</a> | A signed PLINK LD matrix has no allele coding or its IDs disagree with metadata | The PLINK LD reader requires ref or major coding for signed LD, unique IDs in the order file and metadata, and metadata for every ordered variant. It raises InputError on disagreement. | [`ld`][src-io-formats-ld] |
| <a id="rule-07-015" href="#rule-07-015">07.015</a> | A reference VCF cannot be indexed for rsID lookup | `process_vcf_to_hfd5` requires bcftools and an indexed VCF (.tbi or .csi). The indexed conversion path raises RuntimeError if either prerequisite is missing. | [`process_h5`][src-analysis-process_h5] |
| <a id="rule-07-016" href="#rule-07-016">07.016</a> | Declared species or build conflicts with reference contigs | Genomic readers retain metadata sources, normalize declarations and compare any versioned RefSeq evidence. Conflicting known species/builds or incompatible contigs raise InputError. Ambiguous evidence can leave build unresolved. | [`genomic`][src-schema-genomic] |
| <a id="rule-07-017" href="#rule-07-017">07.017</a> | Multi-study LD sources lack a corresponding study or variant map | `calculate_ld_matrix_multi` requires one compatible source per study and matched genome builds. A bundle conflicts with separate sources. Each precomputed LD matrix needs its ordered map. Duplicate SNPIDs and missing required columns are rejected. | [`match_ldmatrix`][src-analysis-match_ldmatrix] |

## 08 · Multiple studies {#group-08}

| Rule | What to look for | When it runs and what happens | Evidence |
| --- | --- | --- | --- |
| <a id="rule-08-001" href="#rule-08-001">08.001</a> | Inputs do not identify a valid set of studies | `SumstatsMulti` requires ≥2 Sumstats objects, one unique supplied name per study and at most one observed TRAIT in each. Pairwise methods require exactly two studies. A one-based study index must fall within 1…n. | [`multi`][src-sumstats-multi] |
| <a id="rule-08-002" href="#rule-08-002">08.002</a> | A variant is absent, incomplete or has different alleles in another study | `multi.merge` matches CHR/POS plus unordered allele pair. CHR/POS columns are required. Text CHR in an unchecked study (`X`, `chr1`) is mapped to chromosome numbers as `fix_chr` does. Incomplete keys stay study-specific. Default union leaves unavailable study values missing. Intersection keeps variants in all studies and can return zero rows. Different pairs at the same site remain distinct. | [`merge`][src-ops-merge] |
| <a id="rule-08-003" href="#rule-08-003">08.003</a> | Matching study records have reversed allele order | Merge adopts the order from the first study carrying the variant, aligns later studies' effects and frequencies to it and fills derivable statistics. Check shared alleles and suffixed statistics. Missing studies retain missing values in the wide table. | [`merge`][src-ops-merge] |
| <a id="rule-08-004" href="#rule-08-004">08.004</a> | Studies disagree about build or reference panel | `SumstatsMulti` uses unknown build for conflicting known builds. Multi-study LD calculation requires a common build. Automatic single-panel selection fails when studies need different references. | [`multi`][src-sumstats-multi] · [`analysis`][src-sumstats-multi_mixins-analysis] |
| <a id="rule-08-005" href="#rule-08-005">08.005</a> | A template requires allele alignment | `align_to_template` matches by CHR/POS and allele set, aligns to the template's allele order and updates supported effect fields. Check the matched count and resulting alleles. | [`merge`][src-ops-merge] |
| <a id="rule-08-006" href="#rule-08-006">08.006</a> | Multi-study loading receives a mixture of containers and input files | `load_multi` accepts a single multi-study GSF, or at least two single-study files. It rejects a missing file, a multi-study GSF mixed with other inputs, and a different number of supplied names and files. | [`io`][src-api-io] |

## 09 · Analysis-specific checks {#group-09}

| Rule | What to look for | When it runs and what happens | Evidence |
| --- | --- | --- | --- |
| <a id="rule-09-001" href="#rule-09-001">09.001</a> | A study has an unusable effect or sample size at a meta-analysis variant | `run_meta_analysis` requires finite BETA, finite positive SE and observed N and EAF per contributing study. An ineligible contribution gets “?” in DIRECTION and contributes no weight. Eligible studies still contribute to that variant. No usable weight gives missing SE. | [`meta`][src-ops-meta] |
| <a id="rule-09-002" href="#rule-09-002">09.002</a> | An MR instrument is unpaired or invalid | `run_two_sample_mr` normalizes SNPIDs and allele case. It excludes blank IDs, identical or unsupported alleles, zero exposure BETA, nonfinite effects and nonpositive/nonfinite SE in either study. Valid allele tokens are A/C/G/T sequences or D/I. Inspect the excluded count. | [`two_sample_mr`][src-analysis-two_sample_mr] |
| <a id="rule-09-003" href="#rule-09-003">09.003</a> | MR instrument strength is unavailable or insufficient | MR requires finite F > f_check (default 10) and 0 ≤ SNPR2 < 1. It keeps the first eligible row per normalized SNPID and logs duplicates. No usable instrument returns an empty result dictionary. Binary-exposure F filtering requires positive case/control counts and prevalence in (0, 1). | [`two_sample_mr`][src-analysis-two_sample_mr] |
| <a id="rule-09-004" href="#rule-09-004">09.004</a> | A fine-mapping call lacks its locus or input files | `run_abf_finemapping` requires BETA and SE and one region or set of flanking IDs for the object method. Variants with non-finite BETA or SE ≤ 0 are excluded with a warning (PIP missing, CREDIBLE_SET False); an empty or all-invalid locus raises InputError, and `w` must be positive (UsageError). `run_susie_rss` requires a supplied or previously calculated LD file list. Invalid file-list data fail during preflight ([07.005](#rule-07-005)–[07.008](#rule-07-008)). | [`analysis_finemap`][src-sumstats-mixins-analysis_finemap] · [`ops`][src-sumstats-mixins-ops] |
| <a id="rule-09-005" href="#rule-09-005">09.005</a> | A Python SuSiE fit fails or fails to converge | `run_susie_rss` logs a fitter ValueError and continues to the next locus. A nonconverged fit emits a warning and still yields results. Check locus logs alongside PIPs and credible sets. | [`susie`][src-analysis-susie] |
| <a id="rule-09-006" href="#rule-09-006">09.006</a> | An ancestry-specific fine-mapping sample size is unusable | MESuSiE and MultiSuSiE require a finite size >2 for each study, supplied or derived from N. Invalid study counts/sizes or inconsistent variant axes fail before the locus fit. | [`multisusie`][src-analysis-multisusie] · [`mesusie`][src-analysis-r-mesusie] |
| <a id="rule-09-007" href="#rule-09-007">09.007</a> | A credible-set result has no usable coordinates or membership | `read_pipcs` merges coordinates when CHR is missing and runs CHR/POS cleanup with removal. `get_cs_lead` keeps positive credible-set indices and the largest PIP per STUDY, LOCUS and set index. | [`pipcs`][src-analysis-pipcs] · [`susie`][src-analysis-r-susie] |
| <a id="rule-09-008" href="#rule-09-008">09.008</a> | LDSC munging finds invalid P, poor imputation or rare variants | When the LDSC munging path is requested, available P must satisfy 0 < P ≤ 1, INFO ≥ 0.9 and folded allele frequency >0.01 by default. The log gives counts per filter. Munging can remove strand-ambiguous SNPs, HLA and sex chromosomes. | [`ldsc`][src-analysis-ldsc] |
| <a id="rule-09-009" href="#rule-09-009">09.009</a> | LDSC lacks usable sample sizes or a signed statistic | Munging on N keeps N ≥ its 90th percentile / 1.5 unless an explicit cutoff is supplied. The LDSC Z preparation needs Z or BETA/SE on paths that call it. Cross-trait analysis requires the right number of trait names, and automatic LD scores require compatible ancestry. | [`ldsc`][src-analysis-ldsc] |
| <a id="rule-09-010" href="#rule-09-010">09.010</a> | Genomic SEM cannot construct covariance or fit the requested model | `estimate_gcov_by_ldsc` needs rsID, per-study Z or BETA/SE, N or supplied sizes, and L2 in LD scores. Nonpositive h² yields a warning and unavailable genetic correlations. `fit_sem` and `run_sem_gwas` require a covariance structure and valid model variables. | [`genomicsem`][src-analysis-genomicsem] |
| <a id="rule-09-011" href="#rule-09-011">09.011</a> | No variant has all inputs for SEM GWAS | `run_sem_gwas` needs EAF, effect inputs appropriate to each trait type and variants present across studies above its MAF filter. Empty eligibility raises InputError. An absent SNP regression or unknown target parameter also fails. | [`genomicsem`][src-analysis-genomicsem] |
| <a id="rule-09-012" href="#rule-09-012">09.012</a> | Candidate loci lack usable significance or coordinates | `get_lead` takes P ≤ sig_level or MLOG10P ≥ −log10(sig_level), default 5e−8. It warns and omits significant rows with missing numeric coordinates. No qualifying rows returns an empty table. Winner's-curse correction requires BETA/SE. `get_top` requires its requested ranking column. | [`signals`][src-ops-signals] |
| <a id="rule-09-013" href="#rule-09-013">09.013</a> | A gene, known locus or variant set cannot be identified | `annotate_genes` needs a supported build for built-in annotations. `check_cis` needs GENE/CHR/START/END in its reference and a shared grouping key. `check_novel_set/check_cs_overlap` require variant and set identifiers. Missing requirements raise InputError. | [`signals`][src-ops-signals] |
| <a id="rule-09-014" href="#rule-09-014">09.014</a> | Novelty or Catalog comparison has no usable reference | `get_novel` needs known loci or a valid EFO reference and compatible grouping fields. Catalog comparisons require GRCh37/38 and usable coordinate pairs. Empty reference coordinates raise InputError. | [`novel`][src-analysis-novel] |
| <a id="rule-09-015" href="#rule-09-015">09.015</a> | No clumps could be read for a chromosome | `clump`/`clump_multi` log missing or unreadable chromosome outputs and collect readable clumps. With no successful clumps, the filtered summary statistics and `clump` table are empty. Inspect the PLINK log for each chromosome. | [`clumping`][src-analysis-clumping] |
| <a id="rule-09-016" href="#rule-09-016">09.016</a> | Coloc has no paired data or sample sizes | The Python `run_coloc_abf` wrapper logs and skips a locus without a variant observed in both studies. `run_coloc_susie` needs two sample sizes (supplied or available via N) and a validated LD file list. See [07.005](#rule-07-005)–[07.008](#rule-07-008) for preflight failures. | [`coloc`][src-analysis-coloc] |
| <a id="rule-09-017" href="#rule-09-017">09.017</a> | CC-GWAS cannot derive a required model parameter | `run_ccgwas` checks explicit model parameters and those derivable from supplied prevalences and LDSC results. The wrapper raises ValueError listing missing parameters before running the model. | [`ccgwas`][src-analysis-r-ccgwas] |
| <a id="rule-09-018" href="#rule-09-018">09.018</a> | An ancestry-axis meta-regression lacks usable cohort frequencies | `run_meta_regression` (MR-MEGA) uses cohort EAFs to estimate ancestry axes and fits variants using contributing cohorts. Its MAF screen for the distance calculation uses strict min_maf < EAF < 1 − min_maf across cohorts. Inspect the distance/axis log and the number of contributing cohorts. | [`mrmega`][src-extension-mrmega-mrmega] |
| <a id="rule-09-019" href="#rule-09-019">09.019</a> | A score model cannot be matched to target genotypes | `calculate_prs` needs exactly one target source, CHR, EA, a matching ID or POS, and finite BETA (nonnegative SE for uncertainty). It counts missing, unmatched and ambiguous rows, warns on partial scoring, and fails for no matches or an unexpected PLINK scored count. | [`prs`][src-analysis-prs] |
| <a id="rule-09-020" href="#rule-09-020">09.020</a> | A Catalog score is incompatible with the target | `score_pgs` requires a resolved, matching build, a consistent declared row count and an additive model with supported alleles. Strict matching rejects incomplete matches. With partial matching enabled it warns on omissions and still requires a match. | [`pgs`][src-analysis-pgs] |
| <a id="rule-09-021" href="#rule-09-021">09.021</a> | PRS-CS lacks a suitable reference or GWAS sample size | `run_prscs` requires a reference directory with 1kg or ukbb in its name, a positive supplied or inferred sample size, and chromosomes 1–22. Missing expected per-chromosome output after the run raises OpError. | [`prscs`][src-analysis-prscs] |
| <a id="rule-09-022" href="#rule-09-022">09.022</a> | Chromosome-specific individual scores cannot be combined | `read_prs` rejects repeated files, inconsistent sample keys/score columns, negative denominators or averages without a usable denominator for combining. It aligns by sample key and aggregates sums across chromosomes. | [`prs`][src-io-prs] |
| <a id="rule-09-023" href="#rule-09-023">09.023</a> | PRS evaluation has unusable traits, scores or quantiles | `evaluate_prs` matches participants, then uses one complete sample per trait across requested scores and covariates. Infinite inputs, an unidentifiable case class, constant score or repeated quantile cutpoints can fail evaluation. Quantile probabilities must increase from 0 to 1 and the reference group must exist. | [`prs_evaluation`][src-analysis-prs_evaluation] |
| <a id="rule-09-024" href="#rule-09-024">09.024</a> | Effective sample size or per-SNP R² cannot be calculated | `get_ess` needs case/control counts unless a value is supplied; a supplied value must be finite and > 0 (UsageError), and a zero count gives N_EFF 0. `get_per_snp_r2` requires BETA and EAF, plus N for `adjusted=True` and SE and N for `estimate_var_y=True` (InputError). Binary mode also requires complete case/control counts and prevalence. Absent inputs give InputError or UsageError. Look for N_EFF or SNPR2 in the returned table. | [`h2`][src-ops-h2] · [`ess`][src-ops-ess] |
| <a id="rule-09-025" href="#rule-09-025">09.025</a> | There are no variants or no statistic for genomic inflation | `get_gc` searches P, Z, CHISQ and MLOG10P in automatic mode. It logs and returns NaN if none exists or no rows remain after chromosome selection. An unknown `mode` or a `level` outside (0, 1) raises UsageError; a missing column for an explicit mode, or `include_xymt=False` without CHR, raises InputError. | [`gc`][src-ops-gc] |
| <a id="rule-09-026" href="#rule-09-026">09.026</a> | A simulation has no variants, invalid causal inputs or unstable statistics | Region/global simulation needs eligible variants and trait-specific sample sizes. Explicit causal indices must be in range and match the effect-vector length. Too few eligible causal candidates can reduce the requested count with a warning. Nonfinite simulated Z values are counted and replaced by zero on that path. | [`simulate_variants`][src-ops-simulate_variants] |
| <a id="rule-09-027" href="#rule-09-027">09.027</a> | Gene-level analysis loses rows or the external command fails | `run_magma` drops incomplete records before writing SNP-location and P/N files. MAGMA and scDRS wrappers log external command failures. Check the log and expected output files. | [`magma`][src-analysis-magma] · [`scdrs`][src-analysis-scdrs] |
| <a id="rule-09-028" href="#rule-09-028">09.028</a> | Catalog associations lack verifiable effect orientation | With alignment evidence, Catalog association helpers require GRCh38 input and a valid evidence TSV. Duplicate or malformed evidence rows raise InputError. Unsupported effect models or missing evidence receive a reason instead of an aligned effect. | [`gwascatalog_effects`][src-analysis-gwascatalog_effects] |
| <a id="rule-09-029" href="#rule-09-029">09.029</a> | HyPrColoc lacks complete per-study effects | `run_hyprcoloc` stages per-locus SNPID, BETA and SE after dropping rows missing a selected study value. It warns if it cannot read a locus output. Inspect the per-locus table and combined results. | [`hyprcoloc`][src-analysis-r-hyprcoloc] |
| <a id="rule-09-030" href="#rule-09-030">09.030</a> | A power calculation has invalid model inputs | `get_power/get_beta` reject nonfinite values, nonpositive required sizes, invalid probability inputs or additive genotype risks outside [0, 1]. A power contour also needs increasing ranges and at least two grid points. The wrapper reports an InputError. | [`power`][src-algorithm-core-power] |
| <a id="rule-09-031" href="#rule-09-031">09.031</a> | Observed-scale heritability cannot be transformed | `h2_obs_to_liab` checks that population prevalence and sample case fraction are strictly between zero and one. Invalid values raise ValueError at the calculation boundary. When both proportions are NaN, the helper returns the observed estimate. | [`h2`][src-algorithm-core-h2] |
| <a id="rule-09-032" href="#rule-09-032">09.032</a> | Catalog records are empty or pagination changes | The Catalog client checks paginated collections for missing pages, inconsistent totals and incomplete responses. An unverifiable required collection raises NetworkError. A completed variant association lookup with zero associations returns an empty outcome (a pair of None values from the lookup helper). | [`client`][src-reference-gwascatalog-client] · [`phewas`][src-analysis-phewas] |
| <a id="rule-09-033" href="#rule-09-033">09.033</a> | A Python SuSiE input is numerically unusable | The fitter checks effect/SE vectors, LD dimensions and any prior-weight vector. Missing effects, nonpositive SE, or weights with the wrong length or no positive element raise ValueError in the fitter. The single-study Python wrapper handles a fit ValueError per locus ([09.005](#rule-09-005)). | [`susie`][src-algorithm-finemapping-susie] |
| <a id="rule-09-034" href="#rule-09-034">09.034</a> | Coloc datasets cannot define comparable traits | The Python coloc calculation checks for missing beta/varbeta, matching SNPs, supported trait type and, for quantitative traits, sdY or MAF and N to estimate it. In the Python per-locus wrapper a failed fit is logged and skipped. | [`coloc`][src-algorithm-finemapping-coloc] |
| <a id="rule-09-035" href="#rule-09-035">09.035</a> | A PRS model cannot be estimated on the complete sample | A constant outcome, rank-deficient design, no residual degrees of freedom or complete separation in a binary fit can prevent estimation. Main-model failure is reported with the trait name. Failed quantile contrast fits have their own EFFECT_STATUS in the returned quantile table. | [`prs`][src-algorithm-core-prs] · [`prs_evaluation`][src-analysis-prs_evaluation] |
| <a id="rule-09-036" href="#rule-09-036">09.036</a> | MR-MEGA's selected ancestry markers are unavailable | When none of the explicitly selected SNPIDs occur, the log warns and uses default selection. If no marker meets its default all-cohort MAF and coordinate screen, the implementation falls back to variants with EAF observed in every cohort. | [`mrmega`][src-extension-mrmega-mrmega] |
| <a id="rule-09-037" href="#rule-09-037">09.037</a> | One study lacks Z or has missing N during LDSC input conversion | The shared LDSC column conversion fills missing N using that column's median, casts N to integer, and creates Z from BETA/SE when Z is absent. Without either source of Z it raises ValueError. Read the converted columns alongside any preceding munging counts. | [`ldsc`][src-analysis-ldsc] |
| <a id="rule-09-038" href="#rule-09-038">09.038</a> | An external results log is incomplete | `read_ldsc` handles a short h² statistics block by filling fields with NA. `read_greml` and `read_popcorn` skip files on read or missing-token errors. Check the filenames represented in the parsed table. | [`ldsc_results`][src-io-formats-ldsc_results] |
| <a id="rule-09-039" href="#rule-09-039">09.039</a> | MTAG cannot be supplied with the per-study statistics | `run_mtag` stages Z, P, EAF and N for each study, along with the shared identifiers, coordinates and alleles. A missing selected input column fails table preparation. The wrapper logs the external process output and returns staging paths/prefix. | [`mtag`][src-analysis-mtag] |

## 10 · Plots, reports, pipelines and export {#group-10}

| Rule | What to look for | When it runs and what happens | Evidence |
| --- | --- | --- | --- |
| <a id="rule-10-001" href="#rule-10-001">10.001</a> | Genome-wide or regional association points cannot be drawn | Association plot preparation requires P or MLOG10P when significance is needed. Regional plotting raises InputError if no valid value remains or a requested lead is absent. SNP-density plotting fails with no valid CHR/POS. These checks operate on the plotted subset. | [`region`][src-viz-prepare-region] · [`snp_density`][src-viz-plots-snp_density] |
| <a id="rule-10-002" href="#rule-10-002">10.002</a> | A multi-study figure has the wrong number of studies | `plot_miami` requires exactly two studies. `plot_stacked` needs at least two, a label per study if supplied, and compatible counts for genotype references. An invalid count raises UsageError. | [`miami`][src-viz-plots-miami] · [`stacked`][src-viz-plots-stacked] |
| <a id="rule-10-003" href="#rule-10-003">10.003</a> | No valid effect estimate remains to plot | Effect plots require usable BETA and SE, with a maximum of 100 variants in the effect-table preparer. Forest plots require at least one study with effect and SE. Missing required columns or empty eligible data raises InputError. | [`effect`][src-viz-prepare-effect] · [`forest`][src-viz-prepare-forest] |
| <a id="rule-10-004" href="#rule-10-004">10.004</a> | PIP rows cannot be assigned to one plotted locus | `plot_pipcs` checks columns, region and locus selections. An absent LOCUS column for a requested locus, no selected rows, or multiple chromosomes without a selector raises InputError. | [`credible_sets`][src-viz-prepare-credible_sets] |
| <a id="rule-10-005" href="#rule-10-005">10.005</a> | A heatmap or association table lacks coordinates or values | `plot_gwheatmap` needs the association and reference coordinates and a usable numeric row. `plot_rg` requires trait pairs with a P value and matching axis traits for an upper triangle. `plot_associations` needs an observed value in its requested field. | [`gwheatmap`][src-viz-prepare-gwheatmap] · [`rg`][src-viz-prepare-rg] · [`associations`][src-viz-prepare-associations] |
| <a id="rule-10-006" href="#rule-10-006">10.006</a> | A panel, track or LD block has incompatible dimensions | `plot_panels` requires at least one panel. LD blocks require an n × n matrix for n positions. Feature tracks accept GTF, BED or bigBed, and a requested BEDPE score column must exist. Input errors occur during figure preparation. | [`ld_block`][src-viz-prepare-ld_block] · [`panels`][src-viz-plots-panels] · [`tracks`][src-viz-prepare-tracks] |
| <a id="rule-10-007" href="#rule-10-007">10.007</a> | A Sankey stage is missing | `plot_sankey` needs at least two stage columns and one label per stage when supplied. It raises InputError if no rows remain after missing stages are dropped. A requested weight must name an existing column. | [`sankey`][src-viz-plots-sankey] |
| <a id="rule-10-008" href="#rule-10-008">10.008</a> | A power or trumpet plot lacks study parameters | Binary trumpets require case/control counts and population prevalence, quantitative trumpets need n or N. Power curves reject empty parameter lists or more than one varying curve parameter. Invalid limits or inputs stop figure creation. | [`trumpet`][src-viz-plots-trumpet] · [`power`][src-viz-prepare-power] |
| <a id="rule-10-009" href="#rule-10-009">10.009</a> | Individual-score plot data are incompatible | PRS distribution needs finite scores. ROC points must run in order from (0,0) to (1,1) and agree with AUC. Quantile comparisons require matching groups/reference boundaries. Comparison plots reject an empty set of finite metrics. | [`prs`][src-viz-plots-prs] |
| <a id="rule-10-010" href="#rule-10-010">10.010</a> | A QC report is only partly produced | `report` applies basic QC to its input study before selecting leads. Failed regional plots can be listed in regional_plot_errors while the report is still written. If PDF conversion is unavailable, inspect the returned report path for HTML. | [Report guide](QC_Report.md) |
| <a id="rule-10-011" href="#rule-10-011">10.011</a> | A pipeline's declarations, parameters or study counts conflict | `gwaslab-agent run` rejects unknown keys/variables/operations, missing inputs, invalid step definitions and incompatible input kinds during parsing or preflight. Multi-study steps require the specified study count or a multi-study GSF. | [`spec`][src-pipeline-spec] · [`runner`][src-pipeline-runner] |
| <a id="rule-10-012" href="#rule-10-012">10.012</a> | A pipeline step fails, or its saved state has different inputs | The runner records an error state and re-raises the failing step. Resume refuses a different pipeline or inputs. Inspect the run record for completed steps, outputs and the failing operation. | [`runner`][src-pipeline-runner] |
| <a id="rule-10-013" href="#rule-10-013">10.013</a> | An output format is incompatible with the data | `save` requires an output format. VCF export needs build 19 or 38 for its contig headers. Optional HLA or HapMap3 filters require a human study. SSF exports always run the post-write check in [10.020](#rule-10-020). | [`export`][src-io-sumstats-export] · [`io`][src-sumstats-mixins-io] |
| <a id="rule-10-014" href="#rule-10-014">10.014</a> | A GSF file or filter is unusable | `load_gsf` / GSF loading requires an existing path and a parseable supported filter. GSF read errors include file context. Loading a single-study GSF as a multi-study file raises InputError. | [`gsf`][src-io-sumstats-gsf] · [`multi`][src-sumstats-multi] |
| <a id="rule-10-015" href="#rule-10-015">10.015</a> | A plot requests annotations, frequencies or cytobands that are missing | `plot_daf` needs DAF. Plot label preparation rejects unknown annotation columns or annotation options without a label source. Phenogram plotting requires a valid group/shape/color field and either supported built-in cytobands or an explicit cytoband file. | [`viz`][src-sumstats-mixins-viz] · [`labels`][src-viz-prepare-labels] |
| <a id="rule-10-016" href="#rule-10-016">10.016</a> | A reader needs a record of what was checked | `lookup_status` decodes each distinct STATUS with count and percentage. `history` and `check_sumstats_qc_status` expose recorded operations and substeps. These summaries read previous results. They do not run the original checks again. | [`meta`][src-sumstats-meta] · [`qc`][src-sumstats-mixins-qc] |
| <a id="rule-10-017" href="#rule-10-017">10.017</a> | P is zero, a point is missing, or a plot would draw a duplicate | Shared plot preparation draws positive infinite significance at the largest finite plotted value (or its fallback), omits unusable y and required coordinates, and can draw repeated CHR/POS/EA/NEA once. Counts are reported in plot notes. The input table retains those rows. | [`variants`][src-viz-prepare-variants] |
| <a id="rule-10-018" href="#rule-10-018">10.018</a> | The built-in QC pipeline drops more rows than a direct basic check | `gwaslab-agent run qc-standard` defaults its remove parameter to true and passes it to both remove and remove_dup. Setting it false disables those two options. Position bounds and the numeric sanity stage still apply. The checkpoint and saved GSF contain the surviving rows. | [Pipeline steps](reference/pipelines.md#qc-standard) |
| <a id="rule-10-019" href="#rule-10-019">10.019</a> | A regional track has an invalid interval or a malformed map | A regional bigWig read requires both endpoints, start < end and an available chromosome. The recombination map reader needs Position(bp) and Rate(cM/Mb). The built-in cytoband path supports builds 19/38, and custom cytoband tables need five columns. | [`bigwig_bigbed`][src-io-formats-bigwig_bigbed] · [`regional`][src-io-formats-regional] · [`tracks`][src-io-formats-tracks] |
| <a id="rule-10-020" href="#rule-10-020">10.020</a> | An SSF file has been written but fails validation | `save(fmt="ssf", …)` runs the built-in check after writing the file, or uses the specified gwas-ssf executable. Inspect warnings and the returned file path. A standalone `validate_ssf` call against the same file raises InputError on rejection. | [`io`][src-sumstats-mixins-io] · [`validate_ssf`][src-analysis-validate_ssf] |
| <a id="rule-10-021" href="#rule-10-021">10.021</a> | Allele pairs disagree in an effect comparison | `plot_compare_effect` requires SNPID, EA, NEA, BETA and SE in each study. It drops and counts pairs that match in neither order. A swapped pair negates study 2 BETA and complements its EAF when present. Inspect the plot-preparation log. | [`compare`][src-viz-prepare-compare] |
| <a id="rule-10-022" href="#rule-10-022">10.022</a> | An allele frequency is missing from a comparison | `plot_compare_af` requires EAF columns for both studies in the merged table. A missing column raises InputError with the missing names. `plot_daf` on a single study requires the previously computed DAF column. | [`viz`][src-sumstats-multi_mixins-viz] · [`viz`][src-sumstats-mixins-viz] |

## Operation index {#operation-index}

Names such as `io.load` identify registered operations. Follow each name for the Python entry point, CLI command, required columns and parameters. For example, the Python call for `io.load` is `gl.load(...)`. A declared column requirement on a study object uses [01.001](#rule-01-001). A rule range includes both endpoints. Composite operations can also call an individual operation with different defaults as described in the checklist.


### `analysis` operations

| Entry point | Checklist rules or purpose |
| --- | --- |
| [`calculate_ld_matrix`](reference/analysis.md#analysiscalculate_ld_matrix) | [07.004](#rule-07-004), [07.007](#rule-07-007) |
| [`calculate_ld_matrix_multi`](reference/analysis.md#analysiscalculate_ld_matrix_multi) | [07.004](#rule-07-004), [07.007](#rule-07-007), [07.017](#rule-07-017), [08.004](#rule-08-004) |
| [`calculate_prs`](reference/analysis.md#analysiscalculate_prs) | [09.019](#rule-09-019), [09.022](#rule-09-022) |
| [`clump`](reference/analysis.md#analysisclump), [`clump_multi`](reference/analysis.md#analysisclump_multi) | [07.001](#rule-07-001), [09.015](#rule-09-015) |
| [`estimate_gcov_by_ldsc`](reference/analysis.md#analysisestimate_gcov_by_ldsc), [`fit_sem`](reference/analysis.md#analysisfit_sem) | [09.010](#rule-09-010) |
| [`estimate_h2_by_ldsc`](reference/analysis.md#analysisestimate_h2_by_ldsc) | [04.018](#rule-04-018), [09.008](#rule-09-008)–[09.009](#rule-09-009), [09.037](#rule-09-037) |
| [`estimate_h2_cts_by_ldsc`](reference/analysis.md#analysisestimate_h2_cts_by_ldsc), [`estimate_partitioned_h2_by_ldsc`](reference/analysis.md#analysisestimate_partitioned_h2_by_ldsc), [`estimate_rg_by_ldsc`](reference/analysis.md#analysisestimate_rg_by_ldsc) | [04.018](#rule-04-018), [09.009](#rule-09-009), [09.037](#rule-09-037) |
| [`evaluate_prs`](reference/analysis.md#analysisevaluate_prs) | [06.003](#rule-06-003), [09.023](#rule-09-023), [09.035](#rule-09-035) |
| [`extract_ld_matrix`](reference/analysis.md#analysisextract_ld_matrix) | [07.003](#rule-07-003), [07.004](#rule-07-004), [07.014](#rule-07-014) |
| [`get_proxy`](reference/analysis.md#analysisget_proxy), [`extract_with_ld_proxy`](reference/analysis.md#analysisextract_with_ld_proxy) | [07.010](#rule-07-010) |
| [`get_associations`](reference/analysis.md#analysisget_associations), [`gwascatalog_trait`](reference/analysis.md#analysisgwascatalog_trait) | [09.028](#rule-09-028), [09.032](#rule-09-032) |
| [`get_cs_lead`](reference/analysis.md#analysisget_cs_lead) | [09.007](#rule-09-007) |
| [`get_novel`](reference/analysis.md#analysisget_novel) | [09.014](#rule-09-014) |
| [`infer_ancestry`](reference/analysis.md#analysisinfer_ancestry) | [05.019](#rule-05-019) |
| [`process_vcf_to_hfd5`](reference/analysis.md#analysisprocess_vcf_to_hfd5) | [07.015](#rule-07-015) |
| [`run_ccgwas`](reference/analysis.md#analysisrun_ccgwas) | [09.017](#rule-09-017) |
| [`run_mtag`](reference/analysis.md#analysisrun_mtag) | [09.039](#rule-09-039) |
| [`run_coloc_abf`](reference/analysis.md#analysisrun_coloc_abf) | [09.016](#rule-09-016), [09.034](#rule-09-034) |
| [`run_coloc_susie`](reference/analysis.md#analysisrun_coloc_susie) | [07.005](#rule-07-005)–[07.008](#rule-07-008), [09.016](#rule-09-016), [09.034](#rule-09-034) |
| [`run_hyprcoloc`](reference/analysis.md#analysisrun_hyprcoloc) | [09.029](#rule-09-029) |
| [`run_magma`](reference/analysis.md#analysisrun_magma), [`run_scdrs`](reference/analysis.md#analysisrun_scdrs) | [09.027](#rule-09-027) |
| [`run_mesusie`](reference/analysis.md#analysisrun_mesusie), [`run_multisusie_rss`](reference/analysis.md#analysisrun_multisusie_rss) | [07.005](#rule-07-005)–[07.009](#rule-07-009), [09.006](#rule-09-006) |
| [`run_meta_regression`](reference/analysis.md#analysisrun_meta_regression) | [09.018](#rule-09-018), [09.036](#rule-09-036) |
| [`run_prscs`](reference/analysis.md#analysisrun_prscs) | [04.018](#rule-04-018), [09.021](#rule-09-021) |
| [`run_sem_gwas`](reference/analysis.md#analysisrun_sem_gwas) | [09.010](#rule-09-010)–[09.011](#rule-09-011) |
| [`run_susie_rss`](reference/analysis.md#analysisrun_susie_rss) | [07.005](#rule-07-005)–[07.008](#rule-07-008), [09.004](#rule-09-004)–[09.005](#rule-09-005), [09.033](#rule-09-033) |
| [`run_two_sample_mr`](reference/analysis.md#analysisrun_two_sample_mr) | [09.002](#rule-09-002)–[09.003](#rule-09-003) |
| [`score_pgs`](reference/analysis.md#analysisscore_pgs) | [07.011](#rule-07-011), [09.019](#rule-09-019)–[09.020](#rule-09-020) |

### `config` operations

| Entry point | Checklist rules or purpose |
| --- | --- |
| [`get_default_directory`](reference/config.md#configget_default_directory), [`set_default_directory`](reference/config.md#configset_default_directory) | Configuration access. No study-data check. |

### `harmonize` operations

| Entry point | Checklist rules or purpose |
| --- | --- |
| [`align_to_template`](reference/harmonize.md#harmonizealign_to_template) | [08.005](#rule-08-005), [05.009](#rule-05-009) |
| [`annotate_sumstats`](reference/harmonize.md#harmonizeannotate_sumstats), [`infer_af`](reference/harmonize.md#harmonizeinfer_af) | [05.021](#rule-05-021) |
| [`assign_rsid`](reference/harmonize.md#harmonizeassign_rsid) | [05.017](#rule-05-017) |
| [`check_af`](reference/harmonize.md#harmonizecheck_af) | [05.016](#rule-05-016) |
| [`check_ref`](reference/harmonize.md#harmonizecheck_ref) | [05.005](#rule-05-005)–[05.008](#rule-05-008), [05.020](#rule-05-020) |
| [`harmonize`](reference/harmonize.md#harmonizeharmonize) | [01.016](#rule-01-016), [02.001](#rule-02-001)–[02.012](#rule-02-012), [03.001](#rule-03-001)–[03.007](#rule-03-007), [04.001](#rule-04-001)–[04.009](#rule-04-009), [04.019](#rule-04-019)–[04.024](#rule-04-024), [05.005](#rule-05-005)–[05.015](#rule-05-015), [05.017](#rule-05-017) |
| [`infer_strand`](reference/harmonize.md#harmonizeinfer_strand) | [05.010](#rule-05-010)–[05.015](#rule-05-015) |
| [`liftover`](reference/harmonize.md#harmonizeliftover) | [05.003](#rule-05-003)–[05.004](#rule-05-004), [05.022](#rule-05-022) |
| [`rsid_to_chrpos`](reference/harmonize.md#harmonizersid_to_chrpos) | [05.018](#rule-05-018) |

### `io` operations

| Entry point | Checklist rules or purpose |
| --- | --- |
| [`history`](reference/io.md#iohistory) | [10.016](#rule-10-016) |
| [`load`](reference/io.md#ioload) | [01.002](#rule-01-002)–[01.006](#rule-01-006), [01.017](#rule-01-017)–[01.018](#rule-01-018), [10.014](#rule-10-014) |
| [`load_multi`](reference/io.md#ioload_multi) | [08.001](#rule-08-001)–[08.004](#rule-08-004), [08.006](#rule-08-006), [10.014](#rule-10-014) |
| [`read_bed`](reference/io.md#ioread_bed) | [01.014](#rule-01-014) |
| [`read_bedpe`](reference/io.md#ioread_bedpe), [`read_gtf`](reference/io.md#ioread_gtf) | [01.019](#rule-01-019) |
| [`read_greml`](reference/io.md#ioread_greml), [`read_ldsc`](reference/io.md#ioread_ldsc), [`read_popcorn`](reference/io.md#ioread_popcorn) | [09.038](#rule-09-038) |
| [`read_pipcs`](reference/io.md#ioread_pipcs) | [09.007](#rule-09-007) |
| [`read_prs`](reference/io.md#ioread_prs) | [06.001](#rule-06-001), [09.022](#rule-09-022) |
| [`save`](reference/io.md#iosave) | [04.018](#rule-04-018), [10.013](#rule-10-013), [10.020](#rule-10-020) |
| [`validate_ssf`](reference/io.md#iovalidate_ssf) | [01.008](#rule-01-008)–[01.013](#rule-01-013), [01.021](#rule-01-021) |

### `multi` operations

| Entry point | Checklist rules or purpose |
| --- | --- |
| [`merge`](reference/multi.md#multimerge) | [08.001](#rule-08-001)–[08.004](#rule-08-004) |
| [`to_long`](reference/multi.md#multito_long) | Reshape study-suffixed columns into a long table. No independent variant QC. |

### `ops` operations

| Entry point | Checklist rules or purpose |
| --- | --- |
| [`annotate_genes`](reference/ops.md#opsannotate_genes), [`check_cis`](reference/ops.md#opscheck_cis), [`check_cs_overlap`](reference/ops.md#opscheck_cs_overlap), [`check_novel_set`](reference/ops.md#opscheck_novel_set) | [09.013](#rule-09-013) |
| [`filter_flanking`](reference/ops.md#opsfilter_flanking), [`filter_region`](reference/ops.md#opsfilter_region), [`filter_variants`](reference/ops.md#opsfilter_variants) | [04.012](#rule-04-012) |
| [`filter_status`](reference/ops.md#opsfilter_status), [`filter_value`](reference/ops.md#opsfilter_value), [`filter_value_multi`](reference/ops.md#opsfilter_value_multi) | [04.011](#rule-04-011) |
| [`get_beta`](reference/ops.md#opsget_beta), [`get_power`](reference/ops.md#opsget_power) | [09.030](#rule-09-030) |
| [`get_density`](reference/ops.md#opsget_density) | [04.016](#rule-04-016) |
| [`get_ess`](reference/ops.md#opsget_ess), [`get_per_snp_r2`](reference/ops.md#opsget_per_snp_r2) | [09.024](#rule-09-024) |
| [`get_gc`](reference/ops.md#opsget_gc) | [09.025](#rule-09-025) |
| [`get_ld_matrix_from_vcf`](reference/ops.md#opsget_ld_matrix_from_vcf) | [07.010](#rule-07-010) |
| [`get_lead`](reference/ops.md#opsget_lead), [`get_lead_multi`](reference/ops.md#opsget_lead_multi), [`get_top`](reference/ops.md#opsget_top) | [09.012](#rule-09-012) |
| [`h2_obs_to_liab`](reference/ops.md#opsh2_obs_to_liab) | [09.031](#rule-09-031) |
| [`h2_se_to_p`](reference/ops.md#opsh2_se_to_p) | Convert an estimate and SE to a P value. No independent variant QC. |
| [`infer_build`](reference/ops.md#opsinfer_build) | [05.001](#rule-05-001) |
| [`random_variants`](reference/ops.md#opsrandom_variants) | [04.013](#rule-04-013) |
| [`run_abf_finemapping`](reference/ops.md#opsrun_abf_finemapping) | [09.004](#rule-09-004) |
| [`run_meta_analysis`](reference/ops.md#opsrun_meta_analysis) | [09.001](#rule-09-001) |
| [`search`](reference/ops.md#opssearch) | [04.017](#rule-04-017) |
| [`simulate_sumstats_global`](reference/ops.md#opssimulate_sumstats_global), [`simulate_sumstats_region`](reference/ops.md#opssimulate_sumstats_region) | [09.026](#rule-09-026) |

### `phenotype` operations

| Entry point | Checklist rules or purpose |
| --- | --- |
| [`assemble`](reference/phenotype.md#phenotypeassemble) | [06.001](#rule-06-001)–[06.003](#rule-06-003), [06.006](#rule-06-006)–[06.007](#rule-06-007) |
| [`pca`](reference/phenotype.md#phenotypepca) | [06.011](#rule-06-011) |
| [`plot_ancestry_pcs`](reference/phenotype.md#phenotypeplot_ancestry_pcs), [`plot_covariates`](reference/phenotype.md#phenotypeplot_covariates), [`plot_pcs`](reference/phenotype.md#phenotypeplot_pcs) | [06.012](#rule-06-012) |
| [`prepare_gwas`](reference/phenotype.md#phenotypeprepare_gwas) | [06.003](#rule-06-003)–[06.004](#rule-06-004), [06.008](#rule-06-008)–[06.010](#rule-06-010), [06.013](#rule-06-013)–[06.014](#rule-06-014) |
| [`qc`](reference/phenotype.md#phenotypeqc) | [06.001](#rule-06-001)–[06.002](#rule-06-002), [06.005](#rule-06-005) |

### `qc` operations

| Entry point | Checklist rules or purpose |
| --- | --- |
| [`basic_check`](reference/qc.md#qcbasic_check) | [01.016](#rule-01-016), [02.001](#rule-02-001)–[02.012](#rule-02-012), [03.001](#rule-03-001)–[03.007](#rule-03-007), [04.001](#rule-04-001)–[04.009](#rule-04-009), [04.019](#rule-04-019)–[04.024](#rule-04-024) |
| [`check_data_consistency`](reference/qc.md#qccheck_data_consistency) | [04.008](#rule-04-008)–[04.009](#rule-04-009), [04.024](#rule-04-024) |
| [`check_sanity`](reference/qc.md#qccheck_sanity) | [04.001](#rule-04-001)–[04.007](#rule-04-007), [04.019](#rule-04-019)–[04.023](#rule-04-023) |
| [`fill_data`](reference/qc.md#qcfill_data) | [04.010](#rule-04-010), [04.014](#rule-04-014)–[04.015](#rule-04-015) |
| [`fix_allele`](reference/qc.md#qcfix_allele) | [03.001](#rule-03-001)–[03.003](#rule-03-003) |
| [`fix_chr`](reference/qc.md#qcfix_chr) | [02.006](#rule-02-006)–[02.008](#rule-02-008) |
| [`fix_id`](reference/qc.md#qcfix_id) | [02.001](#rule-02-001)–[02.005](#rule-02-005) |
| [`fix_pos`](reference/qc.md#qcfix_pos) | [02.009](#rule-02-009)–[02.011](#rule-02-011) |
| [`flip_allele_stats`](reference/qc.md#qcflip_allele_stats) | [05.009](#rule-05-009) |
| [`flip_snpid`](reference/qc.md#qcflip_snpid), [`strip_snpid`](reference/qc.md#qcstrip_snpid) | [02.005](#rule-02-005) |
| [`lookup_status`](reference/qc.md#qclookup_status) | [10.016](#rule-10-016) |
| [`normalize_allele`](reference/qc.md#qcnormalize_allele) | [03.004](#rule-03-004) |
| [`remove_dup`](reference/qc.md#qcremove_dup) | [03.005](#rule-03-005)–[03.006](#rule-03-006) |
| [`set_build`](reference/qc.md#qcset_build) | [05.002](#rule-05-002) |
| [`sort_column`](reference/qc.md#qcsort_column), [`sort_coordinate`](reference/qc.md#qcsort_coordinate) | [03.007](#rule-03-007) |

### `reference` operations

| Entry point | Checklist rules or purpose |
| --- | --- |
| [`add_local_data`](reference/reference.md#referenceadd_local_data), [`get_path`](reference/reference.md#referenceget_path) | [01.023](#rule-01-023) |
| [`download_ref`](reference/reference.md#referencedownload_ref), [`scan_downloaded_files`](reference/reference.md#referencescan_downloaded_files) | [01.020](#rule-01-020) |
| [`check_available_ref`](reference/reference.md#referencecheck_available_ref), [`check_downloaded_ref`](reference/reference.md#referencecheck_downloaded_ref) | [01.020](#rule-01-020) |
| [`check_format`](reference/reference.md#referencecheck_format), [`list_formats`](reference/reference.md#referencelist_formats) | Inspect format mappings. No input data is loaded. |
| [`download_datasets`](reference/reference.md#referencedownload_datasets), [`download_pgs`](reference/reference.md#referencedownload_pgs), [`download_sumstats`](reference/reference.md#referencedownload_sumstats) | [07.012](#rule-07-012) |
| [`remove_local_record`](reference/reference.md#referenceremove_local_record), [`update_available_ref`](reference/reference.md#referenceupdate_available_ref), [`update_formatbook`](reference/reference.md#referenceupdate_formatbook) | Maintain registry records or format definitions. No study-data check. |

### `viz` operations

| Entry point | Checklist rules or purpose |
| --- | --- |
| [`plot_arc`](reference/viz.md#vizplot_arc), [`plot_ld_block`](reference/viz.md#vizplot_ld_block), [`plot_panels`](reference/viz.md#vizplot_panels), [`plot_track`](reference/viz.md#vizplot_track) | [10.006](#rule-10-006) |
| [`plot_associations`](reference/viz.md#vizplot_associations) | [10.005](#rule-10-005) |
| [`plot_compare_af`](reference/viz.md#vizplot_compare_af) | [10.022](#rule-10-022) |
| [`plot_compare_effect`](reference/viz.md#vizplot_compare_effect) | [10.021](#rule-10-021) |
| [`plot_daf`](reference/viz.md#vizplot_daf) | [10.015](#rule-10-015) |
| [`plot_effect`](reference/viz.md#vizplot_effect), [`plot_effect_multi`](reference/viz.md#vizplot_effect_multi), [`plot_forest`](reference/viz.md#vizplot_forest) | [10.003](#rule-10-003) |
| [`plot_gwheatmap`](reference/viz.md#vizplot_gwheatmap), [`plot_rg`](reference/viz.md#vizplot_rg) | [10.005](#rule-10-005) |
| [`plot_manhattan`](reference/viz.md#vizplot_manhattan), [`plot_mqq`](reference/viz.md#vizplot_mqq), [`plot_qq`](reference/viz.md#vizplot_qq), [`plot_snp_density`](reference/viz.md#vizplot_snp_density) | [10.001](#rule-10-001), [10.017](#rule-10-017) |
| [`plot_region`](reference/viz.md#vizplot_region) | [10.001](#rule-10-001), [10.017](#rule-10-017), [10.019](#rule-10-019) |
| [`plot_miami`](reference/viz.md#vizplot_miami), [`plot_stacked`](reference/viz.md#vizplot_stacked) | [10.002](#rule-10-002) |
| [`plot_phenogram`](reference/viz.md#vizplot_phenogram) | [10.015](#rule-10-015) |
| [`plot_pipcs`](reference/viz.md#vizplot_pipcs) | [10.004](#rule-10-004) |
| [`plot_power`](reference/viz.md#vizplot_power), [`plot_power_x`](reference/viz.md#vizplot_power_x), [`plot_trumpet`](reference/viz.md#vizplot_trumpet) | [09.030](#rule-09-030), [10.008](#rule-10-008) |
| [`plot_prs_comparison`](reference/viz.md#vizplot_prs_comparison), [`plot_prs_distribution`](reference/viz.md#vizplot_prs_distribution), [`plot_prs_quantiles`](reference/viz.md#vizplot_prs_quantiles), [`plot_prs_roc`](reference/viz.md#vizplot_prs_roc) | [10.009](#rule-10-009) |
| [`plot_sankey`](reference/viz.md#vizplot_sankey) | [10.007](#rule-10-007) |
| [`report`](reference/viz.md#vizreport) | [10.010](#rule-10-010) |
| [`view_sumstats`](reference/viz.md#vizview_sumstats) | Display the table or select rows with a pandas query expression. No independent variant QC. |

## Public objects and file interfaces {#object-index}

Registered methods appear in the operation index above. The additional documented constructors, properties, methods and helpers are listed here. [Object reference](reference/objects.md)


### `Sumstats` members

| Entry point | Checklist rules or purpose |
| --- | --- |
| `__init__` | [01.002](#rule-01-002)–[01.006](#rule-01-006), [01.017](#rule-01-017)–[01.018](#rule-01-018) |
| `check_id` | [02.001](#rule-02-001) |
| `check_sumstats_qc_status` | [10.016](#rule-10-016) |
| `validate_meta` | [01.015](#rule-01-015) |
| `ancestry`, `build`, `species`, `study_type`, `tissue`, `trait` | Access study metadata. No row checks. |
| `copy`, `offload`, `reload`, `to_pickle` | Copy or persist a study. No independent variant QC. |
| `summary`, `update_meta` | Summarize the current table or refresh metadata counts. |

### `SumstatsMulti` members

| Entry point | Checklist rules or purpose |
| --- | --- |
| `__init__` | [08.001](#rule-08-001)–[08.004](#rule-08-004) |
| `study` | [08.001](#rule-08-001) |
| `build` | [08.004](#rule-08-004) |
| `copy`, `group_name`, `n`, `ns`, `species`, `suffixes`, `to_gsf`, `to_pickle` | Access, copy or persist the merged object. |

### `Phenotype` members

| Entry point | Checklist rules or purpose |
| --- | --- |
| `__init__`, `check_ids` | [06.001](#rule-06-001)–[06.002](#rule-06-002) |
| `add_covariates`, `select_samples` | [06.003](#rule-06-003)–[06.004](#rule-06-004) |
| `adjust_medication` | [06.009](#rule-06-009) |
| `export_gwas` | [06.004](#rule-06-004) |
| `median_center`, `transform` | [06.008](#rule-06-008) |
| `outliers`, `qc` | [06.005](#rule-06-005) |
| `pca` | [06.011](#rule-06-011) |
| `plot_ancestry_pcs`, `plot_correlation`, `plot_covariates`, `plot_missingness`, `plot_pcs` | [06.012](#rule-06-012) |
| `residualize` | [06.010](#rule-06-010) |

### `PhenotypeStudy` members

| Entry point | Checklist rules or purpose |
| --- | --- |
| `__init__`, `from_config`, `from_tables` | [06.006](#rule-06-006) |
| `to_phenotype`, `export` | [06.004](#rule-06-004), [06.007](#rule-06-007) |

### `io` members

| Entry point | Checklist rules or purpose |
| --- | --- |
| `ScoreData`, `VariantCall` | Represent a parsed score or one genotype call. The readers check source data. |
| `VariantCallBlock` | [07.013](#rule-07-013) |
| `open_genotypes` | [07.001](#rule-07-001)–[07.002](#rule-07-002), [07.013](#rule-07-013), [07.016](#rule-07-016) |
| `open_sequence`, `read_table`, `write_sequence`, `write_table` | [01.007](#rule-01-007) |
| `open_track`, `write_track` | [01.007](#rule-01-007), [10.019](#rule-10-019) |
| `read_annotation`, `read_intervals` | [01.007](#rule-01-007), [01.014](#rule-01-014), [01.019](#rule-01-019) |
| `read_ld`, `write_ld` | [07.003](#rule-07-003), [07.014](#rule-07-014) |
| `read_prs` | [09.022](#rule-09-022) |
| `read_score` | [07.011](#rule-07-011) |
| `read_sumstats`, `write_sumstats` | [01.007](#rule-01-007), [10.013](#rule-10-013)–[10.014](#rule-10-014) |

### `gl` members

| Entry point | Checklist rules or purpose |
| --- | --- |
| `check_and_download`, `filter_downloaded_registry` | [01.020](#rule-01-020), [01.023](#rule-01-023) |
| `get_format_dict`, `get_formats_list`, `infer_registry_kind`, `list_formats_with_descriptions`, `update_record` | Format or registry lookup and maintenance. No study-data check. |
| `dump_pickle`, `ensure_user_layout`, `gwaslab_info`, `load_pickle`, `remove_file`, `show_version` | Serialization, file management or package information. No independent data QC. |
| `generate_qc_report` | [10.010](#rule-10-010) |
| `get_NC_to_chr`, `get_NC_to_number`, `get_chr_list`, `get_chr_to_NC`, `get_chr_to_number`, `get_high_ld`, `get_number_to_NC`, `get_number_to_chr` | Return reference mappings or regions. No input study is checked. |
| `load_gsf` | [10.014](#rule-10-014) |
| `plot_ld_block` | [10.006](#rule-10-006) |
| `plot_sankey` | [10.007](#rule-10-007) |
| `rank_based_int` | Compute a rank-based inverse-normal transformation. No independent variant QC. |
| `run_susie_rss` | [07.005](#rule-07-005)–[07.008](#rule-07-008), [09.005](#rule-09-005) |

[src-common-registry]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/common/registry.py
[src-io-sumstats-read_table]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/io/sumstats/read_table.py
[src-io-sumstats-load]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/io/sumstats/load.py
[src-io-registry]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/io/registry.py
[src-extension-gwas_sumstats_tools-validate_ssf]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/extension/gwas_sumstats_tools/validate_ssf.py
[src-api-io]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/api/io.py
[src-io-formats-bed]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/io/formats/bed.py
[src-sumstats-meta]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/sumstats/meta.py
[src-qc-pipeline]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/qc/pipeline.py
[src-schema-dtypes]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/schema/dtypes.py
[src-io-formats-bedpe]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/io/formats/bedpe.py
[src-io-formats-gtf]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/io/formats/gtf.py
[src-reference-download]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/reference/download.py
[src-schema-ssf]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/schema/ssf.py
[src-harmonize-steps]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/harmonize/steps.py
[src-qc-fix_sumstats]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/qc/fix_sumstats.py
[src-qc-fix_chr_pos]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/qc/fix_chr_pos.py
[src-qc-sanity_check]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/qc/sanity_check.py
[src-ops-filter]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/ops/filter.py
[src-qc-fill]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/qc/fill.py
[src-ops-density]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/ops/density.py
[src-sumstats-mixins-analysis_ldsc]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/sumstats/mixins/analysis_ldsc.py
[src-sumstats-mixins-io]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/sumstats/mixins/io.py
[src-ops-infer_build]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/ops/infer_build.py
[src-qc-build]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/qc/build.py
[src-qc-flip]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/qc/flip.py
[src-schema-headers]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/schema/headers.py
[src-harmonize-check_af]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/harmonize/check_af.py
[src-harmonize-rsid_to_chrpos]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/harmonize/rsid_to_chrpos.py
[src-sumstats-mixins-harmonize]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/sumstats/mixins/harmonize.py
[src-analysis-infer_ancestry]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/infer_ancestry.py
[src-harmonize-check_ref]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/harmonize/check_ref.py
[src-harmonize-liftover]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/harmonize/liftover.py
[src-schema-samples]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/schema/samples.py
[src-qc-phenotype]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/qc/phenotype.py
[src-schema-phenotype]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/schema/phenotype.py
[src-ops-samples]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/ops/samples.py
[src-phenotype-phenotype]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/phenotype/phenotype.py
[src-phenotype-study]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/phenotype/study.py
[src-ops-visits]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/ops/visits.py
[src-ops-phenotype]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/ops/phenotype.py
[src-algorithm-core-phenotype]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/algorithm/core/phenotype.py
[src-api-phenotype]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/api/phenotype.py
[src-io-formats-plink]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/io/formats/plink.py
[src-io-bgen]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/io/bgen.py
[src-io-formats-matrix]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/io/formats/matrix.py
[src-analysis-ld_sources]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/ld_sources.py
[src-analysis-ld_matrix]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/ld_matrix.py
[src-analysis-ld_validation]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/ld_validation.py
[src-analysis-ld_proxy]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/ld_proxy.py
[src-ops-ld]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/ops/ld.py
[src-io-score]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/io/score.py
[src-reference-catalog_data]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/reference/catalog_data.py
[src-schema-genomic]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/schema/genomic.py
[src-io-formats-genotypes]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/io/formats/genotypes.py
[src-io-formats-ld]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/io/formats/ld.py
[src-analysis-process_h5]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/process_h5.py
[src-analysis-match_ldmatrix]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/match_ldmatrix.py
[src-sumstats-multi]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/sumstats/multi.py
[src-ops-merge]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/ops/merge.py
[src-sumstats-multi_mixins-analysis]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/sumstats/multi_mixins/analysis.py
[src-ops-meta]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/ops/meta.py
[src-analysis-two_sample_mr]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/two_sample_mr.py
[src-sumstats-mixins-analysis_finemap]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/sumstats/mixins/analysis_finemap.py
[src-sumstats-mixins-ops]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/sumstats/mixins/ops.py
[src-analysis-susie]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/susie.py
[src-analysis-multisusie]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/multisusie.py
[src-analysis-r-mesusie]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/r/mesusie.py
[src-analysis-pipcs]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/pipcs.py
[src-analysis-r-susie]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/r/susie.py
[src-analysis-ldsc]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/ldsc.py
[src-analysis-genomicsem]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/genomicsem.py
[src-ops-signals]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/ops/signals.py
[src-analysis-novel]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/novel.py
[src-analysis-clumping]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/clumping.py
[src-analysis-coloc]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/coloc.py
[src-analysis-r-ccgwas]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/r/ccgwas.py
[src-extension-mrmega-mrmega]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/extension/mrmega/mrmega.py
[src-analysis-prs]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/prs.py
[src-analysis-pgs]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/pgs.py
[src-analysis-prscs]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/prscs.py
[src-io-prs]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/io/prs.py
[src-analysis-prs_evaluation]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/prs_evaluation.py
[src-ops-h2]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/ops/h2.py
[src-ops-ess]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/ops/ess.py
[src-ops-gc]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/ops/gc.py
[src-ops-simulate_variants]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/ops/simulate_variants.py
[src-analysis-magma]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/magma.py
[src-analysis-scdrs]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/scdrs.py
[src-analysis-gwascatalog_effects]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/gwascatalog_effects.py
[src-analysis-r-hyprcoloc]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/r/hyprcoloc.py
[src-algorithm-core-power]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/algorithm/core/power.py
[src-algorithm-core-h2]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/algorithm/core/h2.py
[src-reference-gwascatalog-client]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/reference/gwascatalog/client.py
[src-analysis-phewas]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/phewas.py
[src-algorithm-finemapping-susie]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/algorithm/finemapping/susie.py
[src-algorithm-finemapping-coloc]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/algorithm/finemapping/coloc.py
[src-algorithm-core-prs]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/algorithm/core/prs.py
[src-io-formats-ldsc_results]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/io/formats/ldsc_results.py
[src-analysis-mtag]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/mtag.py
[src-viz-prepare-region]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/viz/prepare/region.py
[src-viz-plots-snp_density]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/viz/plots/snp_density.py
[src-viz-plots-miami]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/viz/plots/miami.py
[src-viz-plots-stacked]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/viz/plots/stacked.py
[src-viz-prepare-effect]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/viz/prepare/effect.py
[src-viz-prepare-forest]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/viz/prepare/forest.py
[src-viz-prepare-credible_sets]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/viz/prepare/credible_sets.py
[src-viz-prepare-gwheatmap]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/viz/prepare/gwheatmap.py
[src-viz-prepare-rg]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/viz/prepare/rg.py
[src-viz-prepare-associations]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/viz/prepare/associations.py
[src-viz-prepare-ld_block]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/viz/prepare/ld_block.py
[src-viz-plots-panels]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/viz/plots/panels.py
[src-viz-prepare-tracks]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/viz/prepare/tracks.py
[src-viz-plots-sankey]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/viz/plots/sankey.py
[src-viz-plots-trumpet]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/viz/plots/trumpet.py
[src-viz-prepare-power]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/viz/prepare/power.py
[src-viz-plots-prs]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/viz/plots/prs.py
[src-pipeline-spec]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/pipeline/spec.py
[src-pipeline-runner]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/pipeline/runner.py
[src-io-sumstats-export]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/io/sumstats/export.py
[src-io-sumstats-gsf]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/io/sumstats/gsf.py
[src-sumstats-mixins-viz]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/sumstats/mixins/viz.py
[src-viz-prepare-labels]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/viz/prepare/labels.py
[src-sumstats-mixins-qc]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/sumstats/mixins/qc.py
[src-viz-prepare-variants]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/viz/prepare/variants.py
[src-io-formats-bigwig_bigbed]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/io/formats/bigwig_bigbed.py
[src-io-formats-regional]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/io/formats/regional.py
[src-io-formats-tracks]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/io/formats/tracks.py
[src-analysis-validate_ssf]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/analysis/validate_ssf.py
[src-viz-prepare-compare]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/viz/prepare/compare.py
[src-sumstats-multi_mixins-viz]: https://github.com/Cloufield/gwaslab-agent/blob/main/src/gwaslab_agent/sumstats/multi_mixins/viz.py
