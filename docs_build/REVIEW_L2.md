# L2 review record (2026-11-26)

L2 of the layer-by-layer review (plan deleted, see [REVIEW_OPEN.md](REVIEW_OPEN.md)): `qc/`, `harmonize/`, `ops/`, cross-checking code, docs and tests.
Four read-only reviews (qc, harmonize, statistical ops, signals/LD/simulation), plus the items forwarded from L0. Fixes were split across four agents by file; shared files (checklist, StatusCode source, baselines, generated files, `api/ops.py`, `analysis/clumping.py`) were edited by the coordinating reviewer. Each item states its handling:

- **Fixed**: fixed in this layer, with tests (expected values written directly from formulas or inputs, not computed by the code under test).
- **Maintainer decision**: changes existing results; the maintainer was asked.
- **Forwarded to Lx / TODO**: the problem is in another layer, or deferred.

## Maintainer decisions (2026-11-26, all as recommended)

| Issue | Decision |
|---|---|
| `fix_chr(remove=True)` does not remove invalid numbers such as 26 or 300 when CHR is all numeric | Remove them. The v4 comparison test had locked in this bug; it is now an explicit difference test |
| `remove_dup` overwrites the user's MLOG10P when there are two or more P=0, and adds Z, P_MANTISSA, P_EXPONENT | Use only a temporary sort key; write no columns |
| `fill_data` writes columns that were not requested (Z, OR_95L/U), overwrites OR_95L/U even with `overwrite=False`, and deletes existing P_MANTISSA/P_EXPONENT; `only_sig` has no effect | Write only the requested columns, do not delete existing columns; `only_sig` takes effect and writes `filled=p` |
| DOF: the P route truncates 1.5 to 1, the MLOG10P route does not; missing DOF raises an error | Use the given value (CHISQ=10, DOF=1.5 → P=0.0035261); missing DOF gives missing P |
| `get_density` sorts by POS before converting to numeric, so string positions give negative counts | Convert to numeric first; in signal mode, match CHR on both sides by chromosome number |
| `merge`: in studies without QC, `X` and `chr1` are set to missing and the same variant is split into one row per study | Map to numbers using the `fix_chr` rules |
| HapMap3: if an rsID column exists, match only by rsID, even when it is all missing (5 variants match 0) | Per row: rows missing rsID match by CHR:POS |
| `rsid_to_chrpos`: when CHR is partly missing, rows missing CHR or on chromosomes without an h5 file are silently dropped (5 in, 2 out) | Drop no rows and keep input order; rows missing CHR are looked up in all h5 files |
| For palindromic SNPs with only a panel record in reversed allele order, the record's ALT AF (the NEA frequency) is used as the EA frequency, so the correct forward strand is judged reverse and BETA is flipped | RAF = 1 − AF, consistent with `check_af`; for indels with only a reversed record, test only the reversed order, and leave undetermined if it does not match. Decision tree and checklist 05.010/05.012/05.013/05.015 updated |
| liftover through reverse-strand chain blocks does not reverse-complement alleles or re-anchor indel starts | SNPs are reverse-complemented and recorded as `fixed=rc`; correct left-anchoring of indels needs the padding base from the target FASTA, so they become unmapped with a log entry, documented in LiftOver.md |
| ABF: variants with missing BETA or SE=0 get PIP NaN and the rest are silently renormalized; still labelled a credible set when all are NaN | Exclude these variants with a warning; PIP missing, CREDIBLE_SET False; an empty or all-invalid locus raises InputError |
| Simulated binary-trait liability coefficient uses √(K(1−K)/φ(t)) | Changed to φ(t_K)/(2K(1−K)) on the √N_eff scale (at K=0.01 the old coefficient is 2.2 times too small); added `prevalence=`, defaulting to the sample case fraction. Derivation: Cov(x,y)=φ(t)b, E[Z]=√N_eff·b·φ(t)/(2K(1−K)); an individual-level threshold-model Monte Carlo agrees with the formula |
| Simulation: `region=None` matches genotypes by POS across chromosomes; rows split from a multiallelic record get the same genotypes; missing GT is treated as REF/REF | Simulate per chromosome; match by (POS, REF, ALT); set missing GT to NaN first, then mean-impute |
| `get_lead`: Float32 MLOG10P compared with a float64 threshold, so P=5.0000001e-8 is judged significant at 5e-8 | In float32 the −log10 of these two values is identical and cannot be distinguished by MLOG10P alone: rows with a finite non-zero P are judged by `P ≤ sig_level`, and MLOG10P is used when P is missing or 0; sorting is still by MLOG10P |
| `check_novel_set` converts only the reference table keys to strings, so integer group keys never match | Compare both sides as strings; output keeps the original values |

## qc/

- Fixed: `fix_pos` raised OverflowError/TypeError on `inf` and `1e20`; now set to missing with an invalid status; `remove is True` changed to a truthiness check; decimal positions in `sort.py` now become missing, consistent with `fix_pos` (shared `fix_helpers._whole_numbers_int64`).
- Fixed: the SIG target of `fill_data`: it writes SIGNIFICANT, but previously always warned "Could not fill ['SIG']" and did not skip with `overwrite=False`; Float32 columns stay Float32 after overwrite; `fill_eaf` without `ref_path` raises UsageError, missing columns raise InputError.
- Fixed: `check_data_consistency` raised KeyError without SNPID/rsID; rows missing on one side were counted inconsistently across checks; the "more than 1% equal to the minimum" warning always appeared on tables under 100 rows, and now requires at least 10.
- Fixed: wrong `ranges` length in `check_sanity` now raises UsageError; columns without a range check (e.g. HWE_P) are named in the log. The `normalize_allele` log used row labels as positions, and the example and count lines were swallowed.
- Fixed: `_check_build` in `qc/build.py` had no callers and was deleted; `_normalize_region` now raises UsageError/InputError.
- Fixed (docs): `QC&Filtering.md` was the old v4 page (`check_sanity(p=, beta=, info=)`, "flag only, do not remove", DIRECTION, mac, SE>0, OR ranges, `remove_dup` parameters and order, `fix_id_kwargs`, etc.) and was rewritten for v5; `QCDecisionTree.md` updated the three branches for CHR removal, POS parsing and P=0 deduplication; the z-p-chi-square page said `check_sanity` flags SE=0, which it does not; corrected.
- Fixed (tests): tests in `test_fill.py` that only checked ranges or signs now use exact values written from scipy formulas; added tests for DOF≠1, missing DOF, `only_sig`, writing only requested columns, SIG and Float32; `fill_eaf` direction tests (expected 0.8, 0.2, 0.6, 0.3, NaN); a test for current HWE_P behavior; added MAF, T, F, HR, DOF and duplicate P=0 cases to the dirty-row catalog.
- Fixed: `filled` in `StatusCode.md` listed beta_se and n, but only eaf and p are written; noted in `schema/status/fields.py` that these two values are reserved and unused, and regenerated the page.
- TODO: with `fill_data(overwrite=True)` filling EAF, rows not found in the reference lose their existing EAF (changes results; not changed).
- TODO: HWE_P is dropped when reading with `fmt="gwaslab"` unless `other=["HWE_P"]`.
- Forwarded to L1: `gl.Sumstats(DataFrame)` raises OverflowError in the loader when reading POS=inf.

## harmonize/

- Fixed: RAF was object dtype and STRAND was also object; now float64 and string. The internal column `ALLELE_FLIPPED` no longer appears in the output; `_annotate_sumstats` and `_infer_strand_with_annotation` no longer modify their input.
- Fixed: `plink_match` only recognized numeric chromosome numbers, so X, chrX and MT never matched; it now goes through `contig_number`. `_match_sumstats_with_ref_bim` no longer modifies its input (returns a copy instead), and the call in `analysis/clumping.py` was updated.
- Fixed (tests): in `test_rsid_to_chrpos.py`, `assertGreaterEqual(pos, 0)`, checking only `CHR.notna()`, and the 0.8 tolerance were all replaced by exact results written from the VCF text; added forward- and reverse-strand cases for palindromic reversed records to the dirty-row catalog; SNP and indel tests for reverse-strand chain blocks.
- Forwarded to L3: `analysis/clumping.py:215` does `astype(int)` on CHR, which crashes on X/MT.
- Note: for palindromic variants where the panel REF disagrees with the FASTA, the old "reverse" result could be read as a strand-direction call; per the decision it is now unified as RAF = 1 − AF.

## ops/ (statistical)

- Fixed: `meta` forced the sum of N to Int64, so non-integer N (effective sample size) raised TypeError. Now Int64 is kept when all values are integers, otherwise float64.
- Fixed: `get_gc` raised KeyError on missing columns and on `include_xymt=False` without CHR, and ZeroDivision/IndexError on `level=0`/`1.5`; now InputError/UsageError. The mixin doc's claim "the observed median is unchanged" was wrong and has been corrected. Added tests for the automatic column selection order (P, Z, CHISQ, MLOG10P) and `include_xymt`.
- Fixed: `get_per_snp_r2` raised KeyError on missing N/SE, now InputError (checklist 09.024); `filter_flanking` failed on `int(NaN)` when the center variant's POS was missing, now InputError, and CHR is compared by number; `value` for `get_ess` must be > 0, zero counts give 0 and no longer emit a division-by-zero warning.
- Fixed (tests): the two `test_get_gc_lambda_value` tests with the same name in `test_sumstats.py` (the latter shadowed the former) were split, each asserting an exact value (5.94708; excluding chromosome 23, 3.47354, computed independently with scipy); added test files for gc, ess and ABF (ABF page example log ABF [0.795281, −0.804719], PIP [0.832018, 0.167982]); conditional assertions in `test_density.py` made unconditional.
- Fixed (docs): the mixin `get_density` said "number of significant variants", but it is actually all other variants.

## ops/ (signals, LD, simulation)

- Fixed: winner's curse solved for roots per lead inside `get_lead`, so any missing SE aborted the whole call and SE=0 divided by zero; now guarded per row, invalid leads get missing BETA_WC with a warning; `sig_level=1e-20` raises InputError; `plot_compare_effect` handled the same way.
- Fixed: the empty table returned when there are no significant variants lacked BETA_WC/LOCATION/GENE columns and had the wrong CHR type; `annotate_genes` failed on missing CHR; `check_cis` failed on text CHR; `vcf_path=None` in `ld.py` raised TypeError.
- Fixed: in simulation, `n_drop_rate` for binary traits lowered only N and not N_eff, so N disagreed with N_CASE+N_CONTROL; parameter errors now raise UsageError/InputError.
- Fixed: `_get_lead_id`, `process_vcf` and `prepare_vcf_context` in `ld.py` had no callers and were deleted.
- Fixed (docs): lead-variants.md said "less than window_kb", but exactly window_kb is also merged into one locus; `SimulateSumstats.md` described `region` as a required tuple, but it is an optional string; added: BETA scale for binary simulation (SE=1/√N_eff, not log OR), unmatched variants get Z=0/P=1/BETA=0, the LOCATION=1000000/GENE=Unknown sentinel values and sign, and chrX haploid calls treated as missing in LD.
- Fixed (tests): `test_global_h2_near_target` never computed h2; it now computes (1/n)‖X_c β‖² independently from the VCF, error 1e-6; `lambda_gc=1.1` only checked >1.05 and now asserts a λ ratio of 1.21; added moment tests for E[Z] and Cov(Z) (150 seeds, 4·SE, marked slow); the `len > 0` assertion in get_lead replaced by the exact lead list.
- TODO: `algorithm/finemapping/winners_curse._selection_threshold` could use `chi2.isf(sig_level)` to support sig_level < 1e-16; currently blocked by InputError.
- TODO: unsplit multiallelic records still produce only one row (the first ALT) in simulation; documented.

## Other

- Fixed: two `extension/ldsc` modules called `np.seterr(divide='raise', invalid='raise')` at import time, affecting the whole process (two merge tests failed intermittently in full runs because of this). Now `np.errstate` is used only inside `estimate_h2`, `estimate_rg` and `cell_type_specific`.
- Fixed: 5 uses of `.astype(str)` in `simulate_*` violated the categorical-column memory convention; changed to `np.asarray(..., dtype=str)`.

## Checks

- `pytest test -n 8 -m 'not network and not manual_io'`: 5324 passed, 116 skipped, 0 failed.
- `pytest -m slow test/qc test/harmonize test/ops`: 53 passed.
- `test/contract test/schema`: 1376 passed.
- `gwaslab-agent dev manifest`, `dev docs`, `dev skill-ref` regenerated, `StatusCode.md` regenerated by `sync_status_page`; `gwaslab-agent dev check` ok.
- `gwaslab-agent dev structure --check` ok (baseline rewritten, only shrinks and deletions; the two simulation entry points in `api/ops.py` gained `prevalence=` and were trimmed back to their original length).
- `lint-imports`: 8 kept, 0 broken.
- Module mapping baseline: removed `ops/abf_finemapping.py`, `ops/ess.py`, `ops/gc.py`, `ops/ld.py`, `ops/simulate_ld.py`, `ops/simulate_vcf.py`, `qc/sanity_check.py`, which now have tests. The new test `test/ops/test_ld.py` had the same name as `test/io/formats/test_ld.py`, causing an import conflict, and was renamed `test_ld_vcf_matrix.py`.
- Not run: `zensical build`, network tests.
