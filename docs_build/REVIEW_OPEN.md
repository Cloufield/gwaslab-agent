# Open issues from the layer-by-layer review (L0 → L5)

The layer-by-layer review was completed on 2026-11-26 (L0–L5, last commit `e936ce89`), and the review plan was deleted. For what each layer did and which checks were run, see [REVIEW_BASELINE.md](REVIEW_BASELINE.md) and [REVIEW_L0.md](REVIEW_L0.md)–[REVIEW_L5.md](REVIEW_L5.md).

This file lists only unresolved issues, grouped by layer. Each item was re-checked during the 2026-11-26 cleanup: fixed items are no longer listed (L1 GSF `nrows`; from L0, `betap_to_se` at P=0 and `get_lead(wc_correction=True)` with NaN SE). Items marked **changes results** need maintainer confirmation first.

## Fixed in the second round, 2026-11-26

Fixed after the maintainer chose (tests and notes in the commit messages): readers with a missing file and an empty `.bim` now uniformly raise InputError; `@` counts as a chromosome placeholder only in the file name (io and analysis modules); BED/BEDPE recognize `.bgz` and `.zst`; for GWAS Catalog downloads, an MD5 mismatch or missing URL is InputError and a server failure is NetworkError (exit code 4), and `test_gwascatalog.py` now has the network marker; `fill_data(overwrite=True)` filling EAF keeps the original value for rows it cannot derive (changes results, confirmed by the maintainer); the gwaslab format gains 75 reserved columns such as HWE_P (except Q); `open_panel` supports X/chrX; in simulation, unsplit multi-allelic records give one row per ALT; `legend.hide` warns when given an unknown name; `read_ldsc`/`read_popcorn`/`read_greml`/`read_prs`/`read_pipcs` moved into the `io` group, parameter `filelist` renamed to `path`, old commands kept as aliases; liftover records the chain used, and references chosen by name and automatic panels record their path and blake2b fingerprint (`inputs`).

## Not done in any layer

- The Contract, Steps, Maths, Edges, Params and Docs columns of [AUDIT.md](AUDIT.md) were not filled in item by item; issues were recorded in each layer's REVIEW file, not in `LOG.md`.
- Not run: zensical build, network tests, end-to-end full mode (needs data downloads).

## L1: `io/`, `reference/`

- Deferred (maintainer decision, 2026-11-26): §5.3 requires `log` to be keyword-only with no default. Non-conforming: `read_bed`, `read_bedpe`, bigWig/bigBed read/write, FASTA loading, `gtf_to_*`, tracks, regional, `io.table.write_table`, `vcf.check_*`.
- metal, fastgwa and bolt_lmm lose N on a write/read round trip; `io.write_sumstats` returns the pattern path with `@` when exporting split files; in text formats chromosome 23 reads back as the string "X" (design predating basic_check).
- After extracting the recombination-rate archive, the registered folder `recombination_hg19/` does not exist (the archive is flat), and `update_config` removes this registration; reading is unaffected.
- `reference/download.check_and_download` raises a bare `RuntimeError` on failure, and `download_ref` returns `None` on an MD5 mismatch.
- When `io.read_ld` cannot find a file it first reports missing variant metadata, and the message has no path.
- `hapmap3.py` treats every build other than `"19"` as hg38; callers validate first, so it does not currently fail.

## L2: `qc/`, `harmonize/`, `ops/`

- In simulation, variants with no INFO/AF in the panel get EAF 0.5 instead of a value computed from genotypes (changes results).
- `algorithm/finemapping/winners_curse._selection_threshold` could use `chi2.isf(sig_level)` to support sig_level < 1e-16; currently blocked by InputError.

## L3: `analysis/`, `extension/`, `viz/`

- `run_hyprcoloc` (`analysis/r/hyprcoloc.py`) has no tests.
- Line styles in `prs.py`, categorical markers in compare_effect, and markers and bold in forest are still literals (low priority).
- `sankey.separator_*` and `scatter.dense_alpha` have no property tests yet.

## L4: `sumstats/`, `phenotype/`, `api/`, `pipeline/`

- replay does not compare recorded input fingerprints (the `as_pipeline` YAML has no field for fingerprints; the pipeline spec would need to change).
- `SumstatsMulti` has no `history()`, so multi-study sessions cannot be replayed.
- Code blocks in `SumstatsObject.md` have no dedicated doc test (all ran during review).

## L5: `gwaslab_agent/__init__.py`, `gwaslab_agent_cli/`, skill pack

- No new to-do items.
- `pipeline.runner.run(..., verbose=False)` still prints `#WARNING!` lines to stdout. This follows §5.4 (warnings are always shown), but may not be what a Python caller wants.
