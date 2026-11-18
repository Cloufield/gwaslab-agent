# Docs rewrite log

Errors found while rewriting the docs (running every example against the current code),
and every revision made. Newest first. Status: **fixed** · **open** · **upstream** (needs a
change outside this repo). Problems that also trip up agents using GWASLab are copied to
`AGENT_FEEDBACK.md` at the repo root.

## Errors found

| # | Date | Found in | Error | Status | Fix / where |
|---|---|---|---|---|---|
| E21 | 2026-11-18 | STATUS phase 0 review | `infer_build` confidence looks only at `max(n19, n38) ≥ 10,000`, not at the margin: 10,500 vs 10,400 matches is "high" | open | `ops/infer_build.match_build_from_hapmap3`; recorded, behaviour unchanged |
| E20 | 2026-11-18 | STATUS phase 0 review | Loading a table that already has STATUS (GWASLab format, or `status=`) overwrote it with a fresh `build+99999`, so a saved-and-reloaded table lost every QC verdict | fixed | `io/sumstats/load._process_status` keeps the column; codes that are not 7-digit integers are reset (with a warning); a known `build=` fills only rows with build 98/99; test |
| E19 | 2026-11-18 | STATUS phase 0 review | `check_ref` matching and flip rates were divided by every row with a non-NA STATUS digit 6, not by the rows compared with the FASTA (CHR in the FASTA, valid POS and alleles); an unused `checked_any_records` flag | fixed | `harmonize/check_ref._check_ref` counts `n_checked`; flag removed |
| E18 | 2026-11-18 | STATUS phase 0 review | `check_ref` wrote STATUS through a `<U7` string array, so STATUS left the Int64 schema invariant (§5.4) after harmonisation | fixed | `_fast_check_status` returns int64 codes; test |
| E17 | 2026-11-18 | STATUS phase 0 review | `infer_build` changed build digits one at a time (`9→1`, or `9→3` then `9→8`): unmapped `97` became `17`/`37`, unknown `98` became `18`, and hg38 turned a known `19` into `18` | fixed | `schema.status.set_status_build(..., only=("98", "99"))`; known builds and `97` stay; log lines say which build won; test |
| E16 | 2026-11-18 | STATUS audit | `fix_chr` set STATUS digit 4 by `986→520` on every row: unrecognised CHR labels (with `remove=False`) were marked valid, and `8` (CHR unknown, POS invalid) became `2` (both invalid) even for a valid CHR | fixed | `qc/fix_chr_pos.fix_chr` sets CHR valid only for species chromosomes, with full digit-4 maps in `qc/fix_helpers` (`CHR_VALID_AFTER`, `CHR_INVALID_AFTER`); `test/test_status_v4_fixes.py` |
| E15 | 2026-11-18 | STATUS audit | `fix_pos` mapped an invalid POS with CHR valid (digit 4 `5`) to `2` (both invalid) instead of `4`, and with CHR invalid (`7`) to `4` instead of `2` | fixed | `fix_pos` uses `POS_VALID_AFTER`/`POS_INVALID_AFTER`; fix_chr and fix_pos give the same code in either order; test |
| E14 | 2026-11-18 | STATUS audit | `set_build("19")` wrote STATUS build `97` (liftover unmapped) and `"38"` wrote `94`: `int(b) * 3` instead of `b * 3`. `rsid_to_chrpos` had the same expression | fixed | `schema.status.set_status_build`; `set_build` keeps rows already marked `97`; test. StatusCode.md now says the code is being redesigned (ARCHITECTURE §3 `schema/status`) |
| N8 | 2026-11-17 | multiple-studies page | `SumstatsMulti` has no `save`; a multi GSF is written by `to_gsf` (single study: `save(fmt="gsf")`), so the two objects save differently | open | add `SumstatsMulti.save` or document `to_gsf` as the multi form |
| N7 | 2026-11-17 | multiple-studies page | Plotting examples still load with the v4 form `gl.Sumstats(path, fmt=...)` (`examples/7_visualization/_common.py`, `two_studies.py`, …) | open | switch to `gl.load` when the plotting pages are rewritten |
| N6 | 2026-11-17 | multiple-studies page | Not a bug: merging two 13.5 M-variant studies takes ~65 s and ~8 GB memory; `load_multi` runs no QC on the studies | documented | multiple-studies Before you start / Troubleshooting |
| E7 | 2026-11-17 | save page | `save(fmt="vcf", bgzip=True)` leaves the uncompressed `t2d.vcf` (87 MB) next to `t2d.vcf.gz`; `pysam.tabix_compress` does not remove the source | open | `io/sumstats/export.py:_bgzip_tabix_md5sum`; documented in save Troubleshooting |
| E6 | 2026-11-17 | save page | `save(fmt="ssf", ssf_meta=True)` names the metadata `t2d.ssf.tsv.gz.ssf.tsv-meta.yaml`; GWAS-SSF expects `<data file>-meta.yaml` (`t2d.ssf.tsv.gz-meta.yaml`) | open | `io/sumstats/export.py:560` (`path + "." + suffix + ".{tab_fmt}-meta.yaml"`) |
| N4 | 2026-11-17 | save page | Not a bug: `save` and the companion `.log` hold the object's whole log (load, checks, every save), not only the save | documented | — |
| N5 | 2026-11-17 | save page | v4 `to_format`, `to_gsf`, `to_pickle` still exist as aliases on `Sumstats` (ARCHITECTURE §7 lists `to_format` as replaced) | open | decide whether v5 keeps the aliases |
| E5 | 2026-11-17 | load page | `chrom_pat` is ignored for `chr@` split files (all chromosomes load); docstring says it is for `chr@` files | open | `io/sumstats/read_table.py` multi-file branch never filters |
| E4 | 2026-11-17 | load page | `gl.load("t2d_chr@.tsv.gz")` (no folder in the path) fails: `os.listdir("")` → "Please input a valid path" | open | `io/sumstats/read_table.py:_process_inpath_and_load_header`; works with `./t2d_chr@...` |
| E3 | 2026-11-17 | load page | `fmt="auto"` crashed on any file with both `SNPID` and `rsID` (incl. GWASLab's own format): the 15 `auto*` formats mapped `rsID` → `SNPID`; two `SNPID` columns → `'DataFrame' object has no attribute 'dtype'` | fixed | `data/formatbook.json` (15 lines); `io/sumstats/load.py:_check_unique_targets` raises InputError (exit 3) naming the clashing columns; `test/test_load_auto_format.py` |
| E3u | 2026-11-17 | same | Upstream `Cloufield/formatbook` has the same 15 lines; `gwaslab reference update-formatbook` would restore the bug | upstream | change `"rsID": "SNPID"` → `"rsID": "rsID"` in the formatbook repo |
| E2 | 2026-11-17 | basic-check page | Old docs: `fix_pos(limit=...)`, `check_sanity(p=(...))`, `basic_check(fix_chr_kwargs=...)` — none exist in v5 | fixed (docs) | v5: `fix_pos(upper_limit=)`, `check_sanity(ranges={"P": [lo, hi]})`; no `*_kwargs` |
| E1 | 2026-11-17 | regional-plot page | Old docs: `plot_region` needs `MLOG10P` — it works from `P` | fixed (docs) | sentence removed |
| N1 | 2026-11-17 | basic-check page | Not a bug, undocumented: `basic_check(remove=False)` still drops rows with out-of-range statistics (`check_sanity` always removes) | documented | basic-check Troubleshooting |
| N2 | 2026-11-17 | manifest | `viz.plot_region` `needs` lists only CHR, POS (P or MLOG10P also needed); `ops.get_lead` `needs` is empty (needs CHR, POS and P or MLOG10P) | open | op `needs` declarations |
| N3 | 2026-11-17 | load log | Log banner says `GWASLab v4.2.3` on the v5 branch | open | package version |

## Revisions

| Date | Change | Files |
|---|---|---|
| 2026-11-17 | Multiple-studies guide written fresh (load_multi, SumstatsMulti, union/intersection, allele alignment, to_long, multi GSF); example on BBJ BMI/height, test marked slow | `docs/guides/load-save/multiple-studies.md`, `examples/guides/multiple_studies.py`, `test/test_docs_guides.py` |
| 2026-11-17 | Save guide written fresh: formats table from real output headers, LDSC/VCF/subset/layout/GSF recipes | `docs/guides/load-save/save.md`, `examples/guides/save.py` |
| 2026-11-17 | `fmt="auto"` fix: 15 formatbook lines; duplicate-target InputError; regression tests; load Troubleshooting row | `src/gwaslab/data/formatbook.json`, `src/gwaslab/io/sumstats/load.py`, `test/test_load_auto_format.py` |
| 2026-11-17 | Load guide written fresh; troubleshooting row for the new duplicate-column error | `docs/guides/load-save/load.md`, `examples/guides/load.py` |
| 2026-11-17 | Guides use `gl.load(path, fmt=...)` (v5), not `gl.Sumstats("file")` (v4); `--check` rejects `gl.Sumstats(` in guides and their snippets | `examples/guides/*.py`, `docs/index.md`, `src/gwaslab_cli/guides.py` |
| 2026-11-17 | Rewrite instead of migrate: list of 55 pages | `docs_build/REWRITE.md` |
| 2026-11-17 | Op card: plain 1px outline (no thick left border); `in · none` pill hidden | `docs/stylesheets/extra.css`, `src/gwaslab_cli/guides.py` |
| 2026-11-17 | zensical ignores mkdocs hooks and `exclude_docs`: generated blocks are written into the page by `gwaslab dev docs` (`<!-- gl:... -->` … `<!-- /gl -->`); templates moved to `docs_build/` | `src/gwaslab_cli/guides.py`, `src/gwaslab_cli/dev.py`, `mkdocs.yml` |
| 2026-11-17 | Pilot: template, guide checks, skill export, theme, home, install, agents; 3 pilot guides | see `git status` |
| 2026-11-18 | MiamiPlot v4 note said `region_ref` and recombination in stacks were dropped; both exist in v5 (`lead=[...]`, `show_recombination`). Note now maps `mode="mqq"` to `qq=True` | `docs/MiamiPlot.md` |
| 2026-11-18 | One theme `gwaslab` (v4 colours, journal sizes) replaces `academic`, `presentation`, `classic`; Styles page rewritten with the colour table; style figures renamed `style_gwaslab*.png`; slide example uses `style_overrides` | `docs/Styles.md`, `docs/ComplexFigures.md`, `docs/guides/plot/regional-plot.md`, `examples/7_visualization/styles.py`, `complex.py`, `gallery.yaml` |
| 2026-11-18 | Styles: theme example split into Example / Colours tabs; colour table with swatches (`.gl-swatch`) | `docs/Styles.md`, `docs/stylesheets/extra.css` |
| 2026-11-18 | One legend style: frameless, title on its own line, outside the axes (above, left-aligned; right under another panel); `legend.*` / `colorbar.*` style keys; r² colour bar above the panel with an NA cell; phenogram Shape/Color keys side by side | `docs/Styles.md`, `docs/PanelSystem.md`, `docs/PhenogramPlot.md`, skill `SKILL.md` |
| 2026-11-18 | New page "How the docs are built": sources → manifest → site / skill (mermaid), parts of a guide, one source per fact, checks, what to run after a change; mermaid fences enabled; change plan in `docs_build/PLAN.md` | `docs/dev/docs-architecture.md`, `mkdocs.yml`, `docs_build/PLAN.md`, `docs_build/README.md`, `docs_build/REWRITE.md` |
| 2026-11-18 | One reference instead of two: every op page shows the Python and the CLI call (params table has both names); the hand-listed mkdocstrings pages `docs/api/*` removed; new generated `reference/objects.md` lists only members that are not ops; nav: Reference (ops by task, ops by group, pipelines, objects) and Development (architecture, module tree, how the docs are built); second diagram of the docs page dropped | `src/gwaslab_cli/dev.py`, `docs/reference/*`, `docs/api/` (deleted), `mkdocs.yml`, `docs/dev/docs-architecture.md`, `docs/rules.md`, `docs/UpdateLogs.md` |
| 2026-11-18 | Every op has one page: `docs_build/op_owners.yaml` plans the page of each op not yet in a written guide; `dev docs --check` fails on an op with no page, two pages, or not in the manifest; all 140 ops placed; Ops column of REWRITE.md dropped (the YAML is the list) | `docs_build/op_owners.yaml`, `src/gwaslab_cli/guides.py`, `src/gwaslab_cli/dev.py`, `test/test_docs_guides.py`, `docs_build/REWRITE.md`, `docs_build/PLAN.md`, `docs/dev/docs-architecture.md` |
