# Agent feedback

Problems an agent (or a person) ran into while using GWASLab v5: real bugs, easy-to-misuse
APIs, and gaps in the manifest / skill / docs. One row per problem, newest first. Docs-rewrite
findings stay in `docs_build/LOG.md`; copy a row here when it also trips up agents and keep
the LOG id in **Ref**.

**Kind**
- **bug** — the code is wrong (crash, wrong output, wrong file name).
- **trap** — the code works, but an agent easily calls it wrong (v4 form, wrong parameter
  name, surprising default).
- **gap** — information an agent needs is missing or wrong in the manifest (`needs`, params),
  the skill (`plugins/gwaslab-agent/skills/gwaslab/`) or the docs.

**Status**: **open** · **fixed** · **skill** (written into the skill so agents avoid it) ·
**wontfix** (with a reason).

**Closing the loop**: a **trap** or **gap** is done when the skill says how to avoid it —
add it to the matching workflow reference or task-guide source, then set Status to
**skill**. Use `SKILL.md` for checks that apply across tasks. A **bug** is done when
fixed with a regression test.

## Entries

| # | Date | Kind | Where it happened | Problem | Status | Fix / where | Ref |
|---|---|---|---|---|---|---|---|
| A12 | 2026-11-20 | trap | load / QC | A GWAS Catalog SSF file loaded with `fmt="ssf"` and run through `basic_check(remove=True)` still warns "Columns with possibly incompatible dtypes: CHR … consider fix_chr()" (once per study, even with `verbose=False`); the data are fine, so the warning reads as an instruction the agent cannot satisfy | open | — | Genomic SEM GWAS Catalog check |
| A11 | 2026-11-19 | trap | fine-mapping | `calculate_ld_matrix` silently matches 0 variants when the reference IDs differ in form from SNPID (`7:1:G:T` vs `7:1_G_T`); agents then see an empty SuSiE run | open | convert the panel IDs (`plink2 --set-all-var-ids @:#_$r_$a`, tutorial ch7); code fix in LOG N12 | LOG N12 |
| A10 | 2026-11-19 | gap | load | `io.load` / `gwaslab-agent io load` has no keyword or flag for 11 reserved columns the internal loader maps (`t`, `f`, `q`, `i2`, `phet`, `dof`, `snpr2`, `test`, `HR`, `HR_95L`, `HR_95U`), and the public names differ from the registry keywords (`or_`, `beta_95l`) | fixed | `references/columns.md` (generated) shows the real flag per column and says to use a formatbook or rename otherwise. Fixed 2026-11-19: `io.load` takes all 11 (`hr`, `hr_95l`, `hr_95u`, `t`, `f`, `dof`, `q`, `test`, `snpr2`, `phet`, `i2`); `test/test_load_keywords.py` | |
| A9 | 2026-11-17 | gap | multiple studies | `SumstatsMulti` has no `save`; a multi GSF is written by `to_gsf`, while a single study uses `save(fmt="gsf")` | skill | `references/workflows/cli-and-python.md`; save guide Troubleshooting. Code: add `SumstatsMulti.save` (still open) | LOG N8 |
| A8 | 2026-11-17 | trap | load / plotting | v4 form `gl.Sumstats(path, fmt=...)` still used in `examples/7_visualization/`; agents copy it | skill | `references/workflows/cli-and-python.md`. Code: switch `examples/7_visualization/` to `gl.load` (still open) | LOG N7 |
| A7 | 2026-11-17 | bug | save VCF | `save(fmt="vcf", bgzip=True)` leaves the uncompressed `.vcf` next to `.vcf.gz` | fixed | `io/sumstats/export._bgzip_tabix_md5sum`; `test/test_io_to_formats.py` | LOG E7 |
| A6 | 2026-11-17 | bug | save SSF | `ssf_meta=True` writes `x.ssf.tsv.gz.ssf.tsv-meta.yaml`; GWAS-SSF expects `<data file>-meta.yaml` | fixed | `io/sumstats/export.py` (`<data file>-meta.yaml`); `test/test_io_to_formats.py` | LOG E6 |
| A5 | 2026-11-17 | trap | save | v4 `to_format` / `to_gsf` / `to_pickle` still work on `Sumstats`, so agents keep using them | skill | `references/workflows/cli-and-python.md`. Code: decide whether v5 keeps the aliases (still open) | LOG N5 |
| A4 | 2026-11-17 | bug | load `chr@` files | `chrom_pat` is ignored for `chr@` split files; every chromosome loads | fixed | `io/sumstats/read_table._read_one_file`; `test/test_load_split_files.py` | LOG E5 |
| A3 | 2026-11-17 | bug | load `chr@` files | `gl.load("t2d_chr@.tsv.gz")` with no folder fails ("Please input a valid path"); `./t2d_chr@...` works | fixed | `io/sumstats/read_table._process_inpath_and_load_header`; `test/test_load_split_files.py` | LOG E4 |
| A2 | 2026-11-17 | gap | manifest | `viz.plot_region` `needs` lists only CHR, POS (also needs P or MLOG10P); `ops.get_lead` `needs` is empty | open | `needs` is all-of only; "P or MLOG10P" needs new syntax in `common/registry.py:check_needs` | LOG N2 |
| A1 | 2026-11-17 | trap | basic check | `basic_check(remove=False)` still drops rows with out-of-range statistics (`check_sanity` always removes) | skill | basic-check guide Troubleshooting → `references/tasks/basic-check.md` | LOG N1 |
