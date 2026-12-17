# GWASLab v5 architecture

Status: v5 architecture with the shared L0 genomic contracts and L1 business I/O in place.

Audience: coding agents. GWASLab v5 is maintained and operated by agents, so this document
optimises for predictability and low search cost, not for human shortcuts. Every rule has one
correct form. When the existing code and this document disagree, this document wins and the
code is migrated. Agents operate GWASLab through the plugin in [§11](#11-agent-plugin).
This document supersedes the conflicting parts of `src/gwaslab_agent/dev_principles.txt` and of
the v4 CLI (listed in [§10](#10-superseded-rules)).

## 1. Design goals

1. **CLI first.** Every capability is an *op*. The operation catalog gives its stable ID
   and the corresponding CLI and Python calls. Fixed workflows are declarative pipelines
   run by the same CLI ([§4](#4-interfaces-cli-first)).
2. **One declaration per op.** An op is declared once; the CLI parser, the pipeline schema,
   `describe` output, the manifest, the reference docs and the skill references are
   generated from it.
3. **One place per concept.** Each function, constant and file format has exactly one
   defining module. An agent finds it with one search, by name.
4. **Location is derivable.** From what a function does you can name its layer, package,
   module and CLI command without searching. From a module path you know what it may import.
5. **Dependencies point down only.** No import cycles. Enforced by `import-linter`.
6. **One syntax per construct.** One import form, one function signature shape per layer,
   one logging path, one error path, one way to locate package data.
7. **Cheap to start, load and test.** Help and operation catalog queries import no
   `gwaslab` module. `import gwaslab_agent` loads class definitions; implementations load
   when an op runs ([§7.4](#74-budgets)).
8. **pandas at boundaries, polars inside hot paths.** Every function takes and returns
   pandas DataFrames; functions on the measured hot path use polars internally. One
   implementation per function, no `engine=` switch ([§7.1](#71-polars-accelerators)).
9. **One multi-study object.** `SumstatsMulti` holds N ≥ 2 studies; pairwise ops are ops on
   it that require N = 2 ([§3](#l4-sumstats)).
10. **Reproducible by default.** Every op records its resolved parameters; any result can be
    replayed as a pipeline ([§4.9](#49-provenance-and-replay)).
11. **v5 is a breaking release.** Use the v5 import paths and op-based CLI. Data boundaries
    continue to support 7-digit STATUS codes ([§9](#9-compatibility)).
12. **No hidden assumptions about the study.** Species, genome build, trait, ancestry and
    data modality belong to each study's metadata (`meta["gwaslab"]`: `species`,
    `genome_build`, the trait, `inferred_ancestry`, `study_type`). Every op that depends
    on one reads it from there; no code assumes human, one build, one trait, one ancestry
    or GWAS-only data. A default (human, unknown build) is set once at load and logged.
    - *Species*: chromosome names and numbers, sex chromosomes and MT come from
      `schema/chromosomes`; no literal `23/24/25` or `"X"` outside it.
    - *Build*: coordinates mean nothing without a build; references are keyed by
      (species, build); changing build is an explicit op (liftover), never implicit.
    - *Trait*: one `Sumstats` is one trait; several traits are a `SumstatsMulti`, labelled
      from metadata. Cross-trait ops (rg, colocalization, stacked plots) take N studies.
    - *Ancestry*: reference panels (LD, allele frequencies, LD scores) are chosen by the
      study's ancestry; studies of different ancestries are a `SumstatsMulti` with one
      ancestry each, never pooled implicitly.
    - *Modality*: GWAS, molecular QTL (eQTL, pQTL, ...) and fine-mapping results share one
      variant schema; modality-specific columns (molecular phenotype ID, tissue) are
      optional schema columns, not separate classes.

## 2. Layers

```
L5  entry       _gwaslab_agent_catalog/  ->  (gwaslab_agent_cli/ | gwaslab_agent/__init__.py)
L4  facade      (sumstats/ | phenotype/)  ->  api/  ->  pipeline/
L3  features    extension/  ->  analysis/        viz/
L2  pipeline    qc/  ->  harmonize/  ->  ops/
L1  resources   io/  ->  reference/
L0  foundation  algorithm/        common/  ->  schema/
```

`A -> B` inside a layer: B may import A, never the reverse. A module may import only its
own layer (respecting that order) or lower layers. Anything not listed is forbidden.

| Layer | Package | May import (gwaslab) |
|---|---|---|
| L0 | `algorithm/` | `algorithm/` only. No `Log`, no I/O, no pandas column names |
| L0 | `common/` | `common/` only |
| L0 | `schema/` | `common/`, `algorithm/` |
| L1 | `io/` | L0 |
| L1 | `reference/` | L0, `io/` |
| L2 | `qc/` | L0, L1 |
| L2 | `harmonize/` | L0, L1, `qc/` |
| L2 | `ops/` | L0, L1, `qc/`, `harmonize/` |
| L3 | `extension/` | L0 only (vendored code stays close to upstream) |
| L3 | `analysis/` | L0–L2, `extension/` |
| L3 | `viz/` | L0–L2 |
| L4 | `sumstats/`, `phenotype/` | L0–L3 |
| L4 | `api/` | L0–L3, `sumstats/`, `phenotype/` |
| L4 | `pipeline/` | L0–L3, `sumstats/`, `phenotype/`, `api/` |
| L5 | `_gwaslab_agent_catalog/` | Reads installed catalog data without importing the execution package |
| L5 | `gwaslab_agent/__init__.py` | L4 (`sumstats/`, `phenotype/`, `api/`) plus L0–L1 supporting names (`schema/chromosomes`, `common/settings`, `common/log`, `reference/download`, `io/formatbook`), the public `io` facade and `_gwaslab_agent_catalog` through `gwaslab_agent.catalog`; never `analysis/` or `viz/` at import (`run_susie_rss`, `rank_based_int` resolve on first access) |
| L5 | `gwaslab_agent_cli/` | `_gwaslab_agent_catalog` at startup, plus `gwaslab_agent.common.registry` and L4 when executing an op |

`Sumstats` and `SumstatsMulti` exist only in L4. Code below L4 never imports them, not
even under `TYPE_CHECKING`. Ops are declared only in L4.

## 3. Package map

Individual-level phenotypes have a separate L4 facade, `phenotype/`, alongside
`sumstats/`. Both depend on lower layers independently. The sample key, analysis
population and ownership of each operation are specified in the
[phenotype architecture](docs/phenotype/architecture.md).

Each entry describes what belongs there. `gwaslab-agent dev docs` generates the source file tree,
public definitions, explicit re-exports and operation IDs in `docs/reference/modules.md`.

### Ownership: one home per capability

Every capability is implemented in exactly one module (its *owner*); everything else calls the
owner. A new capability gets a row here before it gets code. The rules below are checked by
`gwaslab-agent dev structure --check` and ruff (§6); what still breaks them is listed as debt in
`test/structure_baseline.json` and `pyproject.toml`, and debt only shrinks.

Rules:

1. **One owner.** No second implementation of an owned capability, and no two top-level
   functions or classes with the same name in `gwaslab` (the `api/` op wrapper of an
   implementation is the one allowed pair).
2. **Dependencies point down** (§2), and inside a package too: `viz` is
   `plots`/`report` → `layout` → `layers` → `prepare` / `themes`; in `io/formats` the
   composite readers (`tracks`, `regional`) sit above the single-format readers, which sit
   above chromosome handling, which sits above `compress` / `tabular`.
3. **The outside world has one door each**: processes through `common/process` (`run_process`,
   `stream_process`; L0 so formats and harmonize can use it too; finding binaries, R packages and
   their versions in `common/tools`; R scripts with result tracking in `analysis/runners`),
   HTTP through `common/download` (and the GWAS Catalog client on top of it),
   `matplotlib.pyplot` only in `viz/layout`.
4. **Ops are thin.** An `@op` in `sumstats/mixins`, `sumstats/multi_mixins` or `api/`
   resolves inputs, calls the implementation, records the step. Algorithms live in the lowest
   layer that can hold them.
5. **One study is N = 1.** A feature that exists for one study and for several (LD inputs,
   fine-mapping inputs, leads, plots) has one code path that takes N studies.
6. **No dead code.** A module is imported, defines an op, or is registered by name (viz
   layers, themes); otherwise it is deleted. No v4 compatibility shims (§9 lists what is
   kept on purpose).
7. **Small units.** A new function has at most 120 lines and a module at most 1000
   (`gwaslab-agent dev structure` fails on 121 and 1001); existing larger ones are baselined and
   may only shrink.

| Capability | Owner | Notes / debt (to be merged into the owner) |
|---|---|---|
| Individual scores and chromosome totals | `io/prs` | PLINK sample IDs, sums and denominators |
| Individual PRS evaluation | `algorithm/core/prs`, `analysis/prs_evaluation` | Array models and common-sample comparisons |
| PRS evaluation figures | `viz/plots/prs` | Distributions, discrimination, group contrasts and comparisons |
| Run an external program (PLINK, bcftools, MAGMA, R, ...) | `common/process` | |
| Find external binaries and R packages, their versions | `common/tools` | |
| Run an R script with expected outputs and a run log | `analysis/runners` | `analysis/r/coloc`, `ccgwas` build their own `Rscript` command lines |
| HTTP requests and downloads, md5 | `common/download` (`http_get`, `get_json`, `stream_download`; `NetworkError`) | |
| GWAS Catalog API and summary-statistics downloads | `reference/gwascatalog` (`client`, `sumstats_download`) | REST API v2 provides association and trait queries. The client validates complete pagination before caching known loci, and the downloader resolves study directories to files. Analysis modules turn responses into tables |
| Write a result table to `out` | `io/formats/tabular` | |
| Write a figure | `viz/layout/save` | `pipeline/outputs` saves figures itself |
| Allele complement, palindromes | `algorithm/allele` | |
| Statistic conversions (P, MLOG10P, Z, BETA/SE) | `algorithm/core/conversions` | |
| Chromosome tables (species, sex chromosomes, NCBI accessions) | `schema/chromosomes` | `io/formats/chromosome_*` keeps its own maps |
| Chromosome notation detection and conversion | `schema/chromosomes`, `io/formats/contigs` and `chromosome_mapper` | Format codecs extract labels and share schema rules for matching |
| Genomic regions `CHR:START-END` | `schema/region` | |
| Reserved columns, dtypes, STATUS | `schema/` | |
| Read genotypes / LD from VCF, PLINK, matrix files | `io/formats/genotypes`, `matrix`, `ld` | LD consumers retain their analysis-specific selection and effects alignment |
| SuSiE-RSS fine-mapping | `algorithm/finemapping/susie` (maths), `analysis/susie` (per-locus run) | `analysis/r/susie` runs susieR itself (`backend="R"`) |
| Colocalisation (coloc.abf, coloc.susie) | `algorithm/finemapping/coloc` (maths), `analysis/coloc` (per-locus run) | `analysis/r/coloc` runs coloc itself (`backend="R"`) |
| Two-sample Mendelian randomization and Steiger directionality | `algorithm/core/two_sample_mr` (numerical methods), `analysis/two_sample_mr` (instrument and result tables) | `analysis/r/twosample_mr` adapts TwoSampleMR for the R backend. Both backends use the same Steiger calculation. |
| Genomic SEM (multivariable LDSC S/V, SEM fit) | `algorithm/sem` (maths: `ldsc_multi`, `model` lavaan syntax, `fit` DWLS/sandwich, `nearpd`, `gwas` batched per-SNP fits), `analysis/genomicsem` (LD scores, wide table, gcov file, result table, SEM GWAS → `Sumstats` via `run_sem_gwas`) | `extension/ldsc` is the LDSC program (pairwise h2/rg), not GenomicSEM's LDSC |
| r² from genotypes | `algorithm` (target `algorithm/ld`) | computed in `ops/ld` and `analysis/ld_matrix` |
| LD clumping | `algorithm/population/clumping`, `analysis/clumping` | Native kernel consumes packed founder calls from the shared genotype readers. `analysis/clumping_native` owns panel alignment and report assembly. |
| Match ordered LD to sumstats variants | `analysis/ld_sources` | Shared by single- and multi-study fine-mapping |
| Fine-mapping inputs per locus (N studies) | `analysis/finemap_inputs` | Single-study `ld_matrix`/`ld_load` and multi-study `match_ldmatrix` share locus slicing and filelist publication |
| Op registry, manifest schema | `common/registry` | |
| Logging (records, levels, sink, verbosity) | `common/log` | free `print`/`redirect_stdout` in the CLI; throwaway `Log()` below L4 (81 sites); ~25 unused `log_*` helpers |
| Step start/finish lines, timing, step records | `@op` in `common/registry` | `with_logging`, `harmonize_step`, manual "Start to"/"Finished" lines (90 sites) |
| Contract checks (columns, arguments, tools) | `@op` from `needs` / `requires` | `check_col`, `check_arg`, `_has_columns`, `start_cols`, `check_tools` in decorators |
| Schema invariants (dtypes, `STATUS`) | `schema/`, applied at load and IO boundaries | `ensure_status_int` called inside steps |
| Data quality checks | `qc/sanity_check` ops | |
| Settings, data directories | `common/settings` | `reference/download` keeps `set/get_default_directory` |
| Sumstats load / save / GSF | `io/sumstats` | |
| Plot styling | `viz/themes` | |
| Label placement without overlap | `viz/prepare/label_positions` | |

### L0 `algorithm/`
Pure numerical functions on scalars and numpy arrays: statistic conversions (P, MLOG10P,
Z, BETA/SE, OR), lambda GC, power, HWE, h2 conversion, meta-analysis maths, ABF, SuSiE-RSS,
coloc, Genomic SEM, winner's curse, allele complement and palindromes, lead windows, signal density, F_ST. Test:
*would this function make sense in a paper's supplementary code, with no DataFrame column names?*
`algorithm/STYLE.md` remains valid. Subpackages: `core/`, `heterogeneity/`,
`finemapping/`, `allele/`, `leads/`, `density/`, `population/`, `sem/`.

A third-party method rewritten for GWASLab (not copied) lives here, not in `extension/`, and
meets every L0 rule: STYLE.md, tests, and checks against the original's outputs (reference
values in the tests, so they run without the original). The module docstring names the
source and version and carries the original's copyright notice and licence when its
licence requires one (BSD and MIT do). Examples: `finemapping/susie` (susieR 0.14.2, BSD-3),
`finemapping/coloc` (coloc 5.2.3, GPL-3, the licence of GWASLab), `sem/` (GenomicSEM 0.0.5, GPL-3; lavaan 0.6-19 parameter tables and Matrix 1.6-5
`nearPD`, both GPL ≥ 2, reproduced from their behaviour).
Upstream code copied with few changes goes to `extension/` instead.

### L0 `common/`
Infrastructure with no GWAS knowledge.

| Module | Content |
|---|---|
| `registry.py` | `@op` decorator, registry, schema extraction from signature + NumPy docstring, step recording |
| `errors.py` | `UsageError`, `InputError`, `DependencyError`, `OpError` (each may carry a `hint`); exit codes (§4.5) |
| `frames.py` | `to_polars` / `to_pandas` via Arrow; the only place DataFrames change library |
| `log.py` | `Log`: records, levels, sink, verbosity, `muted()`, message helpers (§5.4) |
| `version.py` | version info |
| `settings.py` | user settings, data and temp directory resolution, description updates |
| `package_data.py` | `DATA_DIR`, the only way to locate `gwaslab_agent/data/` from library code |
| `download.py` | HTTP streaming download, md5 check |
| `paths.py` | output path construction; per-run temp directories under the settings temp dir |
| `patterns.py` | regex constants (SNPID, rsID) |
| `formatting.py` | `format_bytes`, `format_duration` |
| `kwargs.py` | kwargs merging helpers (shrinks to nothing as `*_kwargs` parameters go, §5.8) |
| `tools.py` | detection of external binaries and R packages |
| `numpy_doc.py` | docstring parsing and merging |

### L0 `schema/`
The sumstats data model, used by every layer above. v4 scatters it across `qc_check_datatype`,
`qc_build`, `g_vchange_status`, `util_in_filter_value` and `bd_common_data`, which is why
`ops`, `io`, `hm` and `bd` all import `qc` today.

| Module | Content |
|---|---|
| `headers.py` | reserved columns: kinds, headers, packs, the registry and its API (below); data in `data/headers/` |
| `dtypes.py` | datatype checks and casts (`check_datatype`, categorical helpers), driven by `headers` |
| `status/` | STATUS field registry (`fields`), named reads and writes (`code`), legacy (`legacy`) and hm_code (`hm_code`) mappings (below), the IO boundary (`boundary`: `ensure_status_int`, `frame_for_output`, `write_status`) and the generated docs tables (`doc`) |
| `build.py` | genome build codes, normalisation, build ↔ assembly, species compatibility |
| `chromosomes.py` | species chromosome tables, chr ↔ number ↔ NCBI RefSeq maps, sex chromosomes |
| `region.py` | the one parser for `CHR:START-END` (1-based, inclusive) |

#### Reserved columns (`schema/headers`)

Every fact gwaslab knows about a reserved column lives in one registry. v4 kept a part of
it in `reserved_headers.json` and the rest as literals in their users: the load keywords in
`format_config`, the sanity dtypes and ranges in `check_sanity`, the columns to flip in
`qc/flip`, the shared wide-table columns in `ops/merge`, the column order in `harmonize/casting`.
The JSON also had two dtype fields (`Datatype`, `ValidDtypes[0]`) that disagreed, so
loading cast `POS` to `int64` (failing on NA) while the docs said `Int64`.

**What the registry answers**, one question per consumer:

| Use | Consumers | Fields |
|---|---|---|
| naming and docs | `load`, docs, CLI, agent references | `name`, `keyword`, `description` |
| storage | `load`, GSF, pickles, `merge`, polars conversion | `dtype`, `polars`, `accept` |
| validation | `check_sanity`, `check_datatype` | `range`, integer or float, `values` (enums), `pattern` (SNPID, rsID) |
| allele semantics | `flip`, `merge` alignment, `harmonize` | `flip`, `pair`, `bound` |
| layout | column order, wide tables, `save` | `group`, declaration order, `shared` |

**Two levels: a kind says how a value behaves, a header names a column.** Storage, range
and flip depend on what a value is, not on its name: `BETA`, `BETA_RANDOM` and `BETA_G`
behave alike, and so do `EAF`, `EAF_CASE` and `EAF_CONTROL`. A header names its kind and
states only what differs.

```json
"kinds": {
  "effect_additive": {"dtype": "float64", "polars": "Float64", "accept": "float",
                      "range": [-100, 100], "flip": "negate"},
  "effect_ratio":    {"dtype": "float64", "polars": "Float64", "accept": "float",
                      "range": [0, 100], "flip": "invert"},
  "allele_freq":     {"dtype": "float64", "polars": "Float64", "accept": "float",
                      "range": [0, 1], "flip": "complement"},
  "count":           {"dtype": "Int64", "polars": "Int64", "accept": "int",
                      "range": [0, 2147483647], "flip": "none"}
}
"headers": {
  "BETA":     {"kind": "effect_additive", "group": "effect", "keyword": "beta",
               "description": "effect size beta"},
  "BETA_95L": {"kind": "effect_additive", "group": "effect", "bound": ["BETA", "lower"]},
  "EAF_CASE": {"kind": "allele_freq", "group": "freq", "description": "EAF in cases"},
  "EAC":      {"kind": "count", "group": "freq", "pair": "NEAC"}
}
```

| Kind | `flip` | Headers (examples) |
|---|---|---|
| `effect_additive` | negate | BETA, BETA_95L/U, BETA_RANDOM |
| `effect_ratio` | invert | OR, HR and their bounds |
| `allele_freq` | complement (1 − x) | EAF, EAF_CASE, EAF_CONTROL |
| `stat_signed` | negate | Z, T, Z_RANDOM |
| `direction` | reverse each sign | DIRECTION |
| `allele_freq_difference` | negate | DAF |
| `frequency`, `stat_unsigned`, `pvalue`, `mlog10p`, `se`, `real`, `count`, `integer`, `variant_id`, `chrom`, `position`, `status`, `label` | none | MAF, CHISQ, F, P, Q, P_HET, MLOG10P, SE, N, SNPID, CHR, POS, STATUS, STUDY |
| `allele` | swap with `pair` | EA ↔ NEA |

Rules:

- Casts go to the kind's `dtype`, never to any other entry. A header may override `dtype`
  or `range` (INFO: `[0, 2]`); the override is visible in the registry, not in a consumer.
- `accept` is a dtype class (`int`, `int64`, `float`, `string`, `arrow_string`, `category`,
  `bool`), tested with the pandas type predicates, not a list of dtype names: float32 and
  `Float64` are valid floats, and a valid column is left as it is. `int64` is the 64-bit
  integers only; STATUS uses it because a v5 code does not fit in 32 bits.
- Flips are derived: `flip_plan(columns)` returns `(column, op, pair)` for every present
  column. A `bound` follows its estimate and swaps lower ↔ upper when the op is negate or
  invert (new lower = −old upper, 1 / old upper). `pair` swaps two whole columns (EAC ↔
  NEAC). `qc/flip` and the `merge` alignment run the same plan, so a registered column
  cannot be left unflipped.
- Groups give the column order (`key`, `region`, `allele`, `status`, `reference`, `freq`,
  `effect`, `stat`, `pvalue`, `sample`, `quality`, `heterogeneity`, `qtl`, `finemap`,
  `annotation`, `provenance`, then declaration order inside a group) and the wide-table layout: groups marked `shared`
  (`key`, `allele`) appear once, every other column once per study.
- Study suffixes have one parser: `get("BETA_2")` returns the `BETA` header and study 2.
  Other qualifiers are not guessed from the name (`N_EFF` is not a count): each such
  column is registered.

**Packs.** Headers are declared in packs under `data/headers/`, one file per domain:

| Pack | Columns |
|---|---|
| `kinds.json` | the kinds |
| `core.json` | variant key, alleles, STATUS, frequencies, main statistics, sample sizes |
| `meta.json` | random-effects and heterogeneity columns |
| `qtl.json` | molecular phenotype ID, tissue, tensorQTL columns (`P_PERM`, `BETA_G`, …) |
| `finemap.json` | PIP, credible sets, `LOCUS`, `N_SNP` |
| `annotation.json` | gene and known-variant annotation (`GENENAME`, `KNOWN_*`, `NOVEL`) |
| `provenance.json` | `STUDY`, `TRAIT`, `ANCESTRY`, `TEST`, `FILE` |
| `passthrough.json` | formatbook targets read but not interpreted (plink `FID`, `IID`, `CM`, …) |

The registry merges the packs at import and raises on a duplicate name or keyword, an
unknown kind, a `pair` or `bound` pointing nowhere, or an override outside the kind's
`accept`. Extensions add a pack with `headers.register(pack)` under the same checks.

**Unregistered columns** (`other=` in `load`, columns an op leaves behind) are kept as read:
no cast, no range check, ordered after the registered columns. `flip` names every
unregistered numeric column it leaves alone in the step's warnings, so an allele-dependent
column is never left unflipped silently.

**API.** Consumers call these and hold no column lists of their own:

```python
from gwaslab_agent.schema import headers

headers.get("EAF_2")            # Header (study suffix resolved) or None
headers.canonical_dtype(col)    # the only cast target: load, GSF, pickles, merge, check_sanity
headers.cast_frame(df)          # cast registered columns outside their accept class
headers.check_frame(df)         # dtype report for check_datatype
headers.sanity_range(col)
headers.flip_plan(columns)      # qc/flip and merge alignment
headers.order(columns)          # sort_column, wide tables, save
headers.load_keywords()         # keyword -> header; io/sumstats/format_config is built from it
headers.table()                 # the reserved-columns docs page, agent references, CLI listing
```

`load` keeps its explicit column parameters (`beta=`, `se=`, …) as user API; a test checks
that they equal `load_keywords()`. Decisions (2026-11-18):

- EA/NEA stay `category` until the §7.1 conversion benchmark says otherwise.
- Every float statistic is canonical `float64`; float32 and `Float64` are accepted as read.
- `I2_HET` is the heterogeneity column (named like `P_HET`); `I2` is a deprecated header
  until its producers (`ops/meta`, MR-MEGA, `load` keyword `i2`) write `I2_HET`.
- formatbook targets: tensorQTL columns are registered in `qtl.json`; sample-file and
  tool-internal columns (plink `FID`, `IID`, `CM`, gemma `L_REMLE`, …) are passthrough.

#### STATUS code (`schema/status`)

`STATUS` is the per-variant record of what gwaslab checked, concluded and changed: one
`Int64` column, NA only where a merged study lacks the variant (`STATUS_i`, §3 `io/sumstats`).
It replaces the v4 7-digit decimal code; old codes are converted at the boundaries (§9).

**Where a fact goes.** A fact that is the same for every row is not in STATUS.

| Store | Holds | Examples |
|---|---|---|
| meta | the study and the references used | build summary, species, coordinate system, sample size, reference paths and versions |
| step records (§4.9) | ops run, their parameters, counts | `daf_tolerance`, `maf_threshold`, `remove=`, rows removed; whether `check_sanity` ran |
| ordinary columns | numbers; annotations looked up in external lists | DAF, RAF, INFO, HapMap3, HLA, gene names |
| STATUS | the discrete per-variant verdict of a gwaslab check or repair | align, strand, duplicate, panel match |

STATUS values carry no parameters: the threshold behind `panel = af_discordant` is in the
step record of the op that wrote it, the panel in `meta.references`. The table-state flags
`meta["is_harmonised"]` and `meta["is_sorted"]` (GWAS-SSF metadata fields, `"Unchecked"` in a
new object) are stored, not computed: `harmonize` sets both to true, `basic_check` and
`sort_coordinate` set `is_sorted` to true, `liftover` sets both to false and `rsid_to_chrpos`
sets `is_sorted` to false. No op reads them; the step records (§4.9) are the authority on
what ran. No op
writes a second copy of a STATUS field as a column (the v4 `STRAND` column of
`infer_strand` is removed; `status.decode` shows it).

**Layout.** 16 hex digits, one field per digit (two for the bitmasks):

```
15       14   13     12     11      10     9      8     7    6    5       4      3       2       1–0
version  dup  stats  panel  filled  build  snpid  rsid  chr  pos  allele  align  source  strand  fixed
```

State fields use `0` for unchecked, so a fresh STATUS is `version << 60` with every other
field `0`. Bitmasks (`stats`, `filled`, `fixed`) use `0` for "nothing flagged".

| Hex | Field | Values | Written by |
|---|---|---|---|
| 15 | `version` | `1` this layout; only 1–7, so the value stays positive. v4 codes are < 10⁷ and so never collide | `schema/status` |
| 14 | `dup` | 1 unique, 2 duplicate kept, 3 duplicate to remove, 4 multiallelic site | `remove_dup` |
| 13 | `stats` (bits) | `0x1` P/MLOG10P out of range, `0x2` BETA/SE/Z out of range or Z–P mismatch, `0x4` EAF, `0x8` N/INFO | `check_sanity` |
| 12 | `panel` | 1 found, AF concordant; 2 found, AF discordant; 3 found, AF not compared; 4 not found; 5 multiple matches; 6 EAF or panel AF missing | `check_af`, `infer_strand`, any reference-VCF lookup |
| 11 | `filled` (bits) | `0x1` EAF from panel, `0x2` BETA/SE from OR or Z, `0x4` P/MLOG10P from Z, `0x8` N filled; partial fills only, whole-column conversions are step records | `fill_data` |
| 10 | `build` | 1 hg19, 2 hg38, 3 CHM13, 4 unknown (checked), 5 liftover unmapped; legacy `19`/`38`/`13`/`98`/`97`, and `0` ↔ `99` | `set_build`, `infer_build`, `liftover`, `rsid_to_chrpos` |
| 9 | `snpid` | 1 original in CHR:POS[:NEA:EA] form, 2 original in another form, 3 built CHR:POS:NEA:EA, 4 built CHR:POS, 5 missing (v4 digit 3 tells the two original forms apart) | `fix_id` |
| 8 | `rsid` | 1 original, 2 assigned from reference, 3 missing, 4 invalid format, 5 conflicts with reference | `fix_id`, `assign_rsid` |
| 7, 6 | `chr`, `pos` | 1 valid, 2 invalid, 3 missing (unmapped rows: missing, with `build` 5) | `fix_chr`, `fix_pos`, `liftover`, `rsid_to_chrpos` |
| 5 | `allele` | 1 SNP, 2 insertion, 3 deletion, 4 MNP, 5 long indel (not normalized), 6 EA = NEA, 7 non-ACGT, 8 missing, 9 indel of unrecorded type (converted v4 code without alleles) | `fix_allele`, `normalize_allele` |
| 4 | `align` | NEA vs REF now: 1 match, 2 flip, 3 rc, 4 rc + flip, 5 ambiguous indel (both alleles on REF), 6 rc ambiguous, 7 not on reference, 8 no reference (CHR/POS not in FASTA) | `check_ref`, `infer_strand` (indels), `align_to_template`, `merge_studies`; `flip_allele_stats` sets it to 1 and records the change in `fixed` |
| 3 | `source` | what settled `align`: 1 FASTA, 2 panel AF (indel orientation), 3 reference sumstats, 4 panel REF/ALT | `check_ref`, `infer_strand`, `align_to_template`, `merge_studies` |
| 2 | `strand` | palindromic SNPs: 1 not applicable (other SNPs, indels), 2 forward (inferred), 3 reverse (inferred), 4 MAF too high, 5 not in panel, 6 blocked: `align` not settled, 7 EAF or panel AF missing, 8 assumed forward, 9 assumed reverse, A skipped (drop mode) | `infer_strand`, `flip_allele_stats` |
| 1–0 | `fixed` (bits) | `0x01` EA/NEA swapped, `0x02` reverse-complemented, `0x04` strand flipped, `0x08` normalized, `0x10` lifted over, `0x20` CHR/POS from rsID; `0x40`, `0x80` reserved | `flip_allele_stats`, `normalize_allele`, `liftover`, `rsid_to_chrpos` |

A new field or value goes into a reserved value first; a new layout increments `version`,
and decoding dispatches on it. Writing or testing a value a field does not define (a reserved
bit, an int that would spill into the next digit) and `new_status(version=)` outside 1–7 raise
`ValueError`. For a bit field `0`, `"none"` and an empty set all mean no bit set.

**Rules.**

- The registry `schema/status.FIELDS` is the only definition: position, value names, owner
  ops, dependencies. The StatusCode docs page, `lookup_status`, `summary`, and the legacy
  and hm_code mappings are generated from it.
- An op writes only the fields it owns (table above).
- Writing an upstream field resets its downstream fields to `0`, applied by `schema/status`,
  never by the op: `chr`, `pos`, `allele` → `align`, `source`, `strand`, `panel`, `dup`, and
  built `snpid` values (3–4); `align` → `strand`. The reset applies where a checked value
  changes (not on a first check, unchecked → value, which only records what is known),
  or on every written row with `set_status(..., data_changed=True)`, which ops that change the
  coordinates or alleles themselves pass (`liftover`, `normalize_allele`, `rsid_to_chrpos`):
  a state that stays `valid` does not show that the data moved. `build` resets nothing
  (naming a build does not move a variant). `liftover` also sets `fixed` `0x10`.
- `strand` requires a settled `align`: palindromic SNPs whose `align` is 2–4 get
  `strand = 6`, never a silent skip.
- Outside `schema/status` code uses field and value names only:
  `status.is_(s, align="match", strand=["forward", "not_applicable"])`,
  `status.set(s, mask, align="match", fixed={"swapped"})`, `status.get(s, "allele")`,
  `status.decode(s)` (one named categorical column per field). No digit positions or
  regex patterns.
- Eligibility conditions shared by several ops are named presets in the registry
  (`coords_ok`, `harmonised`, `switched`), defined once. (v4 defines "harmonised"
  differently in `io/sumstats/export` and `qc/fix_sumstats`.)
  `coords_ok`: `chr` and `pos` valid. `harmonised`: `coords_ok`, `allele` SNP or indel,
  `align` match, `strand` not applicable, forward or assumed forward, or a SNP whose reverse
  strand was flipped (`fixed` `strand_flipped`). `switched`: `harmonised` and `fixed` has
  `swapped`, `rc` or `strand_flipped`. `harmonised` counts indels oriented by panel AF, which
  the v4 export count never did.
- Functions are `is_status`, `set_status`, `get_field`, `decode_status`, `new_status`
  (names unique in the package, §3 Ownership rule 1); `status.is_`, `status.set`,
  `status.get`, `status.decode`, `status.new` are aliases.
- Users filter with `ops.filter_status(preset=... | <field>=..., keep=True)`;
  `ops.filter_value` exposes `status_<field>` columns to SQL.
- Build: the per-row `build` is authoritative; `meta.genome_build` is its summary (the one
  value, or `mixed`). `set_build`, `infer_build` and `liftover` write both; loading checks
  that they agree, warns and recomputes the summary if not.

**Interoperability.**

- `from_legacy` / `to_legacy` convert v4 7-digit codes at GSF/pickle load and export;
  `legacy_view(s)` displays them. `to_legacy(from_legacy(c)) == c` for every code v4 writes;
  the exceptions are listed in `legacy.LEGACY_MERGES` and tested exhaustively. v4 merges some
  cases, which map to the weaker value with a log line: digit 6 `8` (rc ambiguous or not on reference), digit 6 `2` from `5` (the flip
  is lost), digit 5 `3` after normalisation (may be a SNP), digit 3 `0`/`4`.
  `to_legacy` passes v4 7-digit codes and NA through and, like `from_legacy`, raises
  `ValueError` for codes that are neither v4 nor v5.
- v5 → v4 loses: `dup`, `stats`, `filled`; `panel` except what digit 7 implies (not in
  panel, ambiguous indel found); `source` 3–4; `fixed` `0x10`/`0x20`; `align` 8 no reference
  (→ unchecked) and 6 (→ 7 not on reference); `allele` 2–3 (→ 9 indel), 4 (→ 5), 6/8 (→ 7);
  `rsid` 2/5 (→ original), 3 (→ unchecked); `snpid` 3/4 (→ 1/2), 5 (→ unchecked); `chr`/`pos`
  3 (→ invalid); `strand` 6/A (→ unchecked), 7 (→ 5), 8/9 (→ 2/3).
- `to_hm_code` / `from_hm_code` map to and from the GWAS Catalog harmonisation codes; every
  code is a function of STATUS alone:

| hm_code | STATUS |
|---|---|
| 1 / 2 | `strand` 2, `fixed` without / with `0x01` |
| 3 / 4 | `strand` 3 (`fixed` `0x04`), without / with `0x01` |
| 5–8 | as 1–4 with `strand` 8 / 9 |
| 9 | `strand` A |
| 10–13 | `strand` 1 (SNP); `fixed` `0x01` and `0x02` give the four combinations |
| 14 | `chr`/`pos` 2–3, or `allele` 6–8 |
| 15 / 16 | `panel` 4 or `strand` 5 / `panel` 5 |
| 17 | `strand` 7 |
| 18 | `strand` 4 |
| `hm_coordinate_conversion` `rs` / `lo` | `fixed` `0x20` / `0x10` |

`from_hm_code` fills `align`, `source`, `strand`, `fixed` and `panel` (and `allele` 8 for code 14, so the code converts back); other fields stay `0`.

**Audit of the v4 writers** (2026-11-18). The first three are fixed on the 7-digit code
(`test/schema/test_status_writer_fixes.py`); the rest are resolved by the new layout (§8 step 18):

- `set_build` and `rsid_to_chrpos` passed `int(b) * 3` where `b * 3` was meant: `set_build("19")`
  wrote build `97` (unmapped), `"38"` wrote `94`.
- `fix_pos` mapped CHR valid + POS invalid to digit 4 `2` (both invalid) instead of `4`, and
  CHR invalid + POS invalid to `4`.
- `fix_chr` set `986` → `520` on every row: with `remove=False` unrecognised CHR labels were
  marked valid, and CHR valid + POS invalid became `2`. Digit 4 now uses full maps that set
  one of the two states and keep the other (`qc/fix_helpers`).
- Values never written but read: digit 5 `1`, `2` (read by `flip`, `fix_id`) and `7`;
  digit 6 `7` (read by `flip`). Digit 3 only ever holds `9`, `6`, `8`; rsID is never
  validated and `assign_rsid` writes nothing.
- Non-palindromic SNPs are never looked up in the panel, so absence from the panel is
  invisible (docs/HarmoniserComparison.md); `panel` makes it `0` (unchecked), not "passed".

### L0 genomic data contracts

`schema/chromosomes` owns species, chromosome aliases and versioned RefSeq contigs.
`schema/build` resolves assembly aliases within a species. The resolved assembly is
separate from the legacy code, where `99` can mean unknown or encode TAIR9.
`schema/region` defines the half-open, zero-based interval used for file queries.
The existing public region string and variant positions remain one-based.
`schema/ancestry` classifies population labels and owns the 1000 Genomes population
to superpopulation mapping.

`schema/genomic` combines source declarations into resolved metadata. It retains
the original declarations and their sources, reports contradictory known species
or builds, and keeps population labels from separate sources. Unknown metadata
can accompany raw data. Readers check the context they need when resolving a query.
Genotype blocks contain ordered variant and sample tables, a variant-by-sample
matrix, a counted allele per variant, a scale declaration and NaN for missing calls.

### L1 `io/`

The public namespace is `from gwaslab_agent import io`. Its typed interfaces select a
codec from the built-in registry. File and sidecar resolution, encoding,
validation and file publication belong here. GWAS data are returned without
constructing study objects. CLI and pipeline consume the same codecs.

#### Format adapters

Format adapters take local paths. They read raw contig names from the header,
index, or records using `contigs`, and resolve them through the L0 chromosome
rules. Exact file labels are kept for querying; ambiguous aliases are reported.
Indexed VCF/BCF queries seek directly into the requested interval. Other VCF
queries scan the file. The legacy `ChromosomeMapper` path interface uses the
same contig discovery primitive.

| Format family | Owner and capabilities |
|---|---|
| Plain, gzip/BGZF and Zstd text | `compress` provides stream access. gzip decompression can read BGZF as a sequential stream. Indexed queries use the native backend. |
| Delimited tables and Parquet | `tabular` handles delimited text and header scanning. `parquet` handles single files, partitioned datasets and Arrow metadata for GSF. Sumstats column mapping and GSF version semantics live in `io/sumstats`. |
| BED, BEDPE, FASTA, GTF, chain, bigWig and bigBed | Single-format adapters preserve their existing coordinate and read/write conventions. `regional` and `tracks` assemble those inputs. |
| VCF/BCF, PLINK BED and PGEN | `genotypes` returns ordered genotype blocks. VCF reads GT and retains all ALT labels. PLINK uses its ordered sidecars and existing pgenlib reader. PGEN can return stored dosages. |
| Numeric and LD matrices | `matrix` reads text, NPY, sparse NPZ and binary layouts. `ld` adds PLINK 2 order files, statistic and coding declarations, and versioned LD bundle read/write. Signed PLINK matrices require an explicit REF or major-allele convention. |
| LDSC, Popcorn, GREML | `ldsc_results` owns each result parser and uses the shared text stream. |

### L1 `reference/`

Reference resource lookup and downloading supply paths to IO. Panel selection
uses the L0 build and population rules. `io/formatbook` owns local formatbook
decoding. The PLINK/BGEN sidecars and per-chromosome rsID stores are decoded by
`io/formats`. Coordinate matching and allele alignment remain in harmonization
and analysis. The external PRS-CS process reads its LD reference directly.

The [genomic data I/O guide](docs/GenomicIO.md) documents the Python entry points.
Raw study tables and their metadata can be read without constructing a
`Sumstats` object. Existing CLI study commands construct objects at the API
layer. Analysis and pipeline exchange files use the same local codecs.

### L2 `qc/`
Standardisation of one sumstats table: `fix_sumstats` (fix_id, strip/flip_snpid,
remove_dup), `fix_chr_pos` (fix_chr, fix_pos), `fix_allele` (fix_allele, normalize_allele),
`flip` (flip_allele_stats), `sort` (sort_coordinate, sort_column), `fix_helpers` (shared
STATUS/polars helpers), `sanity_check`, `build` (infer and sync
build on data), `fill` (derive missing statistics from present ones), `normalize_args`,
`pipeline` (the shared basic-check pipeline).

### L2 `harmonize/`
Alignment of sumstats against references: `assign_rsid` (with `lookup_table`: VCF/BCF →
lookup tables, `assign_lookup`: matching), `rsid_to_chrpos`, `check_ref`, `harmonize`
(shared STATUS helpers), `check_af`,
`infer_af`, `lookup_cache`, `plan_report` (run plans written to the log), `run_plan` (lookup run planning, time estimates,
calibration), `liftover` (chain parsing in `io.formats.chain`, point mapping in
`algorithm.core.liftover`), `casting` (align to a template or
another study, allele flipping).

### L2 `ops/`
DataFrame operations that are neither standardisation nor alignment: `filter`, `signals`
(lead, top), `merge` (N-way study merge, uses `harmonize/casting`), `meta`, `density`,
`simulate`, `gc`, `ess`, `power`, `h2`, `winners_curse`, `abf_finemapping`, `annotate`
(nearest genes), `hapmap3` (HapMap3 variant selection), `ld` (LD joined to sumstats for
regional plots: r² from a VCF panel or an LD matrix + map; matrix/map loaders shared with
`analysis/`).
Maths goes to `algorithm/`; `ops/` maps columns to arrays and back.

### L1 `io/sumstats/`
Summary-statistics I/O: `load` (formatbook-driven reading, returns DataFrame + meta),
`export` (writing formatbook formats), `gsf` (`read_gsf`/`write_gsf`: DataFrame + meta),
`pipcs` (fine-mapping PIP/credible-set tables). No `Sumstats` objects here.

**GSF** is a parquet file with the meta JSON in the parquet key-value metadata
(`gwaslab_full_meta`): `gsf_version`, `build`, step records (§4.9); not the log (§5.4). Readers reject a
newer `gsf_version` with `InputError`.

A **multi GSF** (written by `SumstatsMulti.to_gsf`, read by `load_multi_gsf` /
`gl.load_multi([path])`) is one GSF file holding the wide merged table:

- columns: shared `SNPID`, `rsID`, `CHR`, `POS`, `EA`, `NEA` (the merged alleles), then
  every other column of study `i` with the suffix `_i` (`STATUS_1`, `BETA_1`, …,
  `STATUS_2`, …); `STATUS_i` is NA where study `i` lacks the variant;
- meta `gwaslab`: `gwaslab_object = "gwaslab_agent.SumstatsMulti"` (how readers tell it from a
  single-study GSF), `study_names` (study order = suffix order), `number_of_studies`,
  `keep_all_variants`, `group_name`, `genome_build`, the step records of the multi object,
  and `studies`: the full meta of every component study, in order;
- reading rebuilds each component `Sumstats` from its columns of the wide table
  (`ops.merge.split_study`), i.e. with alleles aligned to the merged alleles. Ops that
  read the component studies (`plot_compare_effect`, `extract_with_ld_proxy`) therefore see
  aligned studies after a round trip.

The CLI (`--in`) accepts one multi GSF or `n` single-study GSFs for `input="multi"` ops; a
multi GSF given to a single-study op is a `UsageError`.

### L3 `extension/`
Native implementations of third-party methods: `ldsc/` (port of GPL-3.0 LDSC), `mrmega/`
(clean-room implementation, provenance in `development/cleanroom/mrmega/`),
`gwas_sumstats_tools/` (port of Apache-2.0 code) (the GWAS Catalog client, GWASLab's own, is `reference/gwascatalog`). Imports only L0. In v4 several import higher
modules (`bd_download`, `qc_check_datatype`, `util_ex_gwascatalog`, Multi `engine`); those
calls are replaced by L0 helpers or the glue moves to `analysis/` (§8 step 3).

### L3 `analysis/`
Everything that runs or adapts an external method or service.
- `runners/`: `command.py`, `python.py`, `r.py`, `result_manager.py`, `wrapper_log.py`.
  Every external call goes through one runner.
- `r/`: one module per R package (`susie`, `coloc`, `hyprcoloc`, `mesusie`, `twosample_mr`,
  `ccgwas`).
- top level: one module per method (`ldsc`, `prscs`, `magma`, `mtag`, `scdrs`, `clumping`,
  `ld_matrix`, `ld_load` (LD matrices for fine-mapping), `match_ldmatrix`, `ld_proxy`, `prs`,
  `phewas`, `validate_ssf` (SSF output validation), `novel` (known-loci
  lookup via GWAS Catalog), `infer_ancestry`, `multisusie` (validated LD and optional Python backend), `susie` (built-in SuSiE-RSS
  backend), `coloc` (built-in coloc.abf / coloc.susie backend), `genomicsem` (Genomic SEM
  on the wide table), `gwascatalog`, `plink_filter`,
  `process_h5`).

### L3 `viz/`

Plotting is rebuilt, not moved. v4 state, measured on 2026-11-17:

- `_mqqplot` takes 196 parameters and draws five plot types selected by substring tests
  on a `mode` string (`"m" in mode`, `"r" in mode`, `mode == "b"`); 70 `mode` branches in
  one module.
- `viz_aux_params.txt` (6 055 lines) and `viz_aux_params_registry.txt` (2 415 lines) hold
  defaults with inheritance and per-plot/per-mode "banned" parameters, only to decide which
  of the 196 parameters apply to which plot.
- 39 distinct `*_kwargs` dict parameters (`save_kwargs` ×16, `fig_kwargs` ×14,
  `scatter_kwargs` ×10, `font_kwargs` ×9, ...).
- `_quick_fix` re-does QC (CHR, POS, P, MLOG10P) inside plotting and mutates the data.
- Polymorphic parameters: `anno` is `True`, `"GENENAME"` or a column name; `highlight` is
  a list or a list of lists; `scaled` switches between P and MLOG10P.
- Facade methods are `plot_xxx(self, build=None, **kwargs)`: no signature, no validation.

v5 model: **prepare → layers → layout**, one op per plot, no modes.

```
viz/
  prepare/     plot-ready data; pandas/numpy only, no matplotlib. One module per data shape:
               genome.py (cumulative x, chromosome spans), significance.py (thinning),
               region.py (window, LD join, lead), qq.py, density.py, compare.py
  layers/      draw one thing on one Axes: scatter.py, thresholds.py, highlight.py,
               labels.py (text placement), ld.py, recombination.py, genes.py, ld_block.py,
               arcs.py, signal_track.py (bigwig/bed), chromatin.py, ideogram.py
  layout/      figure.py (figure + grid from a layout spec), genome_axis.py,
               panel.py (Panel = x-domain + ordered layers), save.py
  themes/      gwaslab.yaml (the one theme), style_schema.yaml
  plots/       one plain function per plot; composes prepare + layers + layout
  report/      report.py, view_sumstats.py
```

Rules:

1. **One op per plot.** Single study: `plot_manhattan`, `plot_qq`, `plot_mqq` (Manhattan
   + QQ layout), `plot_region`, `plot_snp_density`, `plot_trumpet`, `plot_ld_block`,
   `plot_phenogram`, `plot_track`. Multi, N = 2: `plot_miami`, `plot_compare_effect`,
   `plot_compare_af`. Multi, N ≥ 2: `plot_stacked`, `plot_effect_multi`. From result files
   (`api/viz.py`): `plot_forest`, `plot_rg`, `plot_sankey`. Generic: `plot_panels`. No
   `mode` parameter anywhere.
2. **Prepare is data, render is drawing.** `prepare/` functions are tested on DataFrames.
   `layers/` functions take prepared data, an `Axes` and a resolved style section, draw,
   and return nothing. They never compute statistics, read files or touch other Axes.
3. **No QC inside plots.** `viz/plots/<plot>.py` holds a plain L3 function. Its op is the
   L4 method in `sumstats/mixins/viz.py` (or `multi_mixins/viz.py`, `api/viz.py`), which
   declares `needs`. Missing columns raise `InputError` naming the op that produces them
   (§4.1 `produces`). Plots never modify `self.data`.
4. **Semantic parameters only, at most ~15 per plot op.** They choose *what* is shown:
   `region`, `sig_level`, `highlight`, `highlight_window_kb`, `anno`, `build`, `out`,
   `style`, `style_overrides`, and plot-specific content inputs (`ld_vcf`, `gtf`,
   `show_recombination`). Everything about *how* it looks is style.
5. **Style is one validated mapping.** `style: str = "gwaslab"` is the theme in
   `viz/themes/` (or the path of a theme YAML file that overrides some of its keys); `style_overrides: dict[str, Any]` takes dotted keys from
   `themes/style_schema.yaml` (`"scatter.size": 4`, `"labels.fontsize": 8`,
   `"figure.size": [12, 4]`, `"save.dpi": 300`). Unknown keys or wrong types raise
   `UsageError`. This replaces every `*_kwargs` parameter and both v4 parameter files.
   `gwaslab-agent list styles` lists the themes; the keys and their types are in
   `themes/style_schema.yaml`.
6. **Fixed parameter types.** `anno: str | None` names the column used as label text (add
   `GENENAME` first with `ops.annotate_genes`); `highlight: list[str]` is variant IDs
   (per-study highlights in multi plots: `highlight_by_study: dict[str, list[str]]`);
   significance is always plotted from `MLOG10P`.
7. **Figure lifecycle.** Every plot op returns a `Figure` and writes `out` when given. No
   `plt.show()`, no global `rcParams` changes (themes apply through `plt.rc_context`), no
   display-suppression decorators. The CLI closes the figure after saving.
8. **Composition: one panel core for every multi-panel figure (core design).** Every
   figure with more than one Axes is built by the panel core in `viz/layout/`
   (`Panel` + `LayerCall` + `compose`); no plot creates its own grid with `make_figure`.
   - A `Panel` is one Axes: ordered layers or a draw step, its height/width ratio, its
     title, legend and colour-bar slots. Plots expose their drawing as a panel (or a
     `draw_x(ax, prepared, style)` the panel calls), so any plot can be a cell of another
     figure (QQ beside a Manhattan, a PIP panel under a regional plot).
   - Panels are arranged on shared coordinates: panels in one column share x (genome,
     region, or any coordinate with `decorate`); panels in one row may share y (MQQ: the
     QQ reuses the Manhattan y range; effect side panels share the variant rows).
   - Panel kinds (`viz/panels`, `kind:` in a layout) are the registry of ready panels; a
     kind may expand into several panels (an AlphaGenome bundle), and every layer loader
     is also a kind of the same name.
   - Figure-wide decorations (panel letters, aligned y titles, variant lines, colour bars,
     legend placement) are done once in the core, not per plot.
   `plot_mqq`, `plot_miami`, `plot_stacked` are fixed layouts in code; `plot_panels(layout:
   Path)` takes the same structure as YAML:
   ```yaml
   figure: {width: 12, height_ratios: [3, 1, 1]}
   panels:
     - layers: [{layer: scatter, data: region}, {layer: ld}, {layer: thresholds}]
     - layers: [{layer: genes, gtf: genes.gtf.gz}]
     - layers: [{layer: signal_track, file: atac.bw}]
   ```
9. **Performance.** `prepare/significance.py` thins non-significant points
   deterministically (pixel-bin aggregation below a style-defined `MLOG10P` floor), so
   Manhattan plots draw ≤ ~10⁵ markers regardless of input size. Scatter layers are
   rasterised in vector outputs.
10. **Tests.** `prepare/` on values; `layers/` on artist properties (counts, colours,
    positions); one image snapshot per plot op on a fixed fixture.
11. **One visual style: the gwaslab theme.** Every plot reads the same theme, so a
    Manhattan, a regional and a forest plot put side by side in a paper look like one
    figure set. v4 sets fonts, colours and sizes per plot (and per `mode`), so plots do not
    match each other.

#### Visual style (`themes/gwaslab.yaml`)

The theme targets journal figures (Nature/Cell/Science artwork guidelines) without
post-editing, in the GWASLab v4 colours:

| Element | Rule |
|---|---|
| Size | `figure.width` is `single` (89 mm), `onehalf` (120 mm) or `double` (183 mm); height from the plot's aspect ratio. No free inch sizes in defaults |
| Font | one sans-serif family (`Arial`, fallback `Helvetica`, `DejaVu Sans`); 7 pt text and tick labels, 8 pt axis labels, 9 pt bold lower-case panel labels (`a`, `b`, ...); no figure titles by default |
| Axes | left and bottom spines only, 0.6 pt; ticks outward, 0.6 pt; no grid; no background fill |
| Colour | every plot draws from 18 GWASLab v4 colours (listed at the top of `gwaslab.yaml`): the logo blues for the Manhattan chromosomes, pure red for leads and lead lines, deep red for highlights, navy for genes and tracks; one series order (deep red, blue, green, orange, purple) for leads, credible sets, highlights and categories; one scale for LD r² (5 fixed v4 bins, same colours in every plot); one diverging scale (deep red to blue) for effects and rg. Only chromatin states (Roadmap) and ideogram stains (UCSC) use outside colours |
| Lines and markers | significance thresholds: dashed, 0.8 pt, grey; scatter markers 3.5 pt, no edge; error bars 0.6 pt |
| Legends | one look for every plot (`layers.legend.draw_key`): no frame, theme font size, the title on its own line above the entries, entries in a row (wrapped left to right). Outside the axes: above, left-aligned (several keys side by side); right of the axes when another panel sits above. `legend.position` (`above`/`right`/`below`/`inside`/`none`), `legend.hide`, `legend.ncol` change it; each key has `gid="gl-key:<name>"`. The region r² colour bar sits above the panel, right-aligned (`colorbar.*`); track keys in a stack stay in the panel corner |
| Text | gene names in italics, above the genes; lead labels in italics at 40°; axis labels with units and `−log₁₀(P)` written the same way everywhere; no overlapping labels (one label-placement layer) |
| Output | vector by default for `.pdf`/`.svg` with editable text (`pdf.fonttype: 42`, `svg.fonttype: none`); 600 dpi for raster; white background; tight bounding box |

There is one built-in theme. A user theme file is a sparse override of `gwaslab.yaml`;
there is no other base. Slides and posters raise the size keys with `style_overrides`.

Enforcement:
- `viz/layers/`, `viz/layout/` and `viz/plots/` contain no colour, font, size or line-width
  literals; every visual value comes from the resolved theme (test greps for colour hex
  strings, named colours and `fontsize=` numbers outside `themes/`).
- Multi-panel figures resolve one theme for all panels; panels cannot carry their own theme.
- Snapshot tests render every plot op with `gwaslab` at `single` and `double` width and
  check font family, font sizes and palette from the artists, not only pixels.

Viz foundation as built (§8 step 8b.1), where it refines the design above:
- `resolve_style(style="gwaslab", overrides=None) -> Style` and `style_context(style,
  overrides)` (the `plt.rc_context`) live in `viz/themes/__init__.py`; there is no
  `layout/style.py`. `Style` is a read-only mapping of dotted keys; `style.section("ld")`
  is what a layer receives as `style_section`. Overrides may be dotted or nested.
- Figure size keys are `figure.width` (`single`/`onehalf`/`double` or mm),
  `figure.height` (mm) and `figure.aspect`; there is no `figure.size` in inches (the rule 5
  example). Style sections: `figure`, `font`, `axes`, `palette`, `chromosome`, `scatter`,
  `thinning` (rule 9), `thresholds`, `labels`, `highlight`, `ld`, `diverging`, `genes`,
  `errorbar`, `legend`, `colorbar`, `save`; `style_schema.yaml` is the list.
- No plot calls `ax.legend` or `fig.legend`: every legend goes through
  `layers.legend.draw_key(ax, handles, labels, name=, title=, style=)`, which places the keys
  of an axes together and again in `save_figure` (final layout). Layers that get only a
  style section read the active style (`themes.active_style()`, set by `style_context`).
- `layout/figure.make_figure` returns a `matplotlib.figure.Figure` (not pyplot-managed),
  so plot ops leave no pyplot state behind.
- Track and contact files are read by `io/formats/tracks.py` (`read_track`, `read_arcs`),
  not by plots.
- `plot_stacked` (8b.3) has two forms selected by `region` (not a mode): genome-wide
  Manhattan panels, or regional LD panels + optional PIP panel + one gene track. Study names
  are the y-axis titles (as in `plot_miami`); per-study content is `highlight_by_study`
  and `ld_vcfs`. Panels sharing a genome axis use `prepare.genome.merge_spans` for ticks
  and tones; with shared `offsets`, `genome_x` applies them to single-chromosome studies too.
- No re-export shims: `viz/components/` is deleted whole. gwaslab-alphagenome (which
  imports the v4 path `gwaslab_agent.viz.viz_aux_track_bundle`) imports
  `gwaslab_agent.viz.prepare.bundles` from v5.

### L4 `sumstats/`
Objects that hold sumstats in memory, and their ops.

| Module | Content |
|---|---|
| `sumstats.py` | `Sumstats(data: pd.DataFrame, meta: dict \| None = None)`, assembled from mixins |
| `mixins/io.py`, `mixins/qc.py`, `mixins/harmonize.py`, `mixins/ops.py`, `mixins/analysis.py`, `mixins/viz.py` | op methods; file name = CLI group. A large group composes `mixins/<group>_<family>.py` mixins (`AnalysisMixin` = `analysis_variants`, `analysis_ldsc`, `analysis_finemap`, `analysis_gene_score`) |
| `multi.py` | `SumstatsMulti`, assembled from mixins |
| `multi_mixins/multi.py`, `multi_mixins/ops.py`, `multi_mixins/analysis.py`, `multi_mixins/viz.py` | op methods on N studies; file name = CLI group |
| `meta.py` | metadata model; step records are written by `@op` (§4.9) |
| `summary.py` | `summary()` |
| `results.py` | `DownstreamResultManager` |
| `pickle.py` | `dump_pickle`, `load_pickle` for the current class layout (§9) |
| `doc_helpers.py` | docstring adaptation for op methods |

**Multi-study design.** v4 has `SumstatsPair` (2 studies, wide), `SumstatsMulti` (N, wide)
and `SumstatsSet` (N, long, subclass of `Sumstats`). Pair's merge is Multi's merge with
N = 2 (merge by CHR/POS, align alleles, flip, fill, suffix `_1`…`_N`), so v5 keeps one
class:

- `SumstatsMulti(studies: list[Sumstats], *, names: list[str] | None = None,
  keep_all_variants: bool = True)` holds the wide merged table in `.data` and the component
  `Sumstats` in `.studies`.
- Merge is one N-way operation in `ops/merge`: build the union (or intersection) of variant
  keys once, align every study to it with `harmonize/casting`, join in one pass, in polars.
- Pairwise ops (coloc, coloc-SuSiE, two-sample MR, MESuSiE, ccGWAS, Miami plot, AF and
  effect comparison) declare `n_inputs=2`; calling them with N ≠ 2 raises `UsageError`.
  N-way ops (meta-analysis, meta-regression, HyPrColoc, MTAG, multi-SuSiE, joint leads,
  stacked plot, multi-study effect plot) declare `n_inputs=">=2"`.
- One `run_meta_analysis` (v4 has one in Pair and one in Multi).
- `SumstatsSet` is removed: `SumstatsMulti.to_long()` returns a long DataFrame with a
  `STUDY` column; loading many files is `gl.load_multi(paths, fmt=...)`.
- `SumstatsT` is removed: aligning one study to a template is the op
  `harmonize.align_to_template(template: Path)`.

### L4 `api/`
Ops that do not act on a loaded object, as plain functions. One module per CLI group:
`io.py` (`load`, `load_multi`, `read_ldsc`, `read_gtf`), `reference.py` (`download_ref`,
`add_ref`, `remove_ref`), `config.py` (`init_config`, `show_config`,
`set_config`), `viz.py` (`plot_forest`, `plot_rg`, `plot_sankey`), `ops.py`
(`simulate_sumstats`, `calculate_power`).

### L4 `pipeline/`
| Module | Content |
|---|---|
| `spec.py` | pipeline YAML schema, loading, `${var}` substitution, validation against the registry |
| `runner.py` | executes a validated pipeline in memory, checkpoints, resume, result collection |
| `history.py` | converts step records into a pipeline (§4.9) |

Built-in pipelines are data: `gwaslab_agent/data/pipelines/<name>.yaml`.

### L5 `gwaslab_agent/__init__.py`
Public API (`gwaslab_agent.__all__`): `Sumstats`, `SumstatsMulti`, `Phenotype`,
`PhenotypeStudy`, the `io` facade, `catalog`, and the functions of `api/` (`load`,
`load_multi`, `read_prs`, reference, config, ops, phenotype, analysis and `plot_*`
functions). Supporting names are also exported: `__version__`, `show_version`,
`gwaslab_info`, `Log`, `options`, the chromosome-name helpers of `schema/chromosomes`
(`get_chr_list`, `get_chr_to_NC`, ...), formatbook and reference-registry helpers
(`get_format_dict`, `list_formats_with_descriptions`, `check_and_download`, ...),
`load_gsf` / `load_pickle` / `dump_pickle`, `generate_qc_report`, `rank_based_int` and
`run_susie_rss`. There is no `gl.run` and no `gl.version`: pipelines run with
`gwaslab-agent run` or `gwaslab_agent.pipeline.runner.run` (path inputs, `overrides=`), and the version
is `gl.__version__` / `gl.show_version()`. `__init__` imports no `analysis/` or `viz/`
module; names backed by them load on first use. It also enables pandas copy-on-write
(§7.3).

### L5 `gwaslab_agent_cli/`
| Module | Content |
|---|---|
| `v5.py` | command dispatcher and JSON query commands |
| `catalog_build.py` | generates and validates public calls, execution names and search data for the manifest |
| `build_parser.py` | builds the argparse parser for one op from its manifest entry |
| `execute.py` | sets `POLARS_MAX_THREADS`, then imports `gwaslab`, loads inputs, calls the op through the registry, saves outputs |
| `result.py` | stdout JSON result and exit codes |

The lightweight `_gwaslab_agent_catalog` reader serves the CLI and `gwaslab_agent.catalog` without
loading the execution package. The website renders the same manifest. Operation bodies live
in the Python API or its objects.

## 4. Interfaces: CLI first

### 4.1 Ops

An op is one user-level capability, declared exactly once in L4:

```python
# gwaslab_agent/sumstats/mixins/qc.py
from gwaslab_agent.common.registry import op

class QCMixin:
    @op(group="qc", input="sumstats", output="sumstats", needs=["CHR"], produces=["CHR"])
    def fix_chr(self, *, remove: bool = False, verbose: bool = True) -> "Sumstats":
        """Standardise chromosome notation.

Parameters
----------
remove : bool
    Remove variants with unrecognised chromosomes.
verbose : bool
    Write progress to the log.
"""
        from gwaslab_agent.qc.fix_chr_pos import fix_chr
        self.data = fix_chr(self.data, remove=remove, log=self.log, verbose=verbose)
        return self
```

The body always imports its implementation inside the body (§5.1), calls it with
`self.data`, assigns the result, returns. The `@op` wrapper checks `needs` and `requires`,
times the call and appends the step record to meta (§4.9).

`@op` fields:

| Field | Values | Meaning |
|---|---|---|
| `group` | `io`, `qc`, `harmonize`, `ops`, `analysis`, `viz`, `multi`, `reference`, `config`, `phenotype` | registry namespace used in stable op IDs |
| `name` | default: function name | op name; never differs from the Python name |
| `input` | `none`, `sumstats`, `multi` | what the op acts on |
| `n_inputs` | `2` or `">=2"`, only with `input="multi"` | number of studies accepted |
| `output` | `sumstats`, `multi`, `table`, `figure`, `value`, `files` | what it produces |
| `needs` | reserved column names; `A\|B` = one of them; `BETA_*` (multi only) = that column in every study | checked before running; missing → `InputError` with a hint naming the producing op. A need that depends on a parameter is checked with `check_needs` at the top of the op body |
| `produces` | reserved column names | columns the op creates or rewrites; the registry builds the column → op map for `needs` hints from it |
| `requires` | `tool:<binary>`, `tool:R:<package>`, `extra:<name>`, `ref:<registry name or parameter>`, `network`, `network:optional` (only for some parameter values or uncached files) | checked before running; missing → `DependencyError` (exit 4); `tool:<name>` is skipped when the call passes a parameter of that name (an explicit binary path, `plink2=...`) |
| `cite` | keys of `gwaslab_agent/data/citations.yaml` | published methods, tools and resources the op implements or calls; logged as "Please cite" at the end of the op, listed as `citations` in the manifest, `describe`, the CLI and pipeline results, the op reference pages and `docs/PaperReference.md`. Required for `analysis` ops and ops with a `tool:` requirement (`test/common/test_citations.py`) |
| `cite_when` | citation key → condition | references used only with some options (`{"dersimonian_laird": "random_effects=True"}`); the body calls `record_citation(key)` when the option is in effect, so the log and the CLI and pipeline results cite them only for those calls; listed as `citations_when` in the manifest and the docs. Every recorded key is declared (`test/common/test_citations.py`) |

`params_from=` and `name=` were transitional (steps 4–7) and are no longer used: every op has an explicit signature and its id is `<group>.<python name>`. Multi-study ops whose concept also exists for one study take the suffix `_multi` (`clump_multi`, `get_lead_multi`, `filter_value_multi`, `plot_effect_multi`, `calculate_ld_matrix_multi`).

Rules:
- `<group>.<op>` is unique across all input kinds, checked at manifest generation. When a
  concept exists for one study and for N studies, the multi op takes the suffix `_multi`
  (`plot_effect` / `plot_effect_multi`).
- All parameters keyword-only, fully annotated, documented in the NumPy docstring.
- Allowed types: `bool`, `int`, `float`, `str`, `Literal[...]`, `list[...]` of those,
  `dict[str, ...]` of those, `Path`, `Optional[...]`. Tables are passed as `Path`.
- Not allowed: callables, matplotlib objects, DataFrames, arbitrary objects, `**kwargs`,
  column-name parameters. Python-only needs (an existing `Axes`, a custom function) are met
  by calling the L2/L3 function directly.
- `out: Path` is a parameter of every op whose output is `table`, `figure` or `files`.

Output kinds:

| Output | Python return | CLI |
|---|---|---|
| `sumstats` | `self` (chainable; the object is modified) | written to `--out` as GSF |
| `multi` | `SumstatsMulti` | written to `--out` as multi GSF |
| `table` | `pd.DataFrame` | written to `out` (`.tsv`, `.tsv.gz`, `.parquet` by extension) |
| `figure` | `matplotlib.figure.Figure` | written to `out` (`.png`, `.pdf`, `.svg` by extension) |
| `value` | JSON-serialisable value | under `value` in the stdout result |
| `files` | `dict[str, Path]` | written under `out`, listed under `outputs` in the result |

`io.load(path: Path, fmt: str)` has `input="none"`, `output="sumstats"`.
`io.save(fmt: str, out: Path)` has `input="sumstats"`, `output="files"`.

### 4.2 Stable op IDs

| Concept | Python | CLI | Pipeline YAML |
|---|---|---|---|
| op | `ss.lead_variants(...)` | `gwaslab-agent loci lead` | `- op: ops.get_lead` |
| parameter | `ref_seq="hg19.fa"` | `--ref-seq hg19.fa` | `ref_seq: hg19.fa` |
| bool | `remove=True` / `False` | `--remove` / `--no-remove` | `remove: true` |
| list | `cols=["P", "BETA"]` | `--cols P BETA` | `cols: [P, BETA]` |
| dict | `style_overrides={"labels.fontsize": 9}` | `--style-overrides '{"labels.fontsize": 9}'` (JSON) | mapping |
| path | `Path` or `str` | path | path |

The manifest assigns CLI groups by task, except that `io` and `config` ops keep their op
group (`io.read_ldsc` → `gwaslab-agent io read-ldsc`), and records the public Python entry point.
Existing v5 command spellings, including the task-group spelling an `io` op had, resolve to
the same ID as aliases. CLI parameter flags use `-` for `_`, and each
record describes any Python adapter with a different signature.

### 4.3 CLI grammar

```
gwaslab <group> <op> [--in PATH]... [--out PATH] [op params] [global]
gwaslab-agent run <pipeline.yaml|builtin> [--in NAME=PATH]... [--out-dir DIR] [--set KEY=VALUE]... [--resume] [global]
gwaslab-agent list ops|topics|pipelines|formats|refs|styles
gwaslab-agent search [QUERY] [--topic TOPIC] [--input none|sumstats|multi]
gwaslab-agent describe <op-id> | <group> <op> | <pipeline>
gwaslab-agent version
gwaslab-agent dev manifest|skill-ref|docs [--check] [--root DIR]
gwaslab-agent dev structure [--check | --write-baseline] [--root DIR]
gwaslab-agent dev check [--root DIR] | audit OP_ID [--no-run] [--root DIR]
```

- Single-study ops take one raw summary-statistics file or GSF through `--in`. Specify
  raw input format, build and layout with `--input-format`, `--input-build`, and
  `--input-table-format`. Use `io load` for custom mappings and split files. Multi-study
  ops take one multi GSF or the required number of single-study GSFs.
- `--out` is required for `sumstats`/`multi` outputs. For other outputs `--out` is the op's
  `out` parameter.
- Global flags: `--quiet` (no log on stderr), `--log PATH`, `--threads N`, `--dry-run`
  (validate and print the resolved call, run nothing; a missing `--in` is an `InputError`,
  exit 3, as in a real run). Before running, `--out`/`--out-dir` must lie under a writable
  folder and the `--log` folder must exist, else `UsageError`; an unreadable `--in` is an
  `InputError`. The log is written to `--log` even when the op fails.
- List parameters take one or more values, and a repeated flag extends the list.
- `gwaslab-agent dev` writes generated files only under a root with a `docs/` folder (`--check`
  runs anywhere); unknown `dev` flags are a `UsageError`.
- Example chain, lossless through GSF:
  ```
  gwaslab-agent io load --path raw.tsv.gz --fmt regenie --out s.gsf
  gwaslab-agent qc basic-check --in s.gsf --remove --out s.gsf
  gwaslab-agent harmonize harmonize --in s.gsf --ref-seq hg38.fa --ref-rsid-vcf dbsnp.vcf.gz --out s.gsf
  gwaslab-agent viz plot-mqq --in s.gsf --out mqq.png
  gwaslab-agent io save --in s.gsf --fmt ldsc --out s        # prefix: writes s.ldsc.tsv.gz
  ```

A chain of single-op calls gives the same data as the same steps in one pipeline.

### 4.4 Pipelines (fixed workflows)

```yaml
pipeline: harmonize-standard
version: 1
description: Basic check, harmonise against a reference, plot, save.
params:
  sumstats_fmt: {type: str, default: auto}
  ref_seq:      {type: path, required: true}
  ref_rsid_vcf: {type: path, required: false}
inputs:
  sumstats: {kind: sumstats, fmt: "${sumstats_fmt}"}
steps:
  - op: qc.basic_check
    remove: true
    checkpoint: true
  - op: harmonize.harmonize
    ref_seq: ${ref_seq}
    ref_rsid_vcf: ${ref_rsid_vcf}
    checkpoint: true
  - op: viz.plot_mqq
    out: ${out_dir}/mqq.png
  - op: io.save
    fmt: gsf
    out: ${out_dir}/harmonized.gsf
```

Rules:
- `params` entries have `type` (`str`, `int`, `float`, `bool`, `path`, `list`), and either
  `required: true` or a `default`. An optional param without default resolves to `null`,
  and a step parameter set to `null` is omitted (the op default applies).
- `inputs` entries have `kind` (`sumstats` or `multi`), `fmt` (formatbook name or `gsf`)
  and, for tabular sumstats, an optional `load` mapping of further `io.load` parameters
  (`build`, column mappings, `other`, `nrows`, ...; not `path`, `fmt` or `verbose`),
  checked against the manifest and substituted like step values; inputs are loaded with
  `io.load` before the first step. `load` is part of the resume fingerprint.
- Step keys are the op's parameters plus `op`, `checkpoint` (bool) and, for multi-input
  pipelines, `on` (input name or list of names). A bare `on:` key, which YAML 1.1 reads as
  `true`, is taken as `on`.
- With several inputs, every step that reads a study sets `on`. A single-input op names one
  input and changes it in place for later steps. A multi-input op names two or more inputs
  (or one multi GSF input) and merges them; a later multi-input step whose `on` names the
  same set of inputs runs on that merged object (e.g. `ops.filter_value_multi` then
  `ops.run_meta_analysis` meta-analyses the filtered variants). The merged object is built
  when the first step on that set runs and is checkpointed with the inputs.
- Standalone ops that return a value, table or figure can run without an input binding.
  File-producing ops can run this way when the op declares an output path and the step
  supplies it. Phenotype workflows pass cohort paths as step parameters and return named
  files. A pipeline with only standalone steps can omit `inputs`.
- Steps run in order on in-memory objects; no intermediate files unless a step writes one.
- Substitution is `${name}` from `params`, `inputs` and `out_dir` only. No conditionals,
  loops or expressions; branching belongs in a shell script or Python.
- The pipeline is validated before the first step, and a malformed file is a `UsageError`:
  the structure, ops exist, parameters type-check, required params are set, `on` and
  `checkpoint` are valid, input and `io.save` formats are known, `requires` are met. After the
  inputs load and before the first step, `needs` are checked against the input columns and
  earlier steps' `produces`.
- `run.json` in the output directory is rewritten atomically after every step; its
  `params` are the resolved values of all pipeline params (`--set` values and defaults).

Built-in pipelines (`gwaslab_agent/data/pipelines/`, same schema): `qc-standard`,
`harmonize-standard`, `liftover`, `format-convert`, `ldsc-munge`, `plot-standard`,
`lead-and-novel`, `report`. They replace the v4 fixed 13-step flag order.

### 4.5 Machine contract

- stdout carries exactly one strict JSON object per invocation (non-finite numbers and
  missing values are `null`); only help (`gwaslab`, `--help`, `<group> --help`) prints
  on stderr with empty stdout:
  ```json
  {"op": "qc.basic_check", "status": "ok", "outputs": {"out": "s.gsf"},
   "value": null, "summary": {"rows_in": 1000000, "rows_out": 998312},
   "warnings": [], "elapsed_s": 12.4}
  ```
  On error:
  ```json
  {"op": "viz.plot_mqq", "status": "error",
   "error": {"type": "InputError", "message": "column MLOG10P missing",
             "hint": {"op": "qc.fill_data",
                      "command": "gwaslab-agent qc fill-data --in s.gsf --cols MLOG10P --out s.gsf"}}}
  ```
  `hint` is present when a known op fixes the error (missing `needs` column, missing
  reference, wrong N). For `run`, `steps` holds one such object per step; a failed run's
  error result also carries `pipeline`, `steps` so far and `failed_step`. For table ops,
  `summary.rows_out` is the returned table's row count.
- The log goes to stderr (and `--log`) through the `Log` sink (§5.4), never by redirecting
  stdout. No banner, no colours. The log is plain text whether or not stderr is a
  TTY; the machine-readable result is the stdout JSON.
- Never interactive. Network access only in ops whose `requires` lists `network` (always) or
  `network:optional` (only for some parameter values, or files not yet cached; the parameter
  descriptions say which).
- Exit codes (`common/errors.py`):

  | Code | Exception | Meaning |
  |---|---|---|
  | 0 | — | success |
  | 1 | other | unexpected failure (bug) |
  | 2 | `UsageError` | bad command, unknown op, invalid parameter, wrong N for a multi op |
  | 3 | `InputError` | missing or unreadable input, wrong format, missing `needs` column |
  | 4 | `DependencyError` | missing tool, extra, reference file or network |
  | 5 | `OpError` | the op failed on valid input (e.g. no variants left) |
  | 130 | — (`Interrupted`) | Ctrl-C; an op's `sys.exit(n≠0)` is exit 1 |

- `gwaslab-agent describe <op-id>` prints the op schema as JSON: public calls, summary,
  input/output kinds, `n_inputs`, `needs`, `produces`, `requires`, and
  for each parameter: name, CLI flag, type, default, required, choices, description.
  `describe <pipeline>` prints params, inputs and steps. Python's `gwaslab_agent.catalog`
  returns the same query result payload. The website and bundled skill use the same
  catalog records.

### 4.6 Python API (same ops)

```python
import gwaslab_agent as gl

ss = gl.load("raw.tsv.gz", fmt="regenie")
ss.basic_check(remove=True).harmonize(ref_seq="hg38.fa", ref_rsid_vcf="dbsnp.vcf.gz")
leads = ss.get_lead(sig_level=5e-8, window_kb=500)            # table -> DataFrame
fig = ss.plot_mqq(out="mqq.png")                               # figure -> Figure
ss.save(fmt="ldsc", out="s")  # writes s.ldsc.tsv.gz

multi = gl.SumstatsMulti([ss, ss2], names=["T2D", "BMI"])     # N >= 2
multi.run_coloc_susie(...)                                     # pairwise op, N == 2
long = multi.to_long()                                         # STUDY column

from gwaslab_agent.pipeline.runner import run                       # not re-exported as gl.run
result = run("harmonize-standard",
             inputs={"sumstats": "raw.tsv.gz"},                  # input name -> file path
             overrides={"sumstats_fmt": "regenie", "ref_seq": "hg38.fa"},
             out_dir="out/")                                     # run.json, checkpoints
```

- `gl.load` is the only way to read sumstats from a file; `Sumstats(data, meta)` takes a
  DataFrame.
- `sumstats`-output ops modify the object. Keep the original with `ss.copy()` first; it is
  cheap under copy-on-write (§7.3). There is no `inplace`.
- Library use below the facade imports the defining function directly
  (`from gwaslab_agent.qc.fix_chr_pos import fix_chr`) and follows the §5.3 shape.

### 4.7 Coverage

`gwaslab_agent/data/ops_manifest.json` is generated from the registry by `gwaslab-agent dev manifest`
and committed. Tests:
- every public method of `Sumstats` and `SumstatsMulti` and every public name in
  `gwaslab_agent/__init__.py` is an op, except an allow-list of object plumbing (`copy`,
  `__getitem__`, `__len__`, `summary`);
- `gwaslab-agent dev manifest --check`, `gwaslab-agent dev skill-ref --check` and `gwaslab-agent dev docs --check` pass;
- for every op, `describe` succeeds and `--dry-run` with minimal valid arguments succeeds;
- every built-in pipeline runs on the `test/raw` fixtures;
- `examples/10_cli/` uses only the v5 grammar.

### 4.8 Op surface

Every extra op is one more choice for an agent. v4 → v5 consolidation:

| v4 methods | v5 op |
|---|---|
| `filter_value`, `filter_in`, `filter_out` | `ops.filter_value(expr)`; exclusion is `NOT (...)` |
| `filter_region`, `filter_region_in`, `filter_region_out` | `ops.filter_region(region: str \| None, bed: Path \| None, keep: bool = True)`; exactly one of `region`/`bed` |
| `filter_flanking`, `filter_flanking_by_chrpos`, `filter_flanking_by_id` | `ops.filter_flanking(variant_ids: list[str], window_kb: int)`; position windows use `filter_region` |
| `filter_snp`, `filter_indel`, `filter_palindromic`, `exclude_hla`, `filter_hapmap3` | `ops.filter_variants(kind: Literal["snp", "indel", "palindromic", "hla", "hapmap3"], keep: bool = True)` |
| `fill_data`, `infer_eaf_from_maf`, `infer_eaf_from_maf2` | `qc.fill_data(cols: list[str])` |
| filtering on STATUS through `filter_value` arithmetic | `ops.filter_status(preset: str \| None, keep: bool = True, **fields)` (§3 `schema/status`) |
| `get_region_start_and_end` | internal helper |
| `anno_gene` | `ops.annotate_genes` |
| `abf_finemapping` | `ops.run_abf_finemapping` |
| `get_novel` | `analysis.get_novel` |
| `to_format`, `to_gsf` | `io.save(fmt=...)` |
| any `x` / `x2` pair | one op named `x` (§8 step 6) |

Rule: a new op is added only if no existing op covers it with a new `Literal` choice or
parameter. The manifest test fails if two ops share a docstring summary line.

### 4.9 Provenance and replay

Meta traces what happened to the table; the log (§5.4) tells a person the same story in
prose. Both come from the same calls, so they cannot disagree.

- `@op` appends one step record to `meta["gwaslab"]["steps"]` per outermost call. GSF
  carries the records; `load_gsf` and `gl.load(..., fmt="gsf")` restore them.

  | Field | Content |
  |---|---|
  | `index` | position in the list, also stamped on every log record written during the step |
  | `op`, `params` | op id and the explicitly passed parameters: path parameters as absolute paths, numpy numbers as numbers, Series/arrays/Index as lists; any other object as `"<type>"` |
  | `inputs` | input file fingerprints (stdlib `blake2b` of size + first and last 1 MB): path parameters, and files the op chose itself (`record_input`: the bundled chain of `liftover` as `chain_path`, a bridge chain as `bridge_chain_path`), which stay out of `params` so a replay chooses again |
  | `gwaslab_version`, `start`, `end`, `elapsed_s` | version and timing |
  | `rows_in`, `rows_out` | table rows before and after |
  | `changes` | computed by `@op` from the table before and after: `columns_added`, `columns_removed`, `dtype_changed` (column → old, new) |
  | `events` | structured events from the `Log` helpers (§5.4), e.g. `{"kind": "rows_removed", "n": 12, "reason": "duplicate", "op": "qc.remove_dup"}`; events of nested ops carry the inner op id |
  | `replayable` | false for `manual_edit` records and for records with a `"<type>"` parameter |

- Functions never write step records or events directly; they call the `Log` helpers and
  `@op` collects what they emit. Counts that other code needs (variants removed per
  sub-step, alleles flipped) are read from `events`, never parsed from log text.
- Assigning `Sumstats.data` or `s[...] = ...` outside an op appends a `manual_edit` record
  (rows and columns before and after, `replayable: false`). Only these two are recorded: an
  in-place edit of the frame (`s.data.loc[...] = ...`) leaves no record, and a replay gives
  the table without it. `--as-pipeline` stops at the first record that is not replayable
  and says so in the pipeline's `description`.
- A multi-input op that returns a new object (`ops.run_meta_analysis`) records its step on
  that object too, with the op's log lines, so a GSF written from it carries its history.
  `SumstatsMulti` has no `history()` yet.
- QC and harmonisation status (`basic_check` performed, which sub-steps ran) is derived
  from the step records by `sumstats/meta`; there is no second status store.
- Per-variant history is the `STATUS` code (§3 `schema/`); step records stay table-level
  and never hold row-level diffs.
- `gwaslab-agent io history --in s.gsf` prints the records as JSON;
  `--as-pipeline steps.yaml` writes them as a pipeline (the `io.load` record becomes the
  input's `fmt` and `load`; a recorded `out` becomes `${out_dir}/<file name>`), so an
  exploratory chain of CLI calls becomes a reproducible pipeline that runs from any
  directory and writes into its output directory.
- `gwaslab-agent run steps.yaml` with the original inputs reproduces the data; the run result
  includes a checksum of the output table for comparison.
- Randomness (simulation, bootstrap, tie breaking) takes `seed: int` and records it.

### 4.10 Long runs

- `run` writes `<out_dir>/run.json` after every step (status, outputs, timings) and a GSF
  checkpoint after steps with `checkpoint: true`.
- `gwaslab-agent run ... --resume` skips steps completed in `run.json` and restarts from the last
  checkpoint. Agents with command time limits split long jobs with `--resume` instead of
  raising timeouts.

## 5. Code conventions

### 5.1 Imports
- Absolute only: `from gwaslab.<package>.<module> import <name>`.
- Import from the **defining** module. No re-exports anywhere except `gwaslab_agent/__init__.py`.
- Every `__init__.py` below `gwaslab/` contains one docstring line and nothing else.
- Module-level imports, with exactly three exceptions, each always written this way:
  1. type-only imports under `if TYPE_CHECKING:`;
  2. in L4 op bodies, the implementation function is imported inside the body (every op,
     not some), which keeps `import gwaslab_agent` free of implementation modules;
  3. optional extras (`pysam`, `h5py`, `numba`, `pyBigWig`, `scikit-allel`, R bridges) are
     imported inside the function that needs them.
- `matplotlib` is imported only under `viz/`. `polars` is imported only in
  `common/frames.py` and the modules listed in §7.1.
- The only string references to code are the manifest and pipeline `op:` keys, both
  validated by tests. No `import *`, no `sys.modules` manipulation.

### 5.2 Naming
- Modules: `snake_case`, named for content, no layer prefix (`util_in_`, `viz_plot_`, `g_`,
  `hm_`, `bd_` are gone), no version suffix (`2`, `_v2`).
- Ops and public functions: `verb_object` (`fix_chr`, `get_lead`, `plot_mqq`,
  `run_abf_finemapping`, `show_config`). Private helpers: leading `_`. A function is public
  iff another package calls it.
- One name per concept (§5.8 vocabulary): `sumstats` for a DataFrame, `log`, `verbose`,
  `build`, `region`, `sig_level`, `window_kb`, `out`, `fmt`, `expr`, `seed`.
  `inplace` and `engine` do not exist.
- Column names come from the `schema/headers` registry; no string literals for reserved
  columns outside it except in tests, and no lists of columns grouped by role (statistics
  to check, columns to flip, shared columns, column order): those are registry queries.
- Filter expressions use SQL `WHERE` syntax evaluated by `polars.sql_expr`
  (`"P < 5e-8 AND CHR = 6 AND EAF BETWEEN 0.01 AND 0.99"`), everywhere: Python, CLI,
  pipelines.

### 5.3 Function shape per layer
| Layer | First parameter | Returns | Logging |
|---|---|---|---|
| L0 `algorithm/` | arrays / scalars | arrays / scalars | none |
| L0 `schema/` | DataFrame / Series / value | checked or converted value | none; raises |
| L1 | path, or DataFrame for writers | DataFrame / object | `log: Log` keyword-only |
| L2 | `sumstats: pd.DataFrame` | new `pd.DataFrame` (and a result object if needed) | `log: Log` keyword-only |
| L3 | `sumstats: pd.DataFrame` | DataFrame / result / `Figure` | same |
| L4 op | `self`, or none in `api/` | per output kind (§4.1) | `self.log`, or a new `Log` in `api/`; `verbose` is an op parameter applied to the `Log` |

- Below L4 functions never receive a `Sumstats` object and never mutate their input.
- All parameters after the first are keyword-only (`*`). `log` has no default.
- Below L4 there is no `verbose` parameter: verbosity is a property of the `Log` (§5.4).
  Exceptions: `Log` itself, `@op`'s `_call` and the `pipeline/` runner.
  Worker task tuples sent to other processes still carry the flag,
  since muting does not cross a process boundary.

### 5.4 Errors, logging and checks

#### Errors
- Invalid input raises an exception from `common/errors.py`. Never log-and-return `None`,
  never warn-and-return the input unchanged.
- No `print` outside `gwaslab_agent_cli/result.py`. Expected situations go to the result's
  `warnings`, not `warnings.warn`.

#### The log
The log is a human-readable progress record. It is not data: no code parses log text, and
nothing is decided by reading it (step records, §4.9, are the machine-readable history).

- Home: `common/log` (L0). One class, `Log`. It knows nothing about sumstats.
- Storage: one list of records `(time, level, message, op)`. `log_text` is rendered from the
  records on demand; there is no second copy.
- Levels: `info`, `warning`, `error`. `warning` and `error` are always shown; `info` is
  shown when the log is verbose.
- Verbosity belongs to the `Log` (`Log(verbose=...)`), set once by its creator.
  `log.muted()` returns a context in which `info` records are kept but not shown; it
  replaces throwaway `Log()` objects created only to silence a call and every
  `verbose=False` passed down. An op called with `verbose=False` runs its body inside
  `log.muted()`; an L4 entry point that is not an op (`Sumstats.__init__`, `load_gsf`,
  `SumstatsMulti.to_gsf`, ...) wraps its body in `log.muted_if(not verbose)`. `log.shows_info` says
  whether `info` lines are shown now, for the rare branch that only builds text to show
  (examples, previews). A guard that only wraps `log.write` is not written: records are
  always kept and the `Log` decides what is shown.
- Sink: where shown records go is set on the `Log`, not by the caller. Python API: stdout.
  CLI: stderr, as plain text whether or not stderr is a TTY (§4.5). No `redirect_stdout`.
- Who creates a `Log`: `Sumstats` / `SumstatsMulti` (one per object, copied with it),
  `api/` functions without an object, and `gwaslab_agent_cli`. Nothing below L4 creates one; it
  receives `log` as a required keyword-only argument (§5.3).
- Message vocabulary: the step start/finish lines are written only by `@op` (below). Inside
  a step, functions write details through a few helpers on `Log` — variants removed,
  column added or changed, shape — so the same event reads the same everywhere. Free text
  is allowed for anything else; there are no other `log_*` helpers.
- Indentation shows nesting: lines written inside an op are indented one level per op on
  the stack. Functions never write their own leading spaces or dashes.
- Link to meta: each record carries the index of the step it was written in, so
  `log.for_step(i)` shows the log of one step record (§4.9). The message helpers (variants
  removed, column added or changed, shape) also emit a structured event that `@op` stores
  in that step record's `events`; free-text lines do not.
- Saving: `Sumstats.log.save(path)` writes the rendered text. The log is not stored in GSF
  or pickles beyond the object's own copy; GSF carries step records.

#### Step lifecycle: `@op` is the only wrapper
`@op` (`common/registry`) is the one decorator around a step. For every call it:

1. checks the contract: `needs` columns, `requires` tools, extras, reference files and
   network (§4.1), raising before any work is done;
2. opens a `Log.section`: one start line `Start <group.op>: <summary> ... (vX)` (the
   version on the outermost call only), and logs the versions of the tools it checked;
3. runs the function; what it writes is indented one level and stamped with the op id;
4. closes the section: one finish line `Finished <group.op> in <s>s: <rows> → <rows> rows,
   <cols> → <cols> cols` (or `Failed <group.op> ...` and the exception propagates);
5. appends one step record to meta (§4.9), with the column changes it computed and the
   events the `Log` helpers emitted during the call.

`Log.section(title)` is the only writer of start/finish lines. `@op` opens one per call; a
composite op (`basic_check`, `harmonize`) opens one per sub-step it runs and records each
sub-step run or skipped with `log.log_substep(name, ran, reason)`, which emits a `substep`
event. Nesting is tracked with context variables (indent depth, current op): inner ops
write indented sections but only the outermost call is recorded as a step. No other
decorator writes start/finish lines, checks columns or tools, or updates meta.
Arguments a step cannot run without are required keyword-only parameters, not a
`must_kwargs` list. Build normalisation (`"19"`, `"hg19"` → `"19"`) is an explicit call in
the op body.

#### Checks: three kinds, three homes

| Kind | Example | Where | On failure |
|---|---|---|---|
| Contract | column present, argument given, tool installed | `@op`, from `needs` / `requires` / the signature, once at entry | raise (`InputError`, `UsageError`, `DependencyError`) |
| Schema invariant | dtypes, `STATUS` is `Int64`, reserved header names | `schema/` (`ensure_status_int`, `headers.cast_frame`), at the load and IO boundaries (`io/sumstats`, GSF, pickles) and on every `Sumstats.data` / `Sumstats[...]` assignment | cast, or raise `InputError` |
| Data quality | sanity ranges, consistency between columns | the QC ops `check_sanity`, `check_data_consistency` | report (result `warnings`, flagged rows); the user decides |

- Functions below L4 trust the contract and the invariants: no `_has_columns`,
  `check_col`, `start_cols` or repeated `ensure_status_int` calls inside them. A function
  that meets a missing column fails (pandas `KeyError`): it was called outside an op, or
  the op's `needs` is wrong. Through an op the same call raises `InputError` at entry.
- Composite ops (`basic_check`, `harmonize`) decide explicitly which sub-steps to run from
  the columns present (each sub-step's `needs`) and record each skipped sub-step with
  `log.log_substep(name, False, reason)`, e.g. `reason="no POS column"` (both through
  `qc.pipeline.run_substep`, which also opens the sub-step's log section); the composite
  itself does not fail for a missing sub-step column. The sub-steps never skip silently:
  called directly as ops, a missing column raises `InputError` at `@op` entry.

### 5.5 Files
- Shipped data lives in `gwaslab_agent/data/` and is located only via
  `gwaslab_agent.common.package_data.DATA_DIR` (CLI startup: §3 L5). No `Path(__file__).parents[n]`.
  This includes the header packs (`data/headers/`).
- Temporary files go only under the per-run directory from `common/paths.py` (settings temp
  dir), removed on success. Nothing is written to the current directory unless it is an
  `out` path.

### 5.6 Documentation
- NumPy docstrings per `docs/rules.md`. An op's docstring is its CLI help and `describe`
  text: summary line and every parameter required.
- The CLI and Python API reference pages in `docs/` are generated from the manifest; hand
  written pages cover concepts and tutorials only and never list parameters.
- Module docstring: layer and purpose in one line.

### 5.7 Tests

Tests serve three goals, each with its own kind of test: **correct values** (L0 against
independent oracles), **coverage** (L1–L3 per module on edge cases), **stable workflows**
(L4–L5 contracts and golden outputs). A test that only checks "runs without error" or
"column exists" covers none of them.

#### Layout
`test/` mirrors `src/gwaslab_agent/`: `test/<package>/test_<module>.py`. L0–L3 tests build
DataFrames directly; only `test/sumstats/`, `test/api/`, `test/pipeline/` and `test/cli/`
build objects or run ops.

```
test/
  conftest.py        session fixtures, autouse state reset, marker skips
  _support/          compare helpers, golden I/O, edge-case factories, oracle loaders
  fixtures/          small committed inputs
  golden/            expected outputs + generator script + README (source, version, tolerance)
  ref/               miniature reference set (one chromosome slice: FASTA, VCF, chain, rsID)
  algorithm/ common/ schema/                     L0
  io/formats/ reference/                         L1
  qc/ harmonize/ ops/ io/sumstats/               L2
  extension/ analysis/ viz/                      L3
  sumstats/ api/ pipeline/ cli/                  L4–L5
  compat/            current pickle round-trips, retired pickle paths and legacy STATUS (§9)
  contract/          cross-layer rules: §6 checks, manifest, docstrings, API ≡ CLI, test ↔ module map
```

A contract test (`test/contract/test_module_map.py`) maps every `src/gwaslab_agent` module to its
test file: `test/<dir>/test_<stem>.py` covers `<dir>/<module>.py` when `stem` is the module
path below `<dir>` with `/` as `_`, alone or followed by `_<topic>`; a subpackage is a target
too. Modules without tests and test files without a module are listed in
`test/contract/module_map_baseline.json`, which only shrinks. Out of scope by design: internals of vendored
`extension/` code (interface only) and pure drawing code (`viz/prepare/` and artist
properties are tested instead, §3 viz rule 10).

#### What each layer proves

| Layer | Proves | Oracle |
|---|---|---|
| L0 `algorithm/` | values are correct | (1) an independent implementation (scipy, statsmodels) or stored output of the reference tool (R, METAL, LDSC, MR-MEGA) with its version; (2) properties via `hypothesis`: flip twice = identity, P ↔ MLOG10P ↔ Z round trip, no underflow at P = 1e-300, palindrome rules symmetric under strand; (3) hand-worked small cases |
| L1–L3 | every branch handles the edge cases | parametrized over the named cases in `_support/edge_cases.py` (NaN in each column, empty frame, all-missing column, sex chromosomes, indels, palindromes, multiallelic, duplicate IDs); expected values written in the test, not recomputed by the code under test |
| L4–L5 | workflows are stable | each op gives equal results through the Python API and the CLI; each built-in pipeline matches its golden output on `test/raw`; `replay` of the recorded provenance reproduces the result exactly |

#### Cross-cutting rules
- **Accelerator parity.** Every op with a polars path (§7.1) runs the same inputs through
  the polars and the pandas path and compares them with `assert_stats_close`
  (`test/qc/_fix_sumstats_pandas_ref.py` is the pattern).
- **Tolerances per column and dtype**, declared once in `_support/compare.py` per header
  kind (`schema/headers`): relative for BETA/SE/OR/P, absolute for MLOG10P and frequencies,
  exact for IDs, CHR/POS, alleles, counts and STATUS; float32 never tighter than 1e-6. Tests that
  compare floats use these helpers, never `==`. dtype is part of the result: float32
  inputs stay float32 within tolerance, except through the canonicalizing ops
  (`check_sanity`, `basic_check`), which produce exactly the canonical dtype; integer columns with NA stay nullable integers,
  never float or object.
- **Error paths.** For invalid input an op raises the documented error class, leaves its
  input unchanged (§7.3) and writes no partial STATUS, columns or provenance step.
- **Isolation.** An autouse fixture in `test/conftest.py` restores mutable process state
  after each test: `options.paths`, the `harmonize/run_plan` caches, matplotlib rcParams and
  open figures. Read-only data caches keyed by path (GTF, HapMap3, recombination rates)
  stay, since they return copies or immutable frames; a new module-level cache is either
  of that kind or added to the fixture. Tests read shared inputs
  once (session fixtures) and write only to `tmp_path`. The nightly run uses random order
  to expose order dependence.
- **Golden outputs** compare a structured summary, not files or log text: sorted key
  columns within tolerance, dtypes, STATUS counts per field, row counts
  (`_support/golden.py`, stored as `test/golden/<name>/table.tsv` + `meta.json`). They
  change only through `scripts/update_golden.py`, which sets `GWASLAB_AGENT_UPDATE_GOLDEN=1` for
  the named tests; plain runs never write, and the diff is reviewed in the same commit.
  Each golden records its source (tool, version, command; gwaslab-agent version and commit when
  gwaslab produced it).
- **Test strength.** Coverage is reported per layer (`scripts/coverage_by_layer.py`); L0–L2 have a line-coverage floor that
  only rises (`test/coverage_floors.json`, measured on the CI coverage tier; `--check` fails below
  it, `--raise-floors` lifts it). L0 is also checked by mutation testing (`mutmut`, configured in `pyproject.toml` for
  `algorithm/` and `schema/`) nightly and before releases: surviving mutants are missing
  assertions.
- **Documentation runs.** Every code block in `docs/` guides, `examples/` and the agent
  plugin references executes (`test/test_docs_guides.py` is the pattern).
- **Viz snapshots** use the Agg backend, the bundled fonts and a pixel tolerance; they are
  generated in one pinned environment. Artist-property assertions come first, pixels last.
- **Performance.** The budgets of §7.4 cover start-up; per-op time and added memory (peak
  RSS minus RSS after loading) on a fixed 1M-row input run nightly, not in the fast tier
  (`test/perf/`, budgets in `test/perf/budgets.json`). The input is generated by
  `_support/synthetic.py` with a fixed seed, since `ops.simulate_*` need a genotype VCF.

#### Markers and tiers
Markers (registered in `pyproject.toml`; unregistered markers fail):

| Marker | Meaning |
|---|---|
| `network` | needs internet; every other test is refused remote connections (see below) |
| `manual_io` | large inputs or exhaustive examples selected explicitly for a local run |
| `tool` | `@pytest.mark.tool("plink2")`: skips when it is not on PATH. `test/conftest.py` puts the interpreter's `bin` first on PATH, so tools installed in the test environment are found without activating it |
| `extra` | `@pytest.mark.extra("matplotlib_venn")`: skips when the optional package is missing |
| `reference` | `@pytest.mark.reference("test/ref/x.vcf.gz")`: skips when the file is absent |
| `slow` | listed in `test/slow_tests.txt` (≥ 2 s, §6) |
| `snapshot` | image snapshot comparison |
| `perf` | per-op budgets on 1M rows; skipped unless `GWASLAB_AGENT_PERF=1` |

| Tier | Command | When |
|---|---|---|
| package | `pytest test/<package> -n 8` | while editing that package |
| local offline fast | `pytest test -n 8 -m "not slow and not network and not reference and not manual_io"` | before every commit |
| CI coverage | `python scripts/coverage_by_layer.py --check -- -m "not network and not manual_io"` | pushes and pull requests, including slow tests and small local reference tests |
| full automatic | `pytest test -n 8 -m "not manual_io"` | merges and releases |
| nightly | full automatic in random order, plus performance and mutation (L0) | scheduled (`.github/workflows/tests.yml`) |
| manual data workflows | `pytest test -m manual_io` | locally on demand with the required data |

- Environment problems are skips, never errors or failures. `reference` tests must also
  run against the miniature set in `test/ref/` (documented in its README, pinned by
  `SHA256SUMS`), so a machine without downloads still
  exercises harmonize and liftover; full-size references are fetched by a script that
  checks checksums.
- A test without `network` cannot reach a remote host: `test/conftest.py` refuses remote
  connections and name lookups in the test process and in its Python subprocesses
  (`test/_support/offline.py`), and fails the test even when the code under test catches the
  error. Pass a small fixture instead of a default reference that would be downloaded, such
  as `gtf=` for a gene track.
- Small fixtures live in `test/fixtures/`; benchmark inputs are generated by
  `ops.simulate` with a fixed `seed`, never committed.
- Test dependencies (`pytest`, `pytest-xdist`, `pytest-cov`, `hypothesis`) are in the `dev`
  extra; `mutmut` and `pytest-randomly` only where the nightly run installs them.

### 5.8 Parameter design

v4 patterns that cause bugs, with counts from 2026-11-17, and the v5 rule:

| v4 pattern | Count | Problem | v5 rule |
|---|---|---|---|
| Defaults evaluated at import: `log=Log()`, `chr_dict=get_chr_to_number()` | 97 | one `Log` shared by every call; stale tables | `log` is required keyword-only below L4; no call expressions or mutable objects as defaults |
| Facade methods `def plot_x(self, build=None, **kwargs)` | 33 | no signature, typos silently ignored | explicit signatures; `**kwargs` forbidden in ops |
| Column-name parameters `chrom="CHR"`, `pos="POS"`, `p="P"` | 74 `chrom=` alone | every function supports renamed columns nobody uses | functions read reserved names; renaming happens only in `load` |
| Same concept, different names: `windowsizekb` / `highlight_windowkb` / `windowsize`; `sig_level` / `threshold` | 172 / 22 / 2; 98 / 34 | agents guess wrong names | one vocabulary, unit in the suffix: `window_kb`, `highlight_window_kb`, `sig_level` |
| Polymorphic values (`anno=True\|"GENENAME"\|col`, list or list of lists) | — | type branches everywhere | one type per parameter; choices as `Literal[...]` |
| Mode strings tested by substring (`"m" in mode`) | 70 in mqq | adding a mode breaks others | separate ops; `Literal` for genuine variants |
| Switches that change units or semantics (`scaled`) | — | callers must know data state | data state lives in columns/meta; functions read it |
| Hidden fixing inside consumers (`_quick_fix` in viz) | — | silent data changes, double work | consumers declare `needs` and raise; only QC ops fix |
| Bare `except:` | 103 | swallows real errors | catch specific exceptions |
| Return `(result, log)` tuples | 11 | inconsistent return shapes | return the result only |
| `*_kwargs` dict parameters | 39 names | unvalidated pass-through | viz: `style_overrides` with schema; elsewhere explicit parameters |
| `inplace=False` implemented as `copy.deepcopy(self)` then filter | all `filter_*` | 10M-row copy to keep a few rows | ops mutate in place; call `copy()` (a deep copy) only when the original must be kept |

Additional rules:
- Units in names: `_kb`, `_bp`, `_mb`. No unitless windows or distances.
- Thresholds are floats on the P scale (`sig_level=5e-8`); several are `sig_levels: list[float]`.
- Genomic regions are `region: str` in `CHR:START-END` form, parsed by `schema/region.py`.
- Booleans are positive (`keep_all_variants`, not `no_merge`).
- A parameter is a `Path` or a registry name, never "path or keyword": reference files take
  `ref_path: Path` or `ref_name: str` as separate parameters.

## 6. Enforcement

- `import-linter` in `pyproject.toml`: a `layers` contract for L0–L5 and `forbidden`
  contracts for the same-layer orders of §2, for `extension/` → anything above L0, for
  `matplotlib` outside `viz/`, and for `polars` outside the §7.1 modules.
- `ruff` on `src/`: `TID252` (relative imports), `F403` (`import *`), `T201` (`print`,
  except `gwaslab_agent_cli/result.py`), `E722`/`BLE001` (bare or blind `except`),
  `B006`/`B008` (mutable or call defaults).
- Registry checks at manifest generation: allowed parameter types (§4.1), no `**kwargs`, no
  column-name parameters, vocabulary (§5.8), unique `<group>.<op>`, unique summaries,
  `needs`/`produces` columns exist in the `schema/headers` registry. Report-only until §8
  step 12, blocking afterwards.
- Header packs, in `test/schema/test_headers.py`, blocking from §8 step 19: the registry's
  import checks (§3 `schema/headers`), `load` parameters equal `load_keywords()`, every
  formatbook target registered or passthrough, every `flip` op implemented.
- Logging (§5.4), in `test/contract/test_checks.py`, each with a ratchet baseline until §8 steps
  13–17 finish:
  - the strings `"Start to"` and `"Finished"` appear only in `common/log`
    (`Log.section`); *(enforced)*
  - no `Log(` call below L4 (outside `sumstats/`, `api/`, `gwaslab_agent_cli/`, `common/log`);
  - no function below L4 has a `verbose` parameter, apart from the exceptions in §5.3;
    *(enforced)*
  - no `redirect_stdout` in `src/`; *(enforced)*
  - every registered op, run on the test fixture, writes exactly one start and one finish
    line.
  - no module outside `common/registry` (`record_step`) writes to
    `meta["gwaslab"]["steps"]`; *(enforced)*
  - no code reads `log_text` except renderers (`Log.show`/`save`, `viz/report`).
    *(enforced)*
- Checks (§5.4), in `test/contract/test_checks.py`: no `_has_columns`, `check_col`, `check_arg`,
  `start_cols` or `must_kwargs` in `src/`; `ensure_status_int` is called only by
  `schema/status`, `io/sumstats/load`, `sumstats/sumstats`, `sumstats/pickle` and
  `harmonize/casting`. *(enforced)*
- Style keys used by `viz/layers/` exist in `viz/themes/style_schema.yaml`.
- Tests: sub-`__init__.py` files are docstring-only; no `parents[` next to `"data"` under
  `src/gwaslab_agent`; budgets of §7.4.
- Test runs: `pytest test -n 8` is the quick run (default `-m "not slow and not manual_io"`, xdist
  `--dist worksteal`). `pytest test -n 8 -m "not manual_io"` is the full automatic run, used at
  merges and releases. `slow` comes from
  `test/slow_tests.txt` (tests ≥ 2 s), regenerated from `test/test_timings.log` with
  `scripts/update_slow_tests.py` after a full run on an idle machine. Tests read shared
  inputs once (session fixtures) and write only to `tmp_path`.
- The manifest is the public-API snapshot: any change to an op shows up as a manifest diff
  in the same commit.
- Structure (§3 Ownership), all in `test/contract/test_checks.py`:
  - ruff `TID251` bans `subprocess`, `requests`, `urllib.request` and `matplotlib.pyplot`
    outside their owners; modules not yet moved are listed under "debt" in
    `[tool.ruff.lint.per-file-ignores]`.
  - import-linter contracts for the inner order of `viz` and `io/formats`; current
    violations are `ignore_imports` marked as debt.
  - `gwaslab-agent dev structure --check`: duplicate top-level names, dead modules, functions over
    120 lines and modules over 1000 lines, against `test/structure_baseline.json`. A new
    violation fails; so does a baseline entry that no longer applies or has grown, so the
    baseline is rewritten (`gwaslab-agent dev structure --write-baseline`) only when debt shrinks.

## 7. Efficiency

### 7.1 polars accelerators

`Sumstats.data` is consumed by viz (matplotlib/numpy), analysis wrappers, L0 numpy code and
users, so v5 keeps one DataFrame type at every boundary (pandas) and uses polars *inside*
the functions where it pays off. Two full engines would double every function, as v4's
`*_polars.py` twins and `engine=` switches show.

Rules:
- The function keeps the §5.3 pandas signature. Inside: `to_polars` → polars expressions →
  `to_pandas`, through `common/frames.py` only; stay in polars across consecutive steps.
- One implementation per function: the polars implementation replaces the pandas one.
- A function enters the table only with a benchmark in `benchmarks/` on 1M- and 10M-row
  inputs showing ≥ 2× end-to-end speedup including both conversions, peak memory ≤ 1.5× the
  input size, and identical output on the test fixtures. Otherwise it stays pandas.

Accelerated (target list; each subject to the gate):

| Module | Functions | Why polars wins |
|---|---|---|
| `io/sumstats/load` | `load` | stays pandas: polars parsing was 3.7–4.5× faster on plain text but 1.9× on gzip at 10M, peaked at 2.5–3.0× the loaded frame (pandas 2.0–2.8×), and parses floats exactly where pandas' default parser is off by up to ~1e-12 relative, so output is not identical (§8 step 8) |
| `io/sumstats/export` | text formats in `save` | multithreaded writing, vectorised formatting |
| `qc/fix_sumstats`, `qc/fix_chr_pos`, `qc/fix_allele`, `qc/sort` | `fix_id`, `fix_chr`, `fix_allele`, `sort_coordinate`; `remove_dup` stays pandas: the row takes that build the intermediate tables dominate and are the same in both, so polars reached 2.2× (1M) and 1.9× (10M) with peak memory 3.8–4.3× the input (§8 step 8); `normalize_allele` stays pandas: it only touches variants whose STATUS marks them as unnormalized indels (0.2% of the synthetic rows), so pandas takes 0.04 s per 1M rows and polars reached 1.0× (1M) and 1.4× (10M) (§8 step 8) | string/regex and sort/unique over 10⁷ rows |
| `schema/dtypes` | checks and casts | stays pandas: the checks read only dtypes, and the casts are single `astype` calls that pandas already does in C; with the conversions polars was 1.2× (1M) and 0.6× (10M) (§8 step 8) |
| `ops/filter` | `filter_value`, `filter_region`, `filter_flanking`, `filter_variants` | SQL expressions replace `DataFrame.query(engine="python")` |
| `ops/merge` | N-way study merge | hash joins in one pass |
| `ops/meta` | meta-analysis over N studies | row-wise expressions over wide tables |
| `harmonize/casting`, `harmonize/check_af`, `harmonize/infer_af` | alignment, flips, joins with reference AF tables | hash joins plus expressions |
| `io/formats/chromosome_mapper`, `reference/hapmap3`, `io/formats/gtf` | already polars internally | keep; convert through `common/frames.py` |

Not accelerated: `algorithm/` (numpy), `viz/` (matplotlib), `analysis/` (bound by external
tools), `harmonize/assign_rsid` (bound by tabix/bcftools lookups).

Modules that import polars directly, as enforced by the `polars only in frames and the §7.1
modules` contract in `pyproject.toml`: `common/frames.py`; the accelerators above that have
landed (`qc/fix_sumstats`, `qc/fix_chr_pos`, `qc/fix_allele`, `ops/filter`, `ops/merge`,
`ops/meta`, `reference/hapmap3`, `io/formats/gtf`); and `io/formats/parquet`,
`io/formats/tabular` (readers), `ops/simulate_ld`, `ops/simulate_variants`,
`ops/simulate_vcf` (simulation tables), `analysis/clumping_native`,
`reference/gene_annotation` and `schema/status/code`. A new module joins the list only by
adding it to the contract's `ignore_imports`.

Conversion: numeric columns convert without copying; string columns copy unless pandas holds
them as `string[pyarrow]`. Whether canonical dtypes in the `schema/headers` packs switch
SNPID, rsID, EA, NEA to `string[pyarrow]` is decided by the conversion benchmark in §8
step 5.

Threads: polars sizes its pool at import. The CLI sets `POLARS_MAX_THREADS` from
`--threads` before importing `gwaslab`; Python callers set the variable before
`import gwaslab_agent`.

### 7.2 Loading

- `gwaslab-agent --help`, `list ops|topics|pipelines|formats|styles`, `describe` and `version`
  read only installed data (the manifest, formatbook, pipeline and theme files) and import
  no `gwaslab` module. `list refs` reads the local reference registry through
  `gwaslab_agent.reference.download`, so it imports `gwaslab` and pays the `import gwaslab_agent`
  cost.
- `import gwaslab_agent` loads pandas, L0, and L4 class definitions with `@op` metadata. Op
  bodies import their implementation on first call (§5.1), so `viz/`, `analysis/`,
  `extension/`, polars and extras load only when an op needs them; no `gwaslab_agent.analysis*`
  or `gwaslab_agent.viz*` module is loaded by `import gwaslab_agent`.
- A pipeline keeps data in memory across steps; prefer `gwaslab-agent run` (or
  `gwaslab_agent.pipeline.runner.run`) over chained CLI calls for large inputs.
- Packaging extras (`pyproject.toml`; import name → extra in `common/extras.py`):
  `gwaslab-agent[viz]` (matplotlib, seaborn, adjustText, matplotlib-venn), `gwaslab-agent[ref]`
  (pysam, scikit-allel, tables, requests: VCF/FASTA/tabix, LD from
  VCF, HDF5 rsID tables and reference downloads), `gwaslab-agent[all]`.
  MultiSuSiE uses a separately installed Python backend. Core: pandas ≥ 2.2, numpy, scipy, pyarrow,
  polars, pyyaml (scipy and polars are core but still imported inside functions, §7.4).
  Optional packages are imported inside the function that needs them; the `@op` wrapper
  turns a `ModuleNotFoundError` for one of them into `DependencyError` (exit 4) naming the
  extra. Ops that always need one declare it (`requires=["extra:allel"]`); every op with
  `output="figure"` gets `extra:matplotlib` automatically.
- No module exceeds ~1000 lines; split by sub-concept (`viz/components/phenogram.py`,
  `harmonize/harmonize.py`, `ops/simulate.py`, `ops/filter.py` first).

### 7.3 Memory: copy-on-write

v4 copies defensively: 320 `.copy()` calls, and `filter_*(inplace=False)` deep-copies the
whole object before filtering.

- `gwaslab_agent/__init__.py` sets `pd.set_option("mode.copy_on_write", True)` (default from
  pandas 3.0). It is the one process-wide setting GWASLab changes, and it is stated in the
  package docstring.
- Under copy-on-write, "return a new DataFrame, never mutate the input" (§5.3) copies
  nothing until a column is written. Defensive `.copy()` calls are removed; a `.copy()`
  stays only where the code then writes in place for speed, with a one-line comment.
- `Sumstats.copy()` is a deep copy (`copy.deepcopy`): data, meta with its step records,
  log, results and the chromosome helpers; the copy gets its own `id` and `tmp_path`.
  The table is copied in full, so use it to keep an original, not as a cheap view.
  `SumstatsMulti.copy()` copies meta, log and the wide table but shares the component
  studies.

### 7.4 Budgets

Checked by tests on the CI machine:

| Measure | Budget |
|---|---|
| `gwaslab-agent list ops`, `describe`, `version` | < 0.2 s; no `gwaslab` module in `sys.modules` (`list refs` imports `gwaslab`, §7.2) |
| `import gwaslab_agent` | < 0.5 s (v4: 1.7 s); afterwards `matplotlib`, `seaborn`, `scipy`, `pysam`, `h5py`, `allel`, `requests`, `polars` and every `gwaslab_agent.analysis*` / `gwaslab_agent.viz*` module absent from `sys.modules` |
| fast test tier (§5.7) | < 90 s with `-n 8` |

## 8. Migration order

Each step is a separate commit series with descriptive messages; tests are compared to the
`main` baseline (2043 passed, 33 failed, 22 errors on 2026-11-17).

0. Register test markers (§5.7); convert environment-dependent errors and failures (missing
   plink, R, references, network) into skips; record the new baseline.
1. Move files to the layout in §3 and rewrite imports mechanically (appendix). Empty all
   sub-`__init__.py`. Replace data paths with `DATA_DIR`. Pickle loading uses the module
   map. The v4 polars twins go to a temporary `gwaslab_agent/_retired/` package, exempt from the
   rules.
2. Add import-linter in report mode; list violations.
3. Remove violations by moving functions to their §3 homes:
   - `check_datatype` and categorical helpers → `schema/dtypes`; build helpers from
     `qc_build` → `schema/build`; `check_col`/`check_arg` → `schema/columns`; region
     parsing → `schema/region`;
   - `with_logging` keeps only logging; status updates move into the functions, meta
     updates into `@op`;
   - fill helpers → `qc/fill`; `is_palindromic` → `algorithm/allele`;
   - `get_novel` → `analysis/novel`; LD loading (`io_load_ld`) → `analysis/ld_load`;
     VCF-based LD for plots → `ops/ld`;
   - gtf download out of `io/formats/gtf` into `reference/`; `bd_common_data` stops
     importing `qc_build`;
   - `load_gsf` and `load` return DataFrame + meta, object construction moves to L4;
     pickle → `sumstats/pickle`; SSF validation is called from the L4 `save` op;
   - extension modules stop importing above L0 (helpers replaced or glue moved to
     `analysis/`).
   Delete function-level imports that avoided cycles.
4. Add `common/registry.py`, `common/errors.py`, `gwaslab_agent_cli/` generator and manifest.
   Decorate existing methods and top-level functions with `@op` as they are; registry checks
   run in report mode and list what later steps fix.
5. Require pandas ≥ 2.2, enable copy-on-write, add `common/frames.py`, run the conversion
   benchmark (§7.1). Switch L2/L3 functions to the §5.3 shape and op parameters to §4.1,
   one group at a time (`io`, `qc`, `harmonize`, `ops`, `viz`, `analysis`). Consolidate ops
   (§4.8). Filters switch to SQL syntax.
6. Split `Sumstats` into mixins. Duplicates keep the newer implementation under the
   unsuffixed name: `assign_rsid2`, `check_af2`, `infer_af2`, `infer_strand2`,
   `rsid_to_chrpos2`, `run_susie_rss2` (→ `analysis/r/susie`), `mesusie2`
   (→ `analysis/r/mesusie`); the older versions are deleted. The `analysis/prscs`
   adapter runs an external PRS-CS installation.
7. One multi-study class: `ops/merge` N-way merge, `SumstatsMulti` mixins with `n_inputs`,
   `to_long`, `load_multi`, multi GSF. Delete `SumstatsPair`, `SumstatsSet`, `SumstatsT`,
   `Sumstatsp`, `_retired/` and every `engine=` parameter.
8. polars accelerators, one row of the §7.1 table per commit, each with benchmark and
   output-equality test (the v4 polars twins, deleted with `_retired/` in step 7, are in
   git history as starting material).
   - 8a. Parameter cleanup (§5.8), one package per commit. The manifest diff of each
     commit is its changelog entry.
   - 8b. Rebuild `viz/` (§3): `prepare/`, `layers/`, `layout/`, `themes/` first; then one
     plot op per commit with value tests and one image snapshot compared to the v4 output on
     the same fixture. Delete `_mqqplot`, both parameter files, `viz/components/` and every
     `*_kwargs` parameter when the last plot is ported.
9. (Until this step the launcher routes `version`, `config` and flag commands to the v4 CLI and
   everything else to the generated CLI.) `pipeline/` with built-in pipelines, provenance (`io history`), checkpoints and
   `--resume`; port `examples/10_cli/` and `test/cli/`; delete the v4 flag CLI. Generate
   docs reference pages from the manifest.
10. Delete modules with no references (verify each first): `extension/ldsc/ldsc_ldscore.py`,
    `analysis/process_ref.py`, `ops/hwe.py`, `viz/components/property.py`,
    `viz/plots/template.py`.
11. Split modules over ~1000 lines. Packaging extras. Budget tests (§7.4).
12. import-linter, ruff and registry checks switch to blocking.

Logging, step lifecycle and checks (§5.4), one branch per step, full test run before merge:

13. `Log` internals: one record list, rendered `log_text`, levels, verbosity and sink on the
    `Log`, `muted()`, the message helpers and the events they emit, the step index on each
    record and `for_step`; unused `log_*` methods deleted. The CLI sets the sink instead of
    redirecting stdout. Output text stays the same apart from indentation. `gl.load` reads
    GSF (`fmt="gsf"` and the `.gsf` suffix).
14. `@op` writes the start/finish lines, timing, shape change and tool versions, with
    nesting through a context variable. `with_logging`, `log_step_start`/`log_step_finish`,
    `harmonize_step` and the manual "Start to"/"Finished" lines are deleted;
    `must_kwargs` become required keyword-only parameters, `check_tools` is deleted
    (`@op` logs the versions of its `requires`), build normalisation moves into op bodies.
    `Log.section` writes start/finish lines; composite ops wrap each sub-step in one and
    record it with `log_substep`. Step records gain `index`, `changes`, `events` and
    `replayable`; assigning `Sumstats.data` (or `ss[col] = ...`) outside an op writes a
    `manual_edit` record and `as_pipeline` stops there. The log-text parser in `run_plan`
    is deleted. `qc_and_harmonization_status` and `_update_qc_step`/`_update_harmonize_step`
    are replaced by `status_from_steps`, a view derived from the step records. *(Done.)*
15. Contract checks move to `@op` (`needs`/`requires`); `_has_columns`, `check_col`,
    `check_arg`, `start_cols` are deleted, and functions that skipped on a missing column
    raise. Composite ops choose their sub-steps from the columns present and log each skip
    with its reason; a sub-step called directly raises (§5.4). This changes behaviour:
    calls that used to return the input unchanged now raise. *(Done: `schema/columns.py`
    deleted; qc and harmonize ops declare `needs`; both composites use `run_substep`.)*
16. Schema invariants move to `schema/` and are applied at the load and IO boundaries and
    in the `Sumstats.data` setter; calls inside steps are deleted. *(Done: `ensure_status_int`
    is a no-op on `Int64` and runs at load, on pickles and GSF via the setter, and on every
    `Sumstats.data` / `Sumstats[...]` assignment; the copies in `check_ref`, `check_sanity`,
    `infer_af`, `liftover`, `rsid_to_chrpos` and `fill_data` are gone. `casting` keeps one
    call: its merge builds a new table. Writing into `ss.data[...]` directly bypasses the
    setter; tests use `ss[...]`.)*
17. `verbose` parameters below L4 are removed one package per commit; callers pass a `Log`
    whose verbosity is already set. *(Done in one commit by a codemod: 317 functions lost
    `verbose`; `verbose=False` call sites became `with log.muted():`; reads of `verbose`
    became `log.shows_info`; guards that only wrapped logging were removed. Packages
    depend on each other's signatures, so per-package commits would not each pass the tests.)*
18. STATUS moves to the hex-field layout (§3 `schema/status`). First fix the v4 writer bugs
    in the audit list, on the 7-digit code, with tests. Then: add the registry, the named
    API and `from_legacy`/`to_legacy`; convert at the load and IO boundaries; move each
    writer and reader package by package to field names (`qc`, `harmonize`, `io/sumstats`,
    `ops`); add `filter_status`, the presets and `to_hm_code`/`from_hm_code`; drop the
    `STRAND` column. Gate: on the test data, `to_legacy(new)` equals the v4 code digit by
    digit except for the listed merges and fixed bugs, and the `HarmoniserComparison`
    cases give the documented hm_codes.
    Migration (approved 2026-11-18): a shadow column `_STATUS5` is written next to the
    legacy `STATUS` while packages move, and each package's gate is
    `to_legacy(_STATUS5) == STATUS` on its tests. The first change re-encodes only (no new
    detection); new fields are filled later. Phases: 0 v4 writer fixes (`infer_build`,
    `check_ref` dtype and rates, load keeps STATUS); 1 golden snapshots of STATUS on the
    test data (`test/golden/status_v4/`, `test/schema/test_status_golden.py`); 2 `schema/status` core (registry, API, presets, legacy and hm_code
    conversion); 3 boundaries (load, `ensure_status` incl. `STATUS_i`, GSF, pickle, export
    `legacy_status`, merge, `reserved_headers.json`); 4 writers in pipeline order (build →
    IDs → CHR/POS → alleles → align and casting → strand and panel → flip); 5 readers
    (summary, `lookup_status`, report, sankey, `filter_status`, manifest and docs); 6 switch
    over (drop the legacy column and old helpers, add an enforcement check, update tests);
    7 new detection fields; 8 docs.
    *(Phases 0–8 done. Phase 8: `filter_value` SQL reads `status_<field>` columns; loading
    takes `meta.genome_build` from the rows' `build` when they name one build
    (`status.build_summary`; several builds warn and keep the meta); StatusCode.md updated, the
    v4 pages keep their digit text for the docs rewrite. Phase 7: `dup` (`remove_dup`), `stats` (`check_sanity(remove=False)`),
    `filled` (`fill_data` partial fills), `panel` (`check_af`, `daf_tolerance`), `rsid`
    assigned/missing (`assign_rsid`), `align` no_ref (`check_ref`); not detected yet: `rsid`
    conflict, `panel` multiple, `strand` af_missing/assumed/skipped, `source` panel_alleles;
    `STRAND` not dropped yet. Phase 6: `STATUS` holds v5 codes in memory; ops write fields with
    `status.write_status`; the shadow, `_v4` helpers, `MEMORY_FORM` and `status.view` are gone;
    `test/contract/test_status_enforcement.py` keeps digit arithmetic out of the ops; the golden and
    polars-vs-pandas gates compare through `to_legacy`; a first check (`unchecked` → value)
    resets nothing. Phase 5: readers went through `status.view` and presets (`coords_ok`, `alleles_ok`, `harmonised`, `switched`; a list
    of presets must all hold); `lookup_status`, `summary` and sankey show v5 codes;
    `ops.filter_status` added; `test/schema/test_status_readers.py` checks the presets select what
    the digit checks selected. Phase 4: every writer also writes the shadow column `_STATUS5` by
    field name (`status.shadow_set`), present only inside `with status.shadow_status():`;
    `test/test_status_shadow.py` checks `to_legacy(_STATUS5) == STATUS` after every golden
    step. `build` resets nothing; ops that move a variant write with `data_changed=True`,
    `flip_allele_stats` with `resets=False`. Phase 3: `schema/status/boundary` holds `MEMORY_FORM` (`"v4"` until
    phase 6); `ensure_status_int` casts `STATUS` and every `STATUS_<i>` and converts codes of
    the other form at load, GSF (single and multi), pickles and `Sumstats.data` assignment;
    `save` writes v5 codes, or 7-digit codes with `legacy_status=True`; merge fills use
    `unchecked_status()`; the `reserved_headers.json` STATUS entry is `Int64`/`int64` only.
    `docs/StatusCode.md` describes the field code; its tables are generated by
    `schema/status/doc`.)*
19. Reserved columns move to the `schema/headers` registry (§3). Fix first, each with a
    test, on the current JSON: casts use `Datatype` (POS/START/END to `Int64`, INFO,
    STATUS), `merge._restore_dtypes` casts SNPID/rsID to `string[pyarrow]`, `check_sanity`
    keeps the canonical float dtype, `flip` covers EAF_CASE/CONTROL, NEAF*, EAC/NEAC and
    the random-effects columns. Then, one commit each: the registry, packs and
    self-check test beside a compatibility layer that still provides `dtype_dict` and
    `DEFAULT_COLUMN_ORDER`; casts through `canonical_dtype` (load, GSF, pickles, merge,
    `check_sanity`); `flip_plan` in `qc/flip` and the merge alignment; registry queries in
    place of the column lists in `format_config`, `sort`, `casting`, `check_datatype`
    and `check_sanity`; the formatbook check (every target registered or passthrough);
    then delete the compatibility layer, `reserved_headers.json` and the `researved_header`
    export, and generate the reserved-columns docs page from `headers.table()`. Runs after
    STATUS phase 3, which edits the STATUS entry.
    *(Done: bug fixes; registry, packs and `test/schema/test_headers.py` added;
    `schema/dtypes` (`check_datatype`, `quick_convert_datatype`), `merge` and `check_sanity`
    read dtypes from it, so float32 and int32 columns are now kept as read; GSF and pickles
    restore dtypes through it; `qc/flip` runs `flip_plan`; `ops/meta`, MR-MEGA, `load`
    (`i2=`) and the formatbook write `I2_HET` (`I2` stays a deprecated header for old data);
    Cochran's Q is `Q_HET`. The column lists in `format_config`, `sort`, `casting`,
    `check_datatype`, `check_sanity` and `merge` are registry queries; the dev CLI, the
    audit and the tests read the registry; `docs/reference/columns.md` is generated from
    `headers.table()`. Done: `reserved_headers.py`/`.json` and the `researved_header` export
    are deleted; STATUS accepts only 64-bit integers (`int64` class).)*

## 9. Compatibility

- Old import paths raise `ModuleNotFoundError`. Translate with the appendix table.
- `gl.researved_header` (the v4 reserved-column text) is removed; the same facts are in
  `gwaslab_agent.schema.headers.table()` and the generated reserved-columns reference page.
- Old CLI flags (`gwaslab-agent --input ... --qc ...`) exit with code 2. Translate to ops or a
  built-in pipeline.
- `load_pickle` uses the current `Sumstats` and `SumstatsMulti` class layout. To migrate
  pre-v5 pickles, open them in the original version, export a summary-statistics table
  per study and reimport the tables in v5. Use GSF for persistent checkpoints.
- v4 7-digit STATUS codes in GSF files, current-layout pickles and loaded tables are converted with
  `schema.status.from_legacy` (a v4 code is < 10⁷, a v5 code has `version` ≥ 1 in hex digit
  15); `save(..., legacy_status=True)` writes 7-digit codes. Lossy cases are logged (§3
  `schema/status`).
- The manifest diff between v4.x (generated once, §8 step 4) and v5 is the authoritative
  list of renamed and removed public names, copied into the changelog.

## 10. Superseded rules

| Old rule | v5 rule |
|---|---|
| `dev_principles`: functions accept both DataFrame and Sumstats as `sumstats_obj` | Below L4, DataFrame only (§5.3) |
| `dev_principles`: `inplace` parameter standardised across functions | `inplace` does not exist; ops modify the object, `copy()` first to keep it |
| `dev_principles`: Sumstats properties (`sumstats_obj.ldsc_h2`) delegate to the result manager | One access path: plain Sumstats attributes (`sumstats_obj.ldsc_h2`, `.clumps`, `.pipcs`; `sumstats.RESULTS`) |
| `dev_principles`: `DownstreamResultManager` in `gwaslab_agent.downstream.ds_result_manager` | Results are stored directly on `Sumstats` |
| `dev_principles`: `SumstatsPair` for two datasets, `SumstatsMulti` for 3+ | `SumstatsMulti` for N ≥ 2; pairwise ops require N = 2 |
| `dev_principles`: SumstatsMulti supports pandas and polars engines | No `engine`; polars is internal to accelerated functions (§7.1) |
| `dev_principles`: validate columns with `@with_logging(start_cols=...)`, arguments with `must_kwargs`; skip on a missing column | `@op` checks `needs` / `requires` and required keyword-only parameters; a missing column raises (§5.4) |
| `SumstatsSet` | `SumstatsMulti.to_long()`, `gl.load_multi()` |
| `SumstatsT` | `harmonize.align_to_template` |
| `Sumstatsp` | removed |
| `gl.Sumstats("file", fmt=...)` reads files | `gl.load(path, fmt=...)`; `Sumstats(data, meta)` takes a DataFrame |
| `Sumstats.to_format(...)`, `to_gsf(...)` | `Sumstats.save(fmt=..., out=...)` |
| `filter_value(expr)` with pandas `query` syntax | SQL `WHERE` syntax via `polars.sql_expr` |
| 7-digit decimal STATUS; `status_match(s, digit, values)`, `vchange_status`, regex patterns like `\w\w\w\w\w[35]\w` | hex-field STATUS with a registry; `status.is_` / `set` / `get` / `decode` by field name (§3 `schema/status`) |
| STATUS digit 7 holds indel orientation from AF | `align` with `source` = panel AF; `strand` is palindromic SNPs only |
| 13 `filter_*`/`exclude_*` methods | 4 filter ops (§4.8) |
| `anno_gene`, `abf_finemapping`, `get_novel` on `ops` | `annotate_genes`, `run_abf_finemapping`, `analysis.get_novel` |
| v4 CLI: one command with flags applied in a fixed 13-step order | `gwaslab <group> <op>` per op; fixed flows are built-in pipelines |
| v4 CLI: hand-written argparse covering a subset of functions | generated from the registry; every op is a command |
| `plot_mqq(mode="m"\|"qq"\|"mqq"\|"r"\|"b")` | `plot_manhattan`, `plot_qq`, `plot_mqq`, `plot_region`, `plot_snp_density` |
| `*_kwargs` parameters, `viz_aux_params.txt` contexts and bans | `style` theme + validated `style_overrides` |
| per-plot fonts, colours, figure sizes and dpi | one `gwaslab` theme shared by all plots (§3 Visual style) |
| `anno=True` / `"GENENAME"` | `anno="<column>"`; gene names via `annotate_genes` first |
| plots fix CHR/POS/P on the fly (`_quick_fix`) | plots declare `needs` and raise |
| `windowsizekb`, `highlight_windowkb`, `threshold` | `window_kb`, `highlight_window_kb`, `sig_level` |
| temp files under `./<object id>` | per-run temp dir from settings (§5.5) |

## 11. Agent plugin

GWASLab ships a Claude Code plugin in the repository, versioned with the package.

```
.claude-plugin/marketplace.json          marketplace entry pointing at plugins/gwaslab-agent
plugins/gwaslab-agent/
  .claude-plugin/plugin.json             name, version (= gwaslab-agent version), description
  skills/gwaslab/SKILL.md                operate: run analyses through the CLI
  skills/gwaslab/references/ops.md       generated from the manifest (do not edit)
  skills/gwaslab/references/pipelines.md generated from data/pipelines (do not edit)
  skills/gwaslab-dev/SKILL.md            develop: change GWASLab following this document
```

- `gwaslab` skill: the operating procedure (inspect → choose pipeline or op → `--dry-run`
  → run → read the JSON result → act on the exit code and `hint`), a task-to-op map, data
  flow rules. It does not copy parameter lists; agents call `gwaslab-agent describe` or read the
  generated `references/`.
- `gwaslab-dev` skill: checklists for adding an op, a plot, a layer, a style key, a
  pipeline, an accelerated function; the commands that must pass before a commit. It links
  to sections of this document instead of restating rules.
- `gwaslab-agent dev skill-ref` regenerates `references/`; `--check` runs in CI.
- Test: every `gwaslab-agent ...` line inside a fenced `bash` block of either skill parses with
  `--dry-run` against the current manifest.
- Install: `/plugin marketplace add Cloufield/gwaslab-agent`, then `/plugin install gwaslab-agent@gwaslab-agent`.

## Appendix: module mapping (v4 → v5)

Module-level, for §8 step 1. "split" marks modules whose functions move
further in step 3; "removed" marks modules deleted in the step named. Packages that only
re-exported (`gwaslab.util.general`, `gwaslab.util.pwrapper`, `gwaslab.util.cwrapper`,
`gwaslab.extension`, `gwaslab.extension.gwascatalog`, `gwaslab.extension.mrmega`,
`gwaslab.extension.multisusie`, `gwaslab.io`, `gwaslab.algorithm`, `gwaslab.downstream`)
are resolved per symbol to the defining module.

| Old module | New module |
|---|---|
| `gwaslab.bd.bd_ancestry_ref` | `gwaslab_agent.reference.ancestry` |
| `gwaslab.bd.bd_build` | `gwaslab_agent.schema.build` |
| `gwaslab.bd.bd_chromosome_mapper` | `gwaslab_agent.io.formats.chromosome_mapper` |
| `gwaslab.bd.bd_common_data` | `gwaslab_agent.reference.common_data` |
| `gwaslab.bd.bd_config` | `gwaslab_agent.common.settings` |
| `gwaslab.bd.bd_download` | `gwaslab_agent.reference.download` |
| `gwaslab.bd.bd_get_hapmap3` | `gwaslab_agent.ops.hapmap3` |
| `gwaslab.bd.bd_io` | `gwaslab_agent.common.download` |
| `gwaslab.bd.bd_sex_chromosomes` | `gwaslab_agent.schema.chromosomes` |
| `gwaslab.bd.bd_sumstats_formats` | `gwaslab_agent.reference.sumstats_formats` |
| `gwaslab.extension.extension_version` | `gwaslab_agent.common.tools` |
| `gwaslab.extension.prscs.precs_mcmc_gtb2` | External PRS-CS, called by `gwaslab_agent.analysis.prscs` |
| `gwaslab.g_Sumstats` | `gwaslab_agent.sumstats.sumstats` |
| `gwaslab.g_SumstatsMulti` | `gwaslab_agent.sumstats.multi` |
| `gwaslab.g_SumstatsPair` | removed; use `gwaslab_agent.sumstats.multi` (`SumstatsMulti`, N = 2) |
| `gwaslab.g_SumstatsSet` | removed; use `gwaslab_agent.sumstats.multi` (`SumstatsMulti.to_long`) |
| `gwaslab.g_SumstatsT` | removed; use `harmonize.align_to_template` or `gwaslab_agent.sumstats.multi` |
| `gwaslab.g_Sumstats_polars` | removed (step 1: `gwaslab_agent._retired.sumstats`; deleted in step 7) |
| `gwaslab.hm.hm_assign_rsid` | `gwaslab_agent.harmonize.assign_rsid` |
| `gwaslab.hm.hm_casting` | `gwaslab_agent.harmonize.casting` |
| `gwaslab.hm.hm_casting_polars` | removed (step 1: `gwaslab_agent._retired.casting`; deleted in step 7) |
| `gwaslab.hm.hm_check_af` | `gwaslab_agent.harmonize.check_af` |
| `gwaslab.hm.hm_harmonize_sumstats` | `gwaslab_agent.harmonize.harmonize` |
| `gwaslab.hm.hm_infer_with_af` | `gwaslab_agent.harmonize.infer_af` |
| `gwaslab.hm.hm_liftover_v2` | `gwaslab_agent.harmonize.liftover` |
| `gwaslab.hm.hm_lookup_cache` | `gwaslab_agent.harmonize.lookup_cache` |
| `gwaslab.info.g_Log` | `gwaslab_agent.common.log` |
| `gwaslab.info.g_Sumstats_summary` | `gwaslab_agent.sumstats.summary` |
| `gwaslab.info.g_meta` | `gwaslab_agent.sumstats.meta` |
| `gwaslab.info.g_numpy_doc` | `gwaslab_agent.common.numpy_doc` |
| `gwaslab.info.g_object_helper` | `gwaslab_agent.sumstats.doc_helpers` |
| `gwaslab.info.g_vchange_status` | `gwaslab_agent.schema.status` |
| `gwaslab.info.g_vchange_status_polars` | removed (step 1: `gwaslab_agent._retired.status`; deleted in step 7) |
| `gwaslab.info.g_version` | `gwaslab_agent.common.version` |
| `gwaslab.io.io_bedpe` | `gwaslab_agent.io.formats.bedpe` |
| `gwaslab.io.io_bigwig_bigbed` | `gwaslab_agent.io.formats.bigwig_bigbed` |
| `gwaslab.io.io_chain` | `gwaslab_agent.io.formats.chain` |
| `gwaslab.io.io_compress` | `gwaslab_agent.io.formats.compress` |
| `gwaslab.io.io_fasta` | `gwaslab_agent.io.formats.fasta` |
| `gwaslab.io.io_gtf` | `gwaslab_agent.io.formats.gtf` |
| `gwaslab.io.io_gwaslab_standard` | `gwaslab_agent.io.sumstats.gsf` |
| `gwaslab.io.io_input_type` | `gwaslab_agent.common.input_type` |
| `gwaslab.io.io_load_ld` | `gwaslab_agent.analysis.ld_load` |
| `gwaslab.io.io_plink` | `gwaslab_agent.io.formats.plink` |
| `gwaslab.io.io_preformat_input` | `gwaslab_agent.io.sumstats.load` |
| `gwaslab.io.io_preformat_input_polars` | removed (step 1: `gwaslab_agent._retired.load`; deleted in step 7) |
| `gwaslab.io.io_process_kwargs` | `gwaslab_agent.common.kwargs` |
| `gwaslab.io.io_read_ldsc` | `gwaslab_agent.io.formats.ldsc_results` |
| `gwaslab.io.io_read_pipcs` | `gwaslab_agent.io.sumstats.pipcs` |
| `gwaslab.io.io_read_tabular` | `gwaslab_agent.io.formats.tabular` (split: readers → `gwaslab_agent.reference.tabular`) |
| `gwaslab.io.io_to_formats` | `gwaslab_agent.io.sumstats.export` |
| `gwaslab.io.io_to_pickle` | `gwaslab_agent.sumstats.pickle` |
| `gwaslab.io.io_ucsc_bed` | `gwaslab_agent.io.formats.bed` |
| `gwaslab.io.io_vcf` | `gwaslab_agent.io.formats.vcf` |
| `gwaslab.qc.qc_build` | `gwaslab_agent.qc.build` (split: codes → `gwaslab_agent.schema.build`) |
| `gwaslab.qc.qc_check_datatype` | `gwaslab_agent.schema.dtypes` |
| `gwaslab.qc.qc_check_datatype_polars` | removed (step 1: `gwaslab_agent._retired.check_datatype`; deleted in step 7) |
| `gwaslab.qc.qc_decorator` | `gwaslab_agent.common.decorators` (`qc/decorators` deleted in §8 step 8a; checks became op `needs`) |
| `gwaslab.qc.qc_fix_sumstats` | `gwaslab_agent.qc.fix_sumstats` (split in step 11: `fix_chr_pos`, `fix_allele`, `flip`, `sort`, `fix_helpers`) |
| `gwaslab.qc.qc_fix_sumstats_polars` | removed (step 1: `gwaslab_agent._retired.fix_sumstats`; deleted in step 7) |
| `gwaslab.qc.qc_normalize_args` | `gwaslab_agent.qc.normalize_args` |
| `gwaslab.qc.qc_pattern` | `gwaslab_agent.common.patterns` |
| `gwaslab.qc.qc_pipeline` | `gwaslab_agent.qc.pipeline` |
| `gwaslab.qc.qc_reserved_headers` | `gwaslab_agent.schema.headers` |
| `gwaslab.qc.qc_sanity_check` | `gwaslab_agent.qc.sanity_check` |
| `gwaslab.util.cwrapper.util_ex_command_runner` | `gwaslab_agent.analysis.runners.command` |
| `gwaslab.util.general.util_ex_result_manager` | `gwaslab_agent.analysis.runners.result_manager` |
| `gwaslab.util.general.util_path_manager` | `gwaslab_agent.common.paths` |
| `gwaslab.util.general.util_wrapper_log` | `gwaslab_agent.analysis.runners.wrapper_log` |
| `gwaslab.util.pwrapper.util_ex_python_runner` | `gwaslab_agent.analysis.runners.python` |
| `gwaslab.util.rwrapper.util_ex_r_runner` | `gwaslab_agent.analysis.runners.r` |
| `gwaslab.util.rwrapper.util_ex_run_2samplemr` | `gwaslab_agent.analysis.r.twosample_mr` |
| `gwaslab.util.rwrapper.util_ex_run_ccgwas` | `gwaslab_agent.analysis.r.ccgwas` |
| `gwaslab.util.rwrapper.util_ex_run_coloc` | `gwaslab_agent.analysis.r.coloc` |
| `gwaslab.util.rwrapper.util_ex_run_hyprcoloc` | `gwaslab_agent.analysis.r.hyprcoloc` |
| `gwaslab.util.rwrapper.util_ex_run_mesusie` | `gwaslab_agent.analysis.r.mesusie` |
| `gwaslab.util.rwrapper.util_ex_run_mesusie2` | `gwaslab_agent.analysis.r.mesusie` |
| `gwaslab.util.rwrapper.util_ex_run_susie` | `gwaslab_agent.analysis.r.susie` |
| `gwaslab.util.rwrapper.util_ex_run_susie2` | `gwaslab_agent.analysis.r.susie2` |
| `gwaslab.util.util_abf_finemapping` | `gwaslab_agent.ops.abf_finemapping` |
| `gwaslab.util.util_ex_calculate_ldmatrix` | `gwaslab_agent.analysis.ld_matrix` |
| `gwaslab.util.util_ex_calculate_prs` | `gwaslab_agent.analysis.prs` |
| `gwaslab.util.util_ex_gwascatalog` | `gwaslab_agent.analysis.gwascatalog` |
| `gwaslab.util.util_ex_infer_ancestry` | `gwaslab_agent.analysis.infer_ancestry` |
| `gwaslab.util.util_ex_ldproxyfinder` | `gwaslab_agent.analysis.ld_proxy` |
| `gwaslab.util.util_ex_ldsc` | `gwaslab_agent.analysis.ldsc` |
| `gwaslab.util.util_ex_match_ldmatrix` | `gwaslab_agent.analysis.match_ldmatrix` |
| `gwaslab.util.util_ex_phewwas` | `gwaslab_agent.analysis.phewas` |
| `gwaslab.util.util_ex_plink_filter` | `gwaslab_agent.analysis.plink_filter` |
| `gwaslab.util.util_ex_process_h5` | `gwaslab_agent.analysis.process_h5` |
| `gwaslab.util.util_ex_process_ref` | (deleted, §8 step 10) |
| `gwaslab.util.util_ex_run_clumping` | `gwaslab_agent.analysis.clumping` |
| `gwaslab.util.util_ex_run_magma` | `gwaslab_agent.analysis.magma` |
| `gwaslab.util.util_ex_run_mtag` | `gwaslab_agent.analysis.mtag` |
| `gwaslab.util.util_ex_run_multisusie` | `gwaslab_agent.analysis.multisusie` |
| `gwaslab.util.util_ex_run_prscs` | `gwaslab_agent.analysis.prscs` |
| `gwaslab.util.util_ex_run_scdrs` | `gwaslab_agent.analysis.scdrs` |
| `gwaslab.util.util_in_calculate_gc` | `gwaslab_agent.ops.gc` |
| `gwaslab.util.util_in_calculate_power` | `gwaslab_agent.ops.power` |
| `gwaslab.util.util_in_convert_h2` | `gwaslab_agent.ops.h2` |
| `gwaslab.util.util_in_correct_winnerscurse` | `gwaslab_agent.ops.winners_curse` |
| `gwaslab.util.util_in_estimate_ess` | `gwaslab_agent.ops.ess` |
| `gwaslab.util.util_in_fill_data` | `gwaslab_agent.qc.fill` |
| `gwaslab.util.util_in_filter_value` | `gwaslab_agent.ops.filter` |
| `gwaslab.util.util_in_get_density` | `gwaslab_agent.ops.density` |
| `gwaslab.util.util_in_get_sig` | `gwaslab_agent.ops.signals` (split: novel → `gwaslab_agent.analysis.novel`) |
| `gwaslab.util.util_in_merge` | `gwaslab_agent.ops.merge` |
| `gwaslab.util.util_in_meta` | `gwaslab_agent.ops.meta` |
| `gwaslab.util.util_in_meta_polars` | removed (step 1: `gwaslab_agent._retired.meta`; deleted in step 7) |
| `gwaslab.util.util_in_reference_run` | `gwaslab_agent.harmonize.run_plan` |
| `gwaslab.util.util_in_simulate` | `gwaslab_agent.ops.simulate` |
| `gwaslab.util.util_in_snphwe` | (deleted, §8 step 10) |
| `gwaslab.view.view_report` | `gwaslab_agent.viz.report.report` |
| `gwaslab.view.view_sumstats` | `gwaslab_agent.viz.report.view_sumstats` |
| `gwaslab.viz.viz_aux_annotate_plot` | `gwaslab_agent.viz.layers.labels` |
| `gwaslab.viz.viz_aux_chromatin` | `gwaslab_agent.viz.layers.chromatin` |
| `gwaslab.viz.viz_aux_doc` | (deleted, §8 step 8b.3) |
| `gwaslab.viz.viz_aux_materialize` | (deleted, §8 step 8b.3) |
| `gwaslab.viz.viz_aux_panel` | `gwaslab_agent.viz.layout.panel` |
| `gwaslab.viz.viz_aux_params` | (deleted, §8 step 8b.3) |
| `gwaslab.viz.viz_aux_phenogram` | `gwaslab_agent.viz.prepare.phenogram` |
| `gwaslab.viz.viz_aux_property` | (deleted, §8 step 10) |
| `gwaslab.viz.viz_aux_quickfix` | (deleted, §8 step 8b.3) |
| `gwaslab.viz.viz_aux_reposition_text` | `gwaslab_agent.viz.layers.labels` |
| `gwaslab.viz.viz_aux_sankey` | `gwaslab_agent.viz.prepare.sankey` |
| `gwaslab.viz.viz_aux_save_figure` | `gwaslab_agent.viz.layout.save` |
| `gwaslab.viz.viz_aux_style_options` | `gwaslab_agent.viz.themes` |
| `gwaslab.viz.viz_aux_track_bundle` | `gwaslab_agent.viz.prepare.bundles` |
| `gwaslab.viz.viz_aux_xaxis_manager` | `gwaslab_agent.viz.layout.genome_axis` |
| `gwaslab.viz.viz_plot_alphagenome` | `gwaslab_agent.viz.plots.alphagenome` |
| `gwaslab.viz.viz_plot_arc` | `gwaslab_agent.viz.plots.arc` |
| `gwaslab.viz.viz_plot_associations` | `gwaslab_agent.viz.plots.associations` |
| `gwaslab.viz.viz_plot_compare_af` | `gwaslab_agent.viz.plots.compare_af` |
| `gwaslab.viz.viz_plot_compare_effect` | `gwaslab_agent.viz.plots.compare_effect` |
| `gwaslab.viz.viz_plot_credible_sets` | `gwaslab_agent.viz.plots.credible_sets` |
| `gwaslab.viz.viz_plot_density` | `gwaslab_agent.viz.plots.snp_density` |
| `gwaslab.viz.viz_plot_density_mode` | `gwaslab_agent.viz.plots.snp_density` |
| `gwaslab.viz.viz_plot_effect` | `gwaslab_agent.viz.plots.effect` |
| `gwaslab.viz.viz_plot_forestplot` | `gwaslab_agent.viz.plots.forest` |
| `gwaslab.viz.viz_plot_ld_block` | `gwaslab_agent.viz.plots.ld_heatmap` |
| `gwaslab.viz.viz_plot_ld_link` | `gwaslab_agent.viz.plots.ld_heatmap` |
| `gwaslab.viz.viz_plot_lead_overlap` | (deleted, §8 step 8b.3) |
| `gwaslab.viz.viz_plot_manhattan_like` | `gwaslab_agent.viz.plots.manhattan` |
| `gwaslab.viz.viz_plot_manhattan_mode` | `gwaslab_agent.viz.plots.manhattan` |
| `gwaslab.viz.viz_plot_miamiplot2` | `gwaslab_agent.viz.plots.miami` |
| `gwaslab.viz.viz_plot_mqqplot` | `gwaslab_agent.viz.plots.manhattan_qq` |
| `gwaslab.viz.viz_plot_phe_heatmap` | `gwaslab_agent.viz.plots.phe_heatmap` |
| `gwaslab.viz.viz_plot_phenogram` | `gwaslab_agent.viz.plots.phenogram` |
| `gwaslab.viz.viz_plot_qqplot` | `gwaslab_agent.viz.plots.qqplot` |
| `gwaslab.viz.viz_plot_regional2` | `gwaslab_agent.viz.plots.region` |
| `gwaslab.viz.viz_plot_rg_heatmap` | `gwaslab_agent.viz.plots.rg_heatmap` |
| `gwaslab.viz.viz_plot_sankey` | `gwaslab_agent.viz.plots.sankey` |
| `gwaslab.viz.viz_plot_scatter_with_reg` | (deleted, §8 step 8b.3) |
| `gwaslab.viz.viz_plot_stackedpanel` | `gwaslab_agent.viz.plots.panels` |
| `gwaslab.viz.viz_plot_stackedregional` | `gwaslab_agent.viz.plots.stacked` |
| `gwaslab.viz.viz_plot_template` | (deleted, §8 step 10) |
| `gwaslab.viz.viz_plot_track` | `gwaslab_agent.viz.plots.track` |
| `gwaslab.viz.viz_plot_trumpetplot` | `gwaslab_agent.viz.plots.trumpet` |
