# Docs pipeline: change plan

Goal (see `REWRITE.md` Principles): every guide explains each step of its ops, and the docs
serve two readers, people (site) and agents (skill), from one set of sources. Status: proposed.

## 1. One source per fact

| Fact | Source (edit here) | Reaches the guide / skill by |
|---|---|---|
| Op contract: params, needs, produces, requires | `@op` + signature + docstring | manifest → `gl:summary`, `gl:requirements`, `gl:options` (exists) |
| Formula and literature | `algorithm/` docstring, `Notes` + `References` (`algorithm/STYLE.md`) | new `gl:method OP` directive |
| Order of steps | the log lines the op prints | guide step list, checked against the example's log |
| Why, when it goes wrong, choices | guide prose | written by hand |
| Agent decision rules | `<!-- agent -->` block in the guide | skill export only |
| Audit status | `docs_build/AUDIT.md` | — |
| Errors and revisions | `docs_build/LOG.md` | — |

No fact is written in two of these places.

## 2. Changes

### 2.1 Every op has one owner page — done

- A written guide owns the ops in its `ops:` front matter. Other pages may link to an op but
  not list it.
- Ops of pages not written yet are listed under `planned` in `docs_build/op_owners.yaml`;
  ops that get no page under `reference_only`, with the reason. When a page starts to
  explain an op, the op moves from the YAML to its front matter.
- `gwaslab-agent dev docs --check` fails when an op has no page, two pages, or a listed op is not
  in the manifest (`guides.check_owners`). The Ops column of `REWRITE.md` was dropped: the
  YAML is the one list.

### 2.2 Formula and references come from `algorithm/`

- `@op(..., method=("gwaslab_agent.algorithm.core.genomic_control.lambda_gc_from_p", ...))` names the
  algorithm functions an op uses; the manifest records it.
- `<!-- gl:method OP -->` renders those functions' `Notes` (formula) and `References`.
- `--check`: an op with `method=` whose functions lack `References`, when STYLE.md requires
  them, fails. Ops with no algorithm (most `qc.fix_*`) explain in guide prose only.

### 2.3 Steps anchored to the log

- New template section **How it works**: a numbered list. Each step ends with the start of
  the log line it prints, as `` `log: Removed` ``.
- `test/test_docs_guides.py` runs the page's example (it already does), captures the
  object's log, and checks that the `log:` prefixes appear in that order.
- A code change that adds, drops or reorders steps then fails the test until the page is
  updated. A step that prints nothing is a finding: add a log line (or say why not).

### 2.4 Audit card is a draft, not a record — done (`gwaslab-agent dev audit OP`)

- `gwaslab-agent dev audit OP` writes `docs_build/audit/<op>.md` from `templates/audit.md`:
  call chain, manifest contract vs observed (columns read/written, rows removed, STATUS
  digits changed on sample data), parameter list with test hits, log lines of one run.
- The auditor fills logic, maths, edge cases. Results go to: docstring (`Notes`,
  `References`), guide (How it works, Troubleshooting), tests, `LOG.md`.
- The card is deleted once its results are moved; `docs_build/audit/` is git-ignored.

### 2.5 Three record files, three roles — `AUDIT.md` done

| File | Holds | Does not hold |
|---|---|---|
| `docs_build/AUDIT.md` | one row per op: contract · steps · maths · edges · params · page, ✅/⬜/n.a., LOG ids | descriptions of problems |
| `docs_build/LOG.md` | every error found and every revision | status per op |
| `development/AGENT_FEEDBACK.md` | traps an agent falls into, pointing to the LOG id | a second copy of the LOG entry |

`AUDIT.md` is kept by `gwaslab-agent dev docs` (`gwaslab_agent_cli/audit.py`): one row per op under its owner
page, a summary, and hand-edited cells (tier, six checks, LOG ids) that survive regeneration.
`--check` fails when rows do not match the manifest and owners, or a cell holds an unknown value.

### 2.6 Two renderings of one guide

- `<!-- agent --> ... <!-- /agent -->`: decision rules for agents. HTML comment, so the site
  never shows it; the skill export unwraps it.
- `<!-- human --> ... <!-- /human -->`: shown on the site, dropped from the skill (long
  explanation, figures).
- The skill export also drops, without markers: images, `??? note "Changes from v4"`, tab
  markup (keeps the CLI tab). Everything else is shared.

### 2.7 `SKILL.md` checked — done

- Every `gwaslab …` command in a bash fence of `SKILL.md` and of the skill tasks is parsed by
  the CLI parser (nothing runs): group, op and flags must exist.
- The exit-code table is compared with the exit codes in `gwaslab_agent_cli`.

### 2.8 One entry point — done (`gwaslab-agent dev check`)

`gwaslab-agent dev check` runs, in order: manifest `--check`, docs `--check` (incl. 2.1, 2.2, 2.5),
skill-ref `--check`, 2.7. Fails on the first stale step and names the command that fixes it.
Figures (`gallery.py`) stay outside for now: rendering is slow; later, store the hash of
each figure's script and flag figures whose script changed.

### 2.9 v4 pages during the rewrite

Each v4 page still in `docs/` gets one line at the top: "v4 page, being replaced by
[new guide]". Removed with the page when its replacement is ✅ (rule already in `REWRITE.md`).

## 3. Order

### 3.1 Done

Owner check (2.1), `AUDIT.md` (2.5), How it works in the template with `gl:flow` step cards,
the log-anchored step test (2.3), code width check (68 characters), pilot `ops.get_lead`.

### 3.2 Before the next page (small, one session) — done 2026-11-18

| Step | Why now |
|---|---|
| ✅ 2.8 `gwaslab-agent dev check` (manifest → docs → skill-ref → SKILL commands, in order) | every page ends with it; avoids passing on a stale manifest |
| ✅ 2.7 `SKILL.md` commands parsed by the CLI | cheap; agents copy these commands |
| ✅ 2.4 `gwaslab-agent dev audit OP` draft: call chain, needs vs columns read/written, rows and STATUS changed on the sample data, parameters with test hits, log of one run | the first 30 minutes of every audit, automated |

### 3.3 Pages, in data-flow order

Each step trusts the steps before it, so audit in the order data moves through GWASLab.
A page is one unit of work (audit its ops, fix, write or rewrite the page, one commit).

| # | Page (ops) | Tier | Status |
|---|---|---|---|
| 1 | load-save/load (`io.load`, `viz.view_sumstats`) | A | page written; open E4, E5 |
| 2 | load-save/save (`io.save`) | A | page written; open E6, E7 |
| 3 | load-save/multiple-studies (`io.load_multi`, `multi.merge`, `multi.to_long`) | A | page written; open N8 |
| 4 | qc/fix-columns (10 ops: `fix_*`, `normalize_allele`, `sort_*`, `strip_snpid`, `flip_*`) | A | new page |
| 5 | qc/sanity-and-duplicates (`check_sanity`, `check_data_consistency`, `remove_dup`) | A | new page |
| 6 | qc/fill-data (`fill_data`) | A | new page; `gl:method` (2.2) lands here (conversions) |
| 7 | qc/basic-check (`basic_check`, after 4–6: it calls them) + concepts/status-codes | A | page written |
| 8 | harmonize/harmonize (`harmonize`, `check_ref`, `infer_strand`) | A | new page |
| 9 | harmonize: rsid-and-position, genome-build, liftover, allele-frequency, align-to-template, ancestry | A/B | new pages |
| 10 | loci: lead-variants (`get_top`, `get_lead_multi`), filter, nearest-genes, clumping, ld-proxies, novel-loci | A/B/C | 1 page written |
| 11 | analysis, own maths: heritability-and-power, meta-analysis, fine-mapping, simulation | A | new pages |
| 12 | analysis, external tools: ldsc, colocalization, MR, cross-trait, gene-and-cell-type, prs | C | new pages |
| 13 | plot (data transforms only): manhattan-qq, regional-plot, miami-and-stacked, … | B | 1 page written |
| 14 | reference-data: download, local-data, formats, sample-data | B | new pages |

Agent/human blocks (2.6) are added on the first page that needs an agent decision rule
(expected: harmonize). How it works becomes required for a page once its ops are ✅ in
`AUDIT.md`. v4 banners (2.9) are added when a replacement page is published.

### 3.4 Per page: definition of done

1. `gwaslab-agent dev audit OP` draft for each op; read the code path to `algorithm/`.
2. Contract, steps, maths (independent check), edge cases, parameters (`AUDIT.md` columns).
3. Fix bugs with a regression test each; anything not fixed goes to `LOG.md` as open.
4. Page: How it works (steps with `log:` anchors, `gl:flow`), Troubleshooting from the edge
   cases, recipes run by `examples/guides/<slug>.py`, `steps_log()`.
5. Ops move from `op_owners.yaml` to the page front matter; `AUDIT.md` cells and LOG ids.
6. `gwaslab-agent dev check` and the page's tests pass; site checked in the browser; commit.

## Release packaging

- [ ] Include the original UCSC liftOver README with the GRCh37 ↔ GRCh38 chain files
  in each distributed archive. Check the archive contents against the
  [upstream redistribution terms](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/).

## Agent integrations

- [x] Use `gwaslab-agent list ops` in the shared skill and setup docs to check CLI compatibility.
  In a fresh Python 3.12 environment, `pip install -e '.[viz]'` from this checkout
  reports package version `4.2.3` and exposes the v5 ops. The example using
  `test/raw/dirty_sumstats.tsv` with the explicit `gwaslab` format produced a checked GSF
  file (63 rows in, 17 out) and a combined Manhattan and QQ plot.
- [x] Package the shared skill as the native `gwaslab-dsh` bundle under
  `plugins/gwaslab-agent/`. In isolated DeepSeek Harness `0.2.2-rc.3` profiles, verify
  installation from a local archive via **Plugins → Add plugin**, and verify skill
  discovery, bundled guide loading, and CLI invocation through the installed profile.
- [x] Build the `gwaslab-dsh-0.1.0.tgz` archive from the manifest, patch, skill and
  root `LICENSE`. Verify local installation and skill discovery in Harness.
- [x] Set Python distribution metadata to 5.0.0 with a Python 3.12 minimum. Smoke-test
  the built wheel in a clean 3.12 environment.
- [ ] After the v5 source is public, attach the archive to the v5 Release. Verify
  installation from the public URL and the released wheel before updating Agent setup.
