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
- `gwaslab dev docs --check` fails when an op has no page, two pages, or a listed op is not
  in the manifest (`guides.check_owners`). The Ops column of `REWRITE.md` was dropped: the
  YAML is the one list.

### 2.2 Formula and references come from `algorithm/`

- `@op(..., method=("gwaslab.algorithm.core.genomic_control.lambda_gc_from_p", ...))` names the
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

### 2.4 Audit card is a draft, not a record

- `gwaslab dev audit OP` writes `docs_build/audit/<op>.md` from `templates/audit.md`:
  call chain, manifest contract vs observed (columns read/written, rows removed, STATUS
  digits changed on sample data), parameter list with test hits, log lines of one run.
- The auditor fills logic, maths, edge cases. Results go to: docstring (`Notes`,
  `References`), guide (How it works, Troubleshooting), tests, `LOG.md`.
- The card is deleted once its results are moved; `docs_build/audit/` is git-ignored.

### 2.5 Three record files, three roles

| File | Holds | Does not hold |
|---|---|---|
| `docs_build/AUDIT.md` | one row per op: contract · steps · maths · edges · params · page, ✅/⬜/n.a., LOG ids | descriptions of problems |
| `docs_build/LOG.md` | every error found and every revision | status per op |
| `AGENT_FEEDBACK.md` | traps an agent falls into, pointing to the LOG id | a second copy of the LOG entry |

`--check` fails when `AUDIT.md` misses an op of the manifest or names one that does not exist.

### 2.6 Two renderings of one guide

- `<!-- agent --> ... <!-- /agent -->`: decision rules for agents. HTML comment, so the site
  never shows it; the skill export unwraps it.
- `<!-- human --> ... <!-- /human -->`: shown on the site, dropped from the skill (long
  explanation, figures).
- The skill export also drops, without markers: images, `??? note "Changes from v4"`, tab
  markup (keeps the CLI tab). Everything else is shared.

### 2.7 `SKILL.md` checked

- Every `gwaslab …` command in a bash fence of `SKILL.md` and of the skill tasks is parsed by
  the CLI parser (nothing runs): group, op and flags must exist.
- The exit-code table is compared with the exit codes in `gwaslab_cli`.

### 2.8 One entry point

`gwaslab dev check` runs, in order: manifest `--check`, docs `--check` (incl. 2.1, 2.2, 2.5),
skill-ref `--check`, 2.7. Fails on the first stale step and names the command that fixes it.
Figures (`gallery.py`) stay outside for now: rendering is slow; later, store the hash of
each figure's script and flag figures whose script changed.

### 2.9 v4 pages during the rewrite

Each v4 page still in `docs/` gets one line at the top: "v4 page, being replaced by
[new guide]". Removed with the page when its replacement is ✅ (rule already in `REWRITE.md`).

## 3. Order

| # | Step | Size | Unblocks |
|---|---|---|---|
| 1 | 2.1 owner check + `op_owners.yaml` — done | small | knowing what to audit |
| 2 | 2.5 `AUDIT.md` from the manifest + check | small | tracking |
| 3 | template: How it works, agent/human blocks; 2.6 export | medium | writing pages |
| 4 | 2.3 log-anchored step test | small | keeping steps true |
| 5 | 2.2 `method=` + `gl:method` | medium | formulas in pages |
| 6 | 2.4 `dev audit` draft generator | medium | faster audits |
| 7 | 2.7 SKILL check, 2.8 `dev check`, 2.9 banners | small | — |
| 8 | Pilot: `ops.get_lead` end to end; adjust template; then A-tier ops (qc, harmonize) | — | — |

Steps 1–4 are enough to start auditing; 5–7 can follow the pilot.
