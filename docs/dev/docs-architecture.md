# How the docs are built

The docs have two readers: **people**, who read this site, and **agents**, which read the
GWASLab skill (`plugins/gwaslab/skills/gwaslab/`). Both are built from the same source
files. Each fact is written in one place; every other copy is generated from it and is never
edited by hand. This page shows where each page comes from and which command rebuilds it.

Boxes marked *planned* are not built yet; the change plan is `docs_build/PLAN.md`.

## Sources and outputs

```mermaid
flowchart LR
  subgraph S["Sources (edit these)"]
    direction TB
    OP["Op code<br/>@op + signature + docstring"]
    YAML["op_topics.yaml<br/>pipelines/*.yaml"]
    ALG["algorithm/ docstrings<br/>formula + References"]
    GUIDE["Task guides<br/>docs/guides/"]
    EX["Guide examples<br/>examples/guides/*.py"]
    FIG["Figure scripts<br/>examples/7_visualization/"]
    SKILLMD["SKILL.md"]
  end

  MAN[("ops_manifest.json<br/>(generated hub)")]

  subgraph P["For people: this site"]
    direction TB
    REF["Ops reference + Objects<br/>docs/reference/"]
    GP["Guide pages<br/>with generated blocks"]
    IMG["Figures + Gallery"]
  end

  subgraph A["For agents: the skill"]
    direction TB
    SKOPS["references/ops.md"]
    SKT["references/tasks/*.md"]
    SKM["SKILL.md"]
  end

  OP -- "dev manifest" --> MAN
  YAML -- "dev manifest" --> MAN
  MAN -- "dev docs" --> REF
  MAN -- "dev docs" --> GP
  GUIDE -- "dev docs" --> GP
  EX -- "dev docs" --> GP
  ALG -. "planned" .-> GP
  MAN -- "dev skill-ref" --> SKOPS
  GUIDE -- "dev skill-ref" --> SKT
  FIG -- "scripts, gallery.py" --> IMG
  SKILLMD -- "copied as is" --> SKM
```

Edge labels are the `gwaslab` commands that rebuild the target.

- **Op code** declares each op once: `@op(needs=..., produces=..., requires=..., topic=...)`
  on the method, with its parameters from the signature and their descriptions from the
  NumPy docstring.
- **`gwaslab dev manifest`** reads every op and writes `src/gwaslab/data/ops_manifest.json`.
  The manifest is the hub: the CLI (`gwaslab describe`, `--dry-run`), the reference pages
  and the skill all read it.
- **`gwaslab dev docs`** writes `docs/reference/`: one page per op group with the Python and
  CLI call of every op, the feature explorer, the Objects page (members that are not ops,
  read by mkdocstrings), the architecture and module pages. It also fills the generated
  blocks of the task guides.
- **`gwaslab dev skill-ref`** writes the skill's `references/ops.md` and, for every guide
  with `skill: true`, an agent version of it in `references/tasks/`.
- **Figures** are drawn by the scripts in `examples/7_visualization/` into
  `docs/images/viz/`; `gallery.py page` writes the Gallery page from `gallery.yaml`.
- **`SKILL.md`** (the agent's procedure: find the op, `--dry-run`, run, read the exit code)
  is written by hand.

## Inside a task guide

A guide (`docs/guides/<stage>/<slug>.md`) mixes text written by hand with blocks filled by
`gwaslab dev docs`. A generated block sits between `<!-- gl:KIND ... -->` and `<!-- /gl -->`;
its content is replaced on every run.

| Part | Source | On the site | In the skill |
|---|---|---|---|
| Front matter | written by hand | title, nav | title, index |
| Prose | written by hand | yes | yes, without figures and the v4 note |
| `gl:summary`, `gl:requirements`, `gl:options` | manifest | yes | yes |
| Code snippets | `examples/guides/*.py` | yes, CLI and Python tabs | yes |
| How it works (planned) | written by hand; each step names the log line it prints | yes | yes, one line per step |
| `gl:method` (planned) | `algorithm/` docstrings | yes | yes |
| `<!-- agent -->` block (planned) | written by hand | no (HTML comment) | yes |
| `<!-- human -->` block (planned) | written by hand | yes | no |

## One source per fact

| Fact | Edit here | Never edit |
|---|---|---|
| Parameters, defaults, choices | the op's signature and docstring | `docs/reference/`, `ops.md`, `gl:` blocks |
| Needed columns, output, tools | `@op(needs=..., produces=..., requires=...)` | same |
| Formula and literature | `algorithm/` docstring (`Notes`, `References`) | the guide (planned: pulled in by `gl:method`) |
| Order of steps | the op's log lines | — (the guide quotes them; planned check) |
| Which page explains an op | the guide's front matter `ops:`; `docs_build/op_owners.yaml` until the page is written | — |
| Why, when, what goes wrong | the guide's prose | the skill task |
| Example code | `examples/guides/*.py` | code inside the guide |
| Figures | the figure scripts | `docs/images/viz/*.png` |
| Agent procedure | `SKILL.md` | — |

## Checks

Every generated output has a `--check` that fails when it is stale and names the command
that fixes it.

| Output | Rebuild | Check | Also checks |
|---|---|---|---|
| `ops_manifest.json` | `gwaslab dev manifest` | `gwaslab dev manifest --check` | — |
| `docs/reference/`, guide `gl:` blocks | `gwaslab dev docs` | `gwaslab dev docs --check` | guide layout, unknown ops or parameters in `gl:` blocks, v4 calls in guides, every op has exactly one page (`docs_build/op_owners.yaml`) |
| Skill `ops.md`, `tasks/` | `gwaslab dev skill-ref` | `gwaslab dev skill-ref --check` | — |
| Guide examples | — | `pytest test/test_docs_guides.py` | every example script runs |
| Gallery page | `python examples/7_visualization/gallery.py page` | `... page --check` | — |
| Figures | the figure scripts | none | — |
| `SKILL.md` | — | none (planned: commands parsed by the CLI) | — |

Run the manifest check first: `dev docs` and `dev skill-ref` read the committed manifest, so
an op changed without `gwaslab dev manifest` passes them with old content. A single
`gwaslab dev check` that runs them in order is planned.

## What to run after a change

| You changed | Run |
|---|---|
| An op's parameters, docstring or `@op` arguments | `gwaslab dev manifest`, then `gwaslab dev docs`, then `gwaslab dev skill-ref` |
| A guide's prose | `gwaslab dev docs --check`; `gwaslab dev skill-ref` if `skill: true` |
| A guide example | `pytest test/test_docs_guides.py`; `gwaslab dev skill-ref` |
| A figure script | the script, then `python examples/7_visualization/gallery.py review` to compare |
| `gallery.yaml` | `python examples/7_visualization/gallery.py page` |

Work records (pages being rewritten, errors found, the change plan) are kept in
`docs_build/`, outside the site; see `docs_build/README.md`.
