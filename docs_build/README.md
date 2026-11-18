# Docs build files

Not published; kept outside `docs/` because zensical publishes everything under it.

- `templates/guide.md`: layout of a task guide (`docs/guides/<stage>/<slug>.md`).
- `templates/concept.md`: layout of a concept page (`docs/concepts/<slug>.md`).

`gwaslab dev docs` fills the `<!-- gl:... -->` blocks of the guides and regenerates
`docs/reference/`; `gwaslab dev skill-ref` exports the guides with `skill: true` to
`plugins/gwaslab/skills/gwaslab/references/tasks/`. Both take `--check`.

## Where every page comes from

Each fact is written once, in a source file. Everything else is generated from it and
must not be edited by hand. Dashed boxes are planned (see `REWRITE.md` Principles).

```mermaid
flowchart LR
  classDef src fill:#e8f1fb,stroke:#3b6ea8,color:#111
  classDef gen fill:#f3f3f3,stroke:#888,color:#111
  classDef out fill:#eaf6ea,stroke:#3a8a3a,color:#111
  classDef plan fill:#fff,stroke:#b07a00,stroke-dasharray:5 4,color:#111
  classDef log fill:#fdf1e6,stroke:#c0702a,color:#111

  subgraph SRC["Sources: written by hand"]
    OPCODE["Op code<br/>@op(needs, produces, requires, topic)<br/>+ signature + NumPy docstring<br/>src/gwaslab/sumstats, api"]:::src
    TOPICS["op_topics.yaml<br/>pipelines/*.yaml<br/>src/gwaslab/data"]:::src
    GUIDE["Task guides<br/>docs/guides/&lt;stage&gt;/&lt;slug&gt;.md<br/>prose, How it works, Troubleshooting"]:::src
    AGENTBLK["Agent-only blocks in guides<br/>decision rules"]:::plan
    EX["Guide examples<br/>examples/guides/*.py"]:::src
    GAL["Figure scripts<br/>examples/7_visualization + gallery.yaml"]:::src
    SKILLMD["SKILL.md<br/>agent procedure, exit codes"]:::src
  end

  subgraph AUD["Audit (per op)"]
    AUDTOOL["gwaslab dev audit &lt;op&gt;<br/>runs op on sample data"]:::plan
    CARD["Audit card<br/>docs_build/audit/&lt;op&gt;.md<br/>contract, steps, maths, edges, params"]:::plan
    LOG["docs_build/LOG.md<br/>errors + revisions"]:::log
    AUDIT["docs_build/AUDIT.md<br/>status per op"]:::plan
    TESTS["test/*.py<br/>regressions from audit"]:::src
  end

  MAN["ops_manifest.json<br/>src/gwaslab/data (committed)"]:::gen

  subgraph SITE["Docs site (people)"]
    REF["docs/reference/*.md<br/>explorer, architecture, modules"]:::out
    FILLED["Guides with filled gl: blocks<br/>summary, requirements, options"]:::out
    IMG["docs/images/viz/*.png"]:::out
  end

  subgraph SKILL["Agent skill: plugins/gwaslab/skills/gwaslab"]
    SKOPS["references/ops.md, pipelines.md"]:::out
    SKTASK["references/tasks/*.md<br/>agent rendering of guides"]:::out
  end

  DESCRIBE["gwaslab describe / --dry-run<br/>(runtime)"]:::out

  OPCODE -- "dev manifest" --> MAN
  TOPICS --> MAN
  MAN -- "dev docs" --> REF
  MAN -- "dev docs (gl: blocks)" --> FILLED
  GUIDE --> FILLED
  EX -- "--8&lt;-- snippets" --> FILLED
  GAL -- "gallery.py" --> IMG
  MAN -- "dev skill-ref" --> SKOPS
  GUIDE -- "dev skill-ref (skill: true)" --> SKTASK
  AGENTBLK -.-> SKTASK
  MAN -- "gl: blocks" --> SKTASK
  MAN --> DESCRIBE
  SKILLMD --- SKOPS

  OPCODE -.-> AUDTOOL
  MAN -.-> AUDTOOL
  AUDTOOL -.-> CARD
  CARD -. "steps, formulas, edge cases" .-> GUIDE
  CARD -.-> AUDIT
  CARD -- "bugs" --> LOG
  CARD -- "fixes" --> TESTS
  LOG -- "agent traps" --> AF["AGENT_FEEDBACK.md"]:::log
```

| File | Source or generated | Edit by hand? | Checked by |
|---|---|---|---|
| `src/gwaslab/data/ops_manifest.json` | `@op` + signature + docstring, `op_topics.yaml` | no; `gwaslab dev manifest` | `dev manifest --check` |
| `docs/reference/*` | manifest, pipelines yaml, source tree | no; `gwaslab dev docs` | `dev docs --check` |
| `<!-- gl:... -->` blocks in guides | manifest | no; `gwaslab dev docs` | `dev docs --check` |
| guide prose | — | yes | `dev docs --check` (layout), `test_docs_guides.py` (examples run) |
| `examples/guides/*.py` | — | yes | `test_docs_guides.py` |
| `docs/images/viz/*.png` | `examples/7_visualization`, `gallery.yaml` | no; `gallery.py` | — |
| skill `SKILL.md` | — | yes | — |
| skill `references/ops.md`, `pipelines.md`, `tasks/*` | manifest, guides | no; `gwaslab dev skill-ref` | `dev skill-ref --check` |
| `docs_build/LOG.md`, `AGENT_FEEDBACK.md` | — | yes | — |

Pages under `docs/*.md` that are not guides (`Visualization.md`, `Styles.md`, …) are v4-era
pages written by hand; `REWRITE.md` lists which guide replaces each.
