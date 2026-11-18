# Docs build files

Not published; kept outside `docs/` because zensical publishes everything under it.

- `templates/guide.md`: layout of a task guide (`docs/guides/<stage>/<slug>.md`).
- `templates/concept.md`: layout of a concept page (`docs/concepts/<slug>.md`).

`gwaslab dev docs` fills the `<!-- gl:... -->` blocks of the guides and regenerates
`docs/reference/`; `gwaslab dev skill-ref` exports the guides with `skill: true` to
`plugins/gwaslab/skills/gwaslab/references/tasks/`. Both take `--check`.

## Where every page comes from

See `docs/dev/docs-architecture.md` (site: Development → How the docs are built): sources,
build commands, outputs for people and agents, and checks. Keep the diagram there only.

## Records

Not published.

| File | Holds |
|---|---|
| `docs_build/REWRITE.md` | the pages being rewritten, their status and what each replaces |
| `docs_build/LOG.md` | every error found while writing the docs, and every revision |
| `docs_build/op_owners.yaml` | the page that will explain each op not yet in a written guide |
| `docs_build/PLAN.md` | the planned changes to this pipeline |
| `docs_build/AUDIT.md` (planned) | the audit status of each op |
| `AGENT_FEEDBACK.md` | traps agents fall into, pointing to the `LOG.md` entry |
| `docs_build/templates/` | layouts of a guide and a concept page |

Pages under `docs/` that are not in `docs/guides/` (for example `Visualization.md`) are v4
pages written by hand. They are removed when the guide that replaces them is done;
`docs_build/REWRITE.md` lists which.
