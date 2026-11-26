# Edit a guide

Update the source behind a task guide so its instructions, examples, and agent reference agree. The [Basic check guide](../guides/qc/basic-check.md) shows the finished layout.

## Find the source

| What you want to change | Where to edit |
|---|---|
| When to use an operation, steps, troubleshooting | The guide in `docs/guides/`. In **How it works**, record steps in execution order and quote the beginning of each log line with `log:` or `log?:` for an optional step. |
| Parameters, defaults, required columns or tools | The operation signature, NumPy docstring and `@op` contract. These supply the manifest and the guide's generated tables. |
| A runnable Python example | The named snippet in `examples/guides/` that the guide includes. Keep its snippet name in sync with the include. |
| A figure or diagram | The script that draws the figure, or the guide's numbered steps for a generated flow diagram. For a hand-drawn workflow, see [Diagram components](components.md). |
| A formula and its sources | The named function's NumPy docstring and the topic in `docs_build/calculations/`. Link the guide to the relevant [Calculations](../calculations/index.md) page. |

## Update the guide

For a new page, start from `docs_build/templates/guide.md` and add the page to the appropriate group in `mkdocs.yml`. Set `title`, `summary`, `stage`, and the operation IDs in `ops`. Each operation has one owner. Move its entry from `docs_build/op_owners.yaml` when the guide takes ownership. Set `skill: true` to export the guide to the agent skill.

Write prose outside generated blocks. The builder replaces the content between a `<!-- gl:… -->` directive and `<!-- /gl -->`. Use `gl:summary` for the operation summary, `gl:requirements` for inputs and tools, `gl:options` for parameters, and `gl:flow` for the diagram derived from **How it works**.

## Check the result

If you changed the operation's signature or contract, rebuild its manifest first. Then regenerate the guide and the agent reference and check that the outputs match their sources.

```bash
gwaslab-agent dev docs
gwaslab-agent dev skill-ref
gwaslab-agent dev check
```

Run the guide tests after changing an example, then open the guide in the [site preview](docs-architecture.md#preview-the-site) to inspect its code tabs and figures.

```bash
pytest test/test_docs_guides.py
```
