---
# Copy to docs/guides/<stage>/<slug>.md, then run `gwaslab-agent dev docs`: it fills every
# <!-- gl:... --> directive (up to <!-- /gl -->) from the ops manifest. `--check` enforces
# this layout and fails when a filled block is stale.
title: Short task name            # nav and <title>
summary: One sentence, what the task produces.   # op card, skill index
ops:              # ops this page explains; must exist in the manifest
  - group.op_name
stage: plot                       # load-save | qc | harmonize | loci | analysis | plot | reference-data
skill: true                       # export to plugins/gwaslab-agent/skills/gwaslab/references/tasks/
---

# Short task name

One or two sentences: what the op does and what comes out.

<!-- gl:summary -->

## When to use

- The situation this page is for (2–4 bullets).
- How it differs from the closest other op, with a link.

## Quick start

=== "CLI"

    ```bash
    gwaslab-agent group op-name --in s.gsf --out result.tsv
    ```

=== "Python"

    ```python
    --8<-- "examples/guides/<slug>.py:quick"
    ```

What the output looks like (table excerpt or figure).

## Before you start

<!-- gl:requirements group.op_name -->

- Anything the manifest cannot know (a column to fill first, a reference to download).

## How it works

What the op does to the data, step by step, in the order it runs. Each step: what is
kept, changed, removed or flagged (rows, columns, STATUS digit), the rule or formula, and,
in backticks at the end, the start of the log line the step prints: `log: -Found`. Use
`log?:` for a step that runs only with an option or some input. The guide test runs the
op (`steps_log()` in the page's example script) and checks the log shows these lines in
this order. `gl:flow` draws the numbered steps as cards (dashed: `log?:` steps);
edit the list, never the chart.

<!-- gl:flow group.op_name -->

1. **Short step name.** Rule, with the formula and reference when there is one.
   `log: -Start of the log line`
2. **Optional step.** Runs only with `option=True`. `log?: -Start of its log line`

Optional section until the page's ops are audited (`docs_build/AUDIT.md`), then required.

## Recipes

### Goal phrased as a task

One sentence, then the code, then at most five lines on what changed. Code lines fit
in 68 characters (the code column); split long CLI commands with ` \` before a flag.

```python
--8<-- "examples/guides/<slug>.py:recipe_name"
```

## Key options

<!-- gl:options group.op_name param_a param_b -->

## Troubleshooting

| Symptom | Cause | Fix |
|---|---|---|
| What the user sees (log line, exit code, empty result) | Why | Command or option that fixes it |

## See also

- [Related task](../stage/other.md): one phrase on how it relates.

??? note "Changes from v4"
    v4 call → v5 call. Dropped parameters. Shown collapsed; not exported to the skill.
