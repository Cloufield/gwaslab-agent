---
# Copy to docs/guides/<stage>/<slug>.md, then run `gwaslab dev docs`: it fills every
# <!-- gl:... --> directive (up to <!-- /gl -->) from the ops manifest. `--check` enforces
# this layout and fails when a filled block is stale.
title: Short task name            # nav and <title>
summary: One sentence, what the task produces.   # op card, skill index
ops:              # ops this page explains; must exist in the manifest
  - group.op_name
stage: plot                       # load-save | qc | harmonize | loci | analysis | plot | reference-data
skill: true                       # export to plugins/gwaslab/skills/gwaslab/references/tasks/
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
    gwaslab group op-name --in s.gsf --out result.tsv
    ```

=== "Python"

    ```python
    --8<-- "examples/guides/<slug>.py:quick"
    ```

What the output looks like (table excerpt or figure).

## Before you start

<!-- gl:requirements group.op_name -->

- Anything the manifest cannot know (a column to fill first, a reference to download).

## Recipes

### Goal phrased as a task

One sentence, then the code, then at most five lines on what changed.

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
