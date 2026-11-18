# Use with agents

GWASLab ships a skill that teaches coding agents (Claude Code and other agents that read
`SKILL.md` skills) to run its CLI: which op fits a task, how to validate a command before
running it, and how to react to errors.

## Why the CLI suits agents

- **One JSON result per command** on stdout; the log goes to stderr.
- **Fixed exit codes**: 2 usage, 3 input, 4 missing dependency, 5 op failed, 1 bug.
- **Hints**: on error, `error.hint.command` is the command that fixes the problem.
- **`--dry-run`** checks inputs, parameters, needed columns and requirements without
  running anything.
- **`gwaslab describe <group>.<op>`** prints every parameter with type, default and
  choices as JSON.

## Install the skill

=== "Claude Code"

    ```text
    /plugin marketplace add Cloufield/gwaslab
    /plugin install gwaslab@gwaslab
    ```

=== "Other agents"

    Copy the skill folder into the agent's skills directory:

    ```bash
    git clone --depth 1 https://github.com/Cloufield/gwaslab
    cp -r gwaslab/plugins/gwaslab/skills/gwaslab ~/.claude/skills/
    ```

    Use the folder your agent reads skills from instead of `~/.claude/skills/`.

GWASLab itself must be installed where the agent runs commands
([Install](install.md)); the skill applies to GWASLab 5.

## What the skill contains

| File | Content |
|---|---|
| `SKILL.md` | Procedure (check install → find op → dry run → run → read result), data flow, task map, rules |
| `references/tasks/*.md` | One guide per task, generated from these docs' task guides |
| `references/ops.md` | Every op and parameter, generated from the ops manifest |
| `references/pipelines.md` | Built-in pipelines |

The task guides on this site and the skill's `references/tasks/` come from the same
pages, so the agent reads what you read.

## Example prompts

- "Load `raw.tsv.gz` (REGENIE output, GRCh38), run QC, and plot Manhattan and QQ."
- "Find the lead variants at 5e-8 and draw a regional plot of the strongest one with LD
  from `eas.vcf.gz`."
- "Convert these sumstats to LDSC format and estimate heritability."

The agent asks before downloading reference data, which can be tens of GB.
