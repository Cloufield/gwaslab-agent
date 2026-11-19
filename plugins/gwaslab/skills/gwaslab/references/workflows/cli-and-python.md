# CLI and Python

Read when choosing an interface, diagnosing a failed operation, or handing off or
resuming a run.

## Choose an interface

Use the CLI for standalone commands and reproducible pipelines. Use Python when the
user asks for Python or when the result feeds further Python code. Start with
`gl.load(...)` for a file, even when older examples use the `gl.Sumstats(...)`
constructor. Inspect the current op's arguments with `gwaslab describe <group>.<op>`
and use the appropriate owner (`Sumstats`, `SumstatsMulti`, or `gl`).

Load raw text with `io.load` and keep GSF between standalone CLI steps. For ops that
take `--in`, use a GSF input. Pipelines load their declared raw or GSF inputs. Use the
[load guide](../tasks/load.md) for named formats and column mapping.

Sumstats-changing CLI ops write a new GSF via `--out`. In Python, use
`ss.save(fmt="gsf", out=...)` for one study and `ms.to_gsf(...)` for a
`SumstatsMulti`. Use `ss.copy()` before an in-place Python change when you need to
keep the original object. See [save and export](../tasks/save.md) and
[multiple studies](../tasks/multiple-studies.md) for output names and study counts.

## Preflight and results

Inspect the installed schema with `gwaslab describe <group>.<op>` or
`gwaslab describe <pipeline>`. For a standalone op, `--dry-run` resolves the flags
and checks that paths passed to `--in` exist. For a pipeline it resolves the steps
and checks the declared input paths. Verify raw files passed as op parameters
(for example `io.load --path`), file contents, columns, extras, tools, reference
compatibility, and possible downloads separately.

Parse the single JSON result on stdout. Read the diagnostic log on stderr or save it
with `--log PATH`. On success check `outputs`, `value`, and any available
`summary.rows_in` and `summary.rows_out`. Confirm outputs exist and use the actual
paths returned by the op.

| Exit | Meaning | Action |
|---|---|---|
| 0 | Success | Inspect outputs, result and warnings. |
| 1 | Unexpected failure | Preserve the error, command and log. |
| 2 | Usage error | Recheck command, input arguments and current schema. |
| 3 | Input error | Check files, format and needed columns. |
| 4 | Missing dependency | Check the named extra, tool, reference or network requirement. |
| 5 | Operation failure | Inspect the error and log for the data or method condition that failed. |

Treat `error.hint.op` and `error.hint.command` as suggestions. Check whether the fix
changes data, installs software, or downloads anything. When appropriate, validate the
fix, write to a new path, and retry using the corrected input. If it still fails, report
the unresolved condition rather than repeatedly running the same command.

## Reproduce or resume

Generate a pipeline draft from the history in a GSF and review its inputs, parameters
and outputs before running it. Keep the output directory and its checkpoints together
when resuming the same pipeline.

```bash
gwaslab io history --in s.gsf --as-pipeline review.yaml
gwaslab run review.yaml --in raw.tsv --out-dir run --dry-run
```

See the [built-in pipelines](../pipelines.md) for the list of steps and which steps
have checkpoints. Use `--resume` with the same pipeline, inputs, settings, and output
directory.
