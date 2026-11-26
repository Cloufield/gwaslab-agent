# Audit an operation

Compare a registered operation's declared inputs and outputs with its implementation, tests, and behavior on sample data. The audit produces a Markdown report for one operation.

## Run the audit

From a development checkout, use the dotted operation ID. This example runs the basic QC workflow on the bundled BioBank Japan type 2 diabetes sample.

```bash
gwaslab-agent dev audit qc.basic_check
```

Open `docs_build/audit/qc.basic_check.md`. To inspect the code and test references without running the sample, add `--no-run`. For operations that need extra inputs or tools, the report identifies what you need to supply for a manual run.

## Read the report

| Section | What to look for |
|---|---|
| Contract | Compare the declared columns and tools with the reserved columns the code touches. A column can be optional, required, or produced along the way. |
| Call chain | Follow source locations through up to three levels of calls resolved by name. Inspect calls through attributes in the source. |
| Parameters | Review the listed test files for each argument. The search finds mentions of parameters and flags. Read the assertions to see which behavior they exercise. |
| Run on sample data | Check row counts, column types, changed values, and `STATUS` transitions against the log. QC operations receive the raw table. Other supported operations receive a table prepared with basic QC. |

## Verify a finding

Pick a change in the sample output and reproduce it with a small input and a known expected result. For example, follow a position through basic QC and compare its resulting `STATUS` with the [QC decision tree](../QCDecisionTree.md).

Record confirmed behavior in the guide and tests, update the operation's row in `docs_build/AUDIT.md`, and record discrepancies in `docs_build/LOG.md`. To publish the result alongside its inputs, [add a documented test case](documented-test-case.md).
