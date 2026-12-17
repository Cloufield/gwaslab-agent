# Maintain GWASLab

Use this workflow to fix a bug, change a feature, update documentation, or audit an operation
in a development checkout. Apply the checks for every area your change affects.

## Locate the change

1. Run `git rev-parse --short HEAD` and `git status --short` from the repository root. Record
   the starting commit and any in-progress changes that overlap with the task. Preserve those
   changes when editing and reviewing the diff.
2. Identify the affected public op IDs, callers, implementation owner, and source for the user
   documentation. Check the layer and ownership rules before moving or adding code. See
   [GWASLab v5 architecture](https://github.com/Cloufield/gwaslab-agent/blob/main/ARCHITECTURE.md).
3. For a registered op, use `gwaslab-agent dev audit <op-id>` to find its declared contract,
   public wrapper, and candidate tests. Use `--no-run` for a source-only report when sample
   data or tools are unavailable. Trace calls from the wrapper, read the test assertions,
   and verify observations on a small fixture. See [Audit an operation](audit-an-operation.md).

## Establish the expected behavior

For a bug, reproduce it with the smallest input that shows the discrepancy. Record the input,
expected value or error, observed result, and the command to repeat it. Use that case as a
regression test when the existing tests do not cover it.

For a refactor or speedup, capture the current output and relevant invariants before editing so
you can compare the same fixture afterward. Use small, deterministic, offline fixtures for
local checks. See [Add a documented test case](documented-test-case.md) when the example belongs
in the published test catalog.

## Run the checks for the change

| Area | What to verify |
| --- | --- |
| Architecture and code | Follow the layer and ownership rules in `ARCHITECTURE.md` §§2–3. Keep pure numeric logic in `algorithm/`, data preparation in its owning layer, and public `@op` wrappers focused on delegation and step recording. Run `lint-imports`, `ruff check src`, and `gwaslab-agent dev structure --check`. The structure baseline only shrinks: `gwaslab-agent dev structure --write-baseline` removes fixed entries and refuses while a violation is new or has grown. Review any change to existing architecture baselines against §6. |
| Tests and public contracts | Run the affected tests first. For code or behavior changes, then run the offline fast tier below. For a public op, check `needs`, `produces`, `requires`, the relevant Python and CLI entry points, and the documented error behavior. Assert values and dtypes, plus row counts, order, `STATUS`, and provenance where relevant. For errors, check that inputs and recorded steps are intact. |
| Documentation and examples | Edit the owning docstring, guide, or method topic. Run the affected generators in order (`gwaslab-agent dev formatbook` for a format mapping, `gwaslab-agent dev manifest`, `gwaslab-agent dev docs`, `gwaslab-agent dev skill-ref`), then run `gwaslab-agent dev check`. Run the examples affected by the change. For a page or navigation edit, run `zensical build --clean` and check the rendered route. See [Build and check the docs](docs-architecture.md) and [Edit a guide](edit-a-guide.md). |
| Calculations and external tools | Collect independent numeric evidence as described below. If an op wraps a tool, verify its version, flags, input column mapping, allele orientation, and parsed output against a small fixture. If the change targets performance, compare end-to-end runtime and peak memory on the same input and report the input size. |
| Third-party code | Port code from another project only when its licence is compatible with GPL-3.0-only, keeping its notices and updating `NOTICE` and `docs/LICENSE.md`. Otherwise write a clean-room rewrite from papers and documentation. See [Integrate third-party code](third-party-code.md). |

Run the offline fast tier from the repository root with the development dependencies installed.

```bash
python -m pytest test -n 8 -m 'not slow and not network and not reference and not manual_io' -q -ra
```

CI checks the line-coverage floors with the offline automatic suite. Slow tests and small
local reference tests run when their requirements are available.

A test without `@pytest.mark.network` fails if it reaches a remote host, including through
the CLI in a subprocess. Give it a small fixture instead of a reference that would be
downloaded, such as `gtf=` for a gene track. A CI runner starts with no references, so a
download that is cached on your machine still happens there.

Property tests (hypothesis) run at most 25 examples each by default. CI sets
`HYPOTHESIS_PROFILE=full` so each runs its own `max_examples`; set it locally when you change a
calculation that a property test covers (`test/_support/hypothesis_budget.py`).

```bash
python scripts/coverage_by_layer.py --check -- -m 'not network and not manual_io'
```

Run full-size data workflows and exhaustive examples locally after preparing their inputs.
To select only the local examples that can run offline, use `-m 'manual_io and not network'`.

```bash
python -m pytest test -m manual_io
```

When an affected case needs an extra, tool, or reference fixture, run that case explicitly in an
environment that provides it. Record any remaining skips and the checks they leave unverified.
Follow the existing full and nightly test tiers for merge and release validation described in
`ARCHITECTURE.md` §5.7.

## Verify a calculation

1. **State the method.** Write down the formula, input units and effect scale, statistical
   conventions, and boundary behavior relevant to the change. Keep the formula and reference for a
   native method in its NumPy docstring and describe input selection, examples, and cross-route
   behavior in the matching topic under `docs_build/methods/`.
2. **Establish an independent result.** Use a hand-worked case, an independent implementation,
   or a pinned reference-tool output. Record the fixture, expected and observed values, units,
   tolerance, and reproduction command. Record the reference tool and version when used.
   For table outputs, use the column- and dtype-aware comparison helpers in
   `test/_support/compare.py`. Check identifiers, counts, alleles, and `STATUS` exactly.
3. **Check the algorithm and its callers.** Exercise relevant boundaries, such as extreme p-values,
   missing values, degrees of freedom, allele flips, build mismatches, or LD matrix ordering.
   Verify the math at the algorithm layer and verify that affected public routes select the right
   columns, pass the intended defaults, and align results to the right variants or samples.
4. **Get the scientific result reviewed.** When an existing public op changes its scientific
   results, give the maintainer the old and proposed behavior, affected inputs or callers, and
   independent evidence. This includes changes to a formula, default model, missing-value policy,
   or allele convention that alter results. After maintainer confirmation, update the affected
   calculation documentation and regenerate any affected golden outputs with
   `scripts/update_golden.py` for the named tests. A refactor or speedup that stays within the
   existing tolerances goes through regular review with equivalence evidence.

### Example with `qc.fill_data`

Trace the public op in `sumstats/mixins/qc.py` through `qc/fill.py` to
`algorithm/core/conversions.py`. For `BETA=-0.2` and `SE=0.1`, expect `Z=-2`, `CHISQ=4`,
and two-sided `P=erfc(2/√2)≈0.0455002638964`. Swapping the effect and non-effect alleles
reverses BETA and Z while preserving P and CHISQ. At `Z=40`, expect a finite
`MLOG10P≈349.135976464` even when float64 P underflows to zero. The [method topic](../methods/z-p-chi-square.md)
describes the source-column priorities and boundary behavior.

Run the core and QC tests, then check the public CLI and its parity with Python.

```bash
python -m pytest test/algorithm/core/test_conversions.py test/qc/test_fill.py -q -ra
python -m pytest test/cli/test_cli_v5.py::test_fill_data 'test/contract/test_api_cli_parity.py::test_api_and_cli_give_the_same_table[qc.fill_data]' -q -ra
```

## Hand off the evidence

Include these details in the PR description or final report.

- Starting commit, overlapping worktree changes, and the affected op IDs, modules, and docs.
- Reproduction command and expected versus observed behavior. For a calculation change, include
  the independent reference and tolerance. For a public scientific result change, record the
  maintainer's decision or mark it as awaiting review.
- Checks run, outcomes, and any skipped or unverified behavior with the reason. Label a failure
  as pre-existing only after reproducing it on the starting baseline.

For a standalone op audit, mark only the verified cells in `docs_build/AUDIT.md`. Record confirmed
discrepancies and the command and fixture used to reproduce them in `docs_build/LOG.md`. See
[Audit an operation](audit-an-operation.md).
