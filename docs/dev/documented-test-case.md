# Add a documented test case

Publish a small, reproducible example in the [Tests catalog](../tests/index.md). Each entry names the module under test and shows the input, expected values, observed values, and command to repeat the check.

## Write an offline example

In a test file under `test/`, mark the test with the dotted name of an existing module. Use the first line of the docstring to describe the behavior. Give the fixture small JSON-compatible dictionaries and use the same keys for expected and observed values.

```python
import pytest

from gwaslab_agent.algorithm.core.ess import metal_effective_sample_size


@pytest.mark.docs_case("gwaslab_agent.algorithm.core.ess")
def test_balanced_effective_sample_size(docs_case):
    """A study with 50 cases and 50 controls has an effective sample size of 100."""
    docs_case.describe({"cases": 50, "controls": 50}, {"N_EFF": 100})
    result = metal_effective_sample_size(50, 50)
    docs_case.verify({"N_EFF": float(result)})
```

For a case that needs an optional local executable, add the appropriate `pytest.mark.tool` marker so the result records a skip when the executable is unavailable.

## Link a workflow branch

For a case in the [QC](../QCDecisionTree.md) or [harmonization](../HarmonizationDecisionTree.md) decision tree, use the branch ID in three places. The existing [Valid POS branch](../QCDecisionTree.md#qc-pos-valid) illustrates the convention.

1. Give the decision-tree link a unique `id` beginning with `qc-` or `harm-`. Set its `href` to `tests/index.md?branch=<id>` and its `data-test-branch` to the label readers will see, such as `Valid POS`.
2. Pass that literal ID after the module name in `@pytest.mark.docs_case`. A test that exercises several branches may list each one.
3. Call `docs_case.describe_workflow(settings, scenarios)` with one `(condition, branch_ids, inputs, expected)` tuple for each outcome. Give each condition a distinct name and pass the observed results to `docs_case.verify` keyed by those names.

Run the existing position example from the repository root to see the fixture in use.

```bash
pytest test/qc/test_qc_workflow_decisions.py::test_coordinate_boundaries_and_removal
```

## Check the published result

With the development dependencies installed, rebuild the catalog and record fresh results.

```bash
gwaslab-agent dev docs
python scripts/run_docs_tests.py
```

The first command validates the links between branches and tests and writes `docs/reference/test-catalog.json`. The second writes the observed results to `docs/tests/evidence.json`. In the [site preview](docs-architecture.md#preview-the-site), open **Tests** and select the module or workflow branch. For the example above, inspect the [Valid POS test results](../tests/index.md?branch=qc-pos-valid).
