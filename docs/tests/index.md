# Tests

Check how GWASLab matches reference alleles, flips effect statistics, combines
study results, and extracts lead variants. The classification cases cover novel
loci, cis/trans relative to a gene, and overlap with known variant sets. Each
case shows the input, expected result, observed output, and a command to
reproduce the test.

Use **Workflow branch** to find cases from the [QC decision tree](../QCDecisionTree.md)
and the [harmonization decision tree](../HarmonizationDecisionTree.md). A passing
test can confirm that QC correctly removed a row or that a reference comparison
correctly left a variant unresolved.

To publish an example in this catalog, follow [Add a documented test case](../dev/documented-test-case.md).

<div id="test-catalog" data-index="../reference/test-catalog.json" data-evidence="evidence.json">
  <p><a href="../reference/test-catalog.json">Download the test catalog as JSON</a>.</p>
</div>
