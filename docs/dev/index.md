# Development

Find the source for a feature, check its behavior, or update the documentation that describes it.
To see what starts agent work on this repository and how formats, analyses and plots are added,
read [How agents maintain the repository](development-workflow.md).
Before porting code from another project, check the licence rules in
[Integrate third-party code](third-party-code.md).

## Codebase

Trace imports between packages in [Package architecture](../reference/architecture.md) or locate a module or function in the [Module tree](../reference/modules.md).

## Testing & validation

[Audit an operation](audit-an-operation.md) to compare its contract with a sample run, or [add a documented test case](documented-test-case.md) to publish a reproducible result. The [overnight random test](random-test-2026-11.md) of November 2026 ran GWASLab on randomly drawn GWAS Catalog studies and records the issues it found and how each was fixed.

## Documentation

[Edit a guide](edit-a-guide.md), use the [diagram components](components.md) to illustrate a workflow, then [build and check the docs](docs-architecture.md) to preview the result.

## Releases

[Release a version](release.md): set the version, write the update log, build the files in CI and upload them to PyPI.
