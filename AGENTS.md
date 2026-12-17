# Maintaining GWASLab

- Follow the [maintenance handbook](docs/dev/maintain-gwaslab.md) for change assessment, checks, and handoff. Use the [v5 architecture](ARCHITECTURE.md) to identify the implementation owner, allowed dependencies, and public contracts.
- Use the [gwaslab-dev skill](plugins/gwaslab-agent/skills/gwaslab-dev/SKILL.md) for the steps to change an operation, plot, pipeline, or accelerator.
- Record the checkout and existing changes before editing. Preserve work already in progress. Run the handbook checks for every area the change affects and report commands, results, and skips.
- Integrate code from another project only when its licence is compatible with GPL-3.0-only, or as a clean-room rewrite. Follow [Integrate third-party code](docs/dev/third-party-code.md).
- For a calculation change, show an independent expected result at the appropriate tolerance and verify the affected public entry point. Get maintainer confirmation of changes to existing public scientific results before updating the affected golden outputs or calculation documentation.
