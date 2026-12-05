# How agents maintain the repository

See what starts agent work on GWASLab, which workflow each task follows, and how a new format,
analysis or plot joins the codebase. [Maintain GWASLab](maintain-gwaslab.md) lists the checks for
each area of the code.

## From trigger to deploy

<ol class="gl-diagram-flow" aria-label="Agent maintenance workflow" role="list">
  <li class="gl-diagram-card gl-diagram-group">
    <strong class="gl-diagram-title"><a href="#triggers">Triggers</a></strong>
    <ul class="gl-diagram-grid" role="list">
      <li class="gl-diagram-card gl-diagram-input">
        <strong class="gl-diagram-title">Maintainer request</strong>
        <span class="gl-diagram-meta">Chat; <code>AGENTS.md</code> loads</span>
      </li>
      <li class="gl-diagram-card" data-tone="info">
        <strong class="gl-diagram-title">Push or pull request</strong>
        <span class="gl-diagram-meta">Actions: Tests, Documentation</span>
      </li>
      <li class="gl-diagram-card" data-tone="info">
        <strong class="gl-diagram-title">Nightly schedule</strong>
        <span class="gl-diagram-meta">cron 03:17 UTC</span>
      </li>
      <li class="gl-diagram-card" data-tone="info">
        <strong class="gl-diagram-title">CI failure on a PR</strong>
        <span class="gl-diagram-meta">Auto-fix wakes the agent</span>
      </li>
      <li class="gl-diagram-card gl-diagram-input">
        <strong class="gl-diagram-title">Random-test harness</strong>
        <span class="gl-diagram-meta">Started by hand</span>
      </li>
      <li class="gl-diagram-card gl-diagram-input">
        <strong class="gl-diagram-title">Issue or user report</strong>
        <span class="gl-diagram-meta">GitHub issues, triaged</span>
      </li>
    </ul>
  </li>
  <li class="gl-diagram-card">
    <strong class="gl-diagram-title">Set up the branch</strong>
    <span class="gl-diagram-meta">Record the checkout, branch or worktree</span>
  </li>
  <li class="gl-diagram-card gl-diagram-group">
    <strong class="gl-diagram-title"><a href="#workflows">Pick a workflow</a></strong>
    <ul class="gl-diagram-grid" role="list">
      <li class="gl-diagram-card">
        <strong class="gl-diagram-title">Explore a format</strong>
        <span class="gl-diagram-meta">Add JSON, load a sample</span>
      </li>
      <li class="gl-diagram-card">
        <strong class="gl-diagram-title">Verify an analysis</strong>
        <span class="gl-diagram-meta">Independent result</span>
      </li>
      <li class="gl-diagram-card">
        <strong class="gl-diagram-title">Audit an operation</strong>
        <span class="gl-diagram-meta"><code>dev audit</code>, sample run</span>
      </li>
      <li class="gl-diagram-card">
        <strong class="gl-diagram-title">Fix a bug or CI</strong>
        <span class="gl-diagram-meta">Reproduce, add a test</span>
      </li>
      <li class="gl-diagram-card">
        <strong class="gl-diagram-title">Random-test studies</strong>
        <span class="gl-diagram-meta">Catalog studies, triage</span>
      </li>
      <li class="gl-diagram-card">
        <strong class="gl-diagram-title">Write docs</strong>
        <span class="gl-diagram-meta">Guides, method pages</span>
      </li>
    </ul>
  </li>
  <li class="gl-diagram-card">
    <strong class="gl-diagram-title">Regenerate and check</strong>
    <span class="gl-diagram-meta"><code>dev check</code>, tests, lint</span>
  </li>
  <li class="gl-diagram-card">
    <strong class="gl-diagram-title">Maintainer review</strong>
    <span class="gl-diagram-meta"><span class="gl-diagram-label" data-tone="warning">Only if results change</span></span>
  </li>
  <li class="gl-diagram-card">
    <strong class="gl-diagram-title">Merge and push</strong>
    <span class="gl-diagram-meta">Pull request, or a merge into <code>main</code></span>
  </li>
  <li class="gl-diagram-card" data-tone="info">
    <strong class="gl-diagram-title">CI and docs deploy</strong>
    <span class="gl-diagram-meta"><code>wheel</code>, <code>fast</code>, GitHub Pages</span>
  </li>
</ol>
<div class="gl-diagram-legend">
  <span><i class="gl-diagram-swatch" data-tone="info" aria-hidden="true"></i>Starts automatically</span>
  <span><i class="gl-diagram-swatch gl-diagram-input" aria-hidden="true"></i>Started by a person</span>
  <span>↻ CI failures and nightly findings return as triggers</span>
</div>

## Triggers

| Trigger | How it starts | What the agent does |
| --- | --- | --- |
| Maintainer request | A person asks in chat. The agent loads `AGENTS.md`, which points to the [maintenance handbook](maintain-gwaslab.md) and the gwaslab-dev skill. | Any workflow below |
| Push or pull request | GitHub Actions runs Tests (`wheel`, `fast`) and Documentation (build; deploy on `main`). A newer push cancels the Tests run still in progress on the same branch. | Reads the latest run's result |
| Nightly schedule | A cron job at 03:17 UTC runs the full tier: network tests, performance budgets and mutation testing. | Fixes the failures a person passes on |
| CI failure on a PR | With Auto-fix on, the Claude desktop app wakes the agent on a CI failure, a merge conflict or a review comment. | Fix a bug or CI |
| Random-test harness | A person starts it; it then runs unattended over catalog studies. Its script is kept outside the repository. | Random-test studies |
| Issue or user report | A person triages the GitHub issue and hands it to an agent. | Fix a bug, explore a format |

Three triggers still depend on a person: a nightly failure notifies no one, the random-test
harness is not in the repository, and issues are not picked up automatically.

## Workflows

| Workflow | Start from | Evidence to hand off |
| --- | --- | --- |
| Explore a format | A sample file and its documentation | The format loads and maps every column; a test loads the sample |
| Verify an analysis | The method and an independent implementation | Matching results at a stated tolerance; see [Verify a calculation](maintain-gwaslab.md#verify-a-calculation) |
| Audit an operation | `gwaslab-agent dev audit OP_ID` | The contract, wrapper, tests and a sample run; see [Audit an operation](audit-an-operation.md) |
| Fix a bug or CI | The failing command or CI job | A test that fails before the fix and passes after it |
| Random-test studies | The harness report | Each finding triaged as a bug, a format gap or expected behavior |
| Write docs | A guide or method topic | A clean `zensical build` and the rendered page; see [Build and check the docs](docs-architecture.md) |

A change to a result that an existing public op returns stops at maintainer review. The agent shows
the old and new behavior with independent evidence and updates golden outputs and method pages only
after the maintainer confirms.

## Add a new format, analysis or plot

Each kind of addition has its own path. All three end in the same regeneration and checks before
they join the main flow at review.

<div class="gl-diagram-routes" role="list" aria-label="How new things are integrated">
  <div class="gl-diagram-route" role="listitem">
    <div class="gl-diagram-card">
      <span class="gl-diagram-label">Format</span>
      <strong class="gl-diagram-title">Add the format JSON</strong>
      <span class="gl-diagram-meta"><code>formatbook/formats/</code> and <code>index.json</code></span>
    </div>
    <div class="gl-diagram-card">
      <strong class="gl-diagram-title"><code>dev formatbook</code></strong>
      <span class="gl-diagram-meta">Checks headers, syncs auto presets</span>
    </div>
    <div class="gl-diagram-card">
      <strong class="gl-diagram-title">Load a real sample</strong>
      <span class="gl-diagram-meta">The sample loads; a test covers it</span>
    </div>
  </div>
  <div class="gl-diagram-route" role="listitem">
    <div class="gl-diagram-card">
      <span class="gl-diagram-label">Analysis</span>
      <strong class="gl-diagram-title">Write a pure function</strong>
      <span class="gl-diagram-meta"><code>algorithm/</code> or its owning layer</span>
    </div>
    <div class="gl-diagram-card">
      <strong class="gl-diagram-title">Expose it with <code>@op</code></strong>
      <span class="gl-diagram-meta">A mixin or an <code>api/</code> wrapper</span>
    </div>
    <div class="gl-diagram-card">
      <strong class="gl-diagram-title">Verify and document</strong>
      <span class="gl-diagram-meta">Independent result, method page</span>
    </div>
  </div>
  <div class="gl-diagram-route" role="listitem">
    <div class="gl-diagram-card">
      <span class="gl-diagram-label">Plot</span>
      <strong class="gl-diagram-title">Prepare the data</strong>
      <span class="gl-diagram-meta"><code>viz/prepare/</code>, no matplotlib</span>
    </div>
    <div class="gl-diagram-card">
      <strong class="gl-diagram-title">Layers and styles</strong>
      <span class="gl-diagram-meta"><code>viz/layers/</code>, <code>style_schema.yaml</code></span>
    </div>
    <div class="gl-diagram-card">
      <strong class="gl-diagram-title">Plot and its op</strong>
      <span class="gl-diagram-meta">An image snapshot test</span>
    </div>
  </div>
</div>

<ol class="gl-diagram-flow" aria-label="After the addition" role="list">
  <li class="gl-diagram-card">
    <strong class="gl-diagram-title">Regenerate and check</strong>
    <span class="gl-diagram-meta"><code>dev manifest</code>, <code>dev docs</code>, <code>dev skill-ref</code>, <code>dev check</code></span>
  </li>
  <li class="gl-diagram-card" data-tone="info">
    <strong class="gl-diagram-title">Join the main flow</strong>
    <span class="gl-diagram-meta">Review, merge, CI</span>
  </li>
</ol>

| Addition | Rule |
| --- | --- |
| Format | Edit the source in `formatbook/formats/<name>.json`, never the bundled `formatbook.json`. A new alias shared by every auto preset goes in `auto_raw.json`. |
| Analysis | Numeric logic stays free of `Sumstats`. The `@op` wrapper only delegates and records the step, and its NumPy docstring feeds the manifest and the reference pages. |
| Plot | Every style key is declared in `style_schema.yaml` with a default in `gwaslab.yaml`. Data preparation must run without matplotlib. |

The gwaslab-dev skill gives the full steps for each kind, and for pipelines and polars
acceleration. Generated files are committed with the change that causes them; when a merge
conflicts in them, run the generators again instead of editing the output.
