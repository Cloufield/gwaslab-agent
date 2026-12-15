# Build and check the docs

<span id="how-the-docs-are-built"></span>

Use the table to choose a build step for your change, then preview the site from the repository root.

## What to run after a change

| You changed | What to run | How to confirm it worked |
|---|---|---|
| An operation signature, docstring, or contract | [Rebuild the manifest, docs, and skill](#rebuild-generated-pages) | The updated parameter or requirement appears in the operation reference and its guide. |
| A task guide or example | [Regenerate the guide and run its examples](edit-a-guide.md#check-the-result) | The code tabs show the edited example. Guides marked `skill: true` also appear in the agent reference. |
| A format mapping in `formatbook/` | `gwaslab-agent dev formatbook`, then `gwaslab-agent dev docs` | `gwaslab-agent list formats` shows the format and the reserved-columns reference lists it. See the [formatbook sources](https://github.com/Cloufield/gwaslab-agent/blob/main/formatbook/README.md). |
| A calculation, package layout, or cataloged test | `gwaslab-agent dev docs` | The topic, architecture, or test index reflects the change. For observed test results, [record fresh evidence](documented-test-case.md#check-the-published-result). |
| A figure script or gallery entry | [Rebuild the gallery](#update-the-gallery) | Review the rendered figure and check that its gallery entry is current. |
| Navigation, a handwritten page, or a stylesheet | [Preview the site](#preview-the-site) | Follow the link from the sidebar and inspect the rendered page. |

## Preview the site

Install the checkout and documentation tools in your development environment.

```bash
python -m pip install -e '.[all,docs,dev]' zensical
zensical serve --dev-addr localhost:8811
```

Open `http://localhost:8811/` and follow the same navigation a reader would use. To produce the static site as CI does, run a clean build.

```bash
zensical build --clean
```

The rendered site starts at `site/index.html`. GitHub Pages publishes the clean build from the documentation workflow.

### Files for AI agents

After the build, the documentation workflow adds the files that help agents find and read the site:

```bash
python scripts/build_agent_files.py site
```

| File | Contents |
|---|---|
| `<page>.md` | The Markdown source of every page, with snippet includes expanded. Each page links to it from its head and from the **View as Markdown** button. |
| `llms.txt` | An index of the site for language models, following [llmstxt.org](https://llmstxt.org): the agent setup first, then every page in navigation order with its first sentence. |
| `llms-full.txt` | The agent setup, installation, tutorial and core-concept pages in one file. |
| `robots.txt` | Allows every crawler and names the sitemap. |
| JSON-LD in `index.html` | `SoftwareSourceCode` metadata: name, version, license, repository and PyPI. |

`llms.txt` follows the navigation in `mkdocs.yml`, so a new page appears there without other changes. To change a page's line in `llms.txt`, edit the first paragraph after its title, or add an entry to `DESCRIPTIONS` in the script.

## Rebuild generated pages

The docs and skill builders read the saved operation manifest. Run these commands in order after changing the operation definitions. After editing a format under `formatbook/`, run `gwaslab-agent dev formatbook` first.

```bash
gwaslab-agent dev manifest
gwaslab-agent dev docs
gwaslab-agent dev skill-ref
```

### Sources and outputs

<div class="gl-diagram-routes" role="list" aria-label="Documentation build paths">
  <div class="gl-diagram-route" role="listitem">
    <div class="gl-diagram-card gl-diagram-input"><span class="gl-diagram-meta">Source</span><strong class="gl-diagram-title">Format files under <code>formatbook/</code></strong></div>
    <div class="gl-diagram-card"><span class="gl-diagram-meta">Build step</span><strong class="gl-diagram-title"><code>dev formatbook</code></strong></div>
    <div class="gl-diagram-card"><span class="gl-diagram-meta">Output</span><strong class="gl-diagram-title">Bundled <code>formatbook.json</code></strong></div>
  </div>
  <div class="gl-diagram-route" role="listitem">
    <div class="gl-diagram-card gl-diagram-input"><span class="gl-diagram-meta">Source</span><strong class="gl-diagram-title">Operation definitions and topics</strong></div>
    <div class="gl-diagram-card"><span class="gl-diagram-meta">Build step</span><strong class="gl-diagram-title"><code>dev manifest</code></strong></div>
    <div class="gl-diagram-card"><span class="gl-diagram-meta">Output</span><strong class="gl-diagram-title">Operation manifest</strong></div>
  </div>
  <div class="gl-diagram-route" role="listitem">
    <div class="gl-diagram-card gl-diagram-input"><span class="gl-diagram-meta">Source</span><strong class="gl-diagram-title">Manifest, pipeline YAML, source tree, guides, method topics and tests</strong></div>
    <div class="gl-diagram-card"><span class="gl-diagram-meta">Build step</span><strong class="gl-diagram-title"><code>dev docs</code></strong></div>
    <div class="gl-diagram-card"><span class="gl-diagram-meta">Output</span><strong class="gl-diagram-title">Reference pages, guide blocks, methods and test catalog</strong></div>
  </div>
  <div class="gl-diagram-route" role="listitem">
    <div class="gl-diagram-card gl-diagram-input"><span class="gl-diagram-meta">Source</span><strong class="gl-diagram-title">Manifest, pipeline YAML, column definitions (<code>data/headers</code>) and guides marked for the skill</strong></div>
    <div class="gl-diagram-card"><span class="gl-diagram-meta">Build step</span><strong class="gl-diagram-title"><code>dev skill-ref</code></strong></div>
    <div class="gl-diagram-card"><span class="gl-diagram-meta">Output</span><strong class="gl-diagram-title">Agent operation, column, pipeline and task references</strong></div>
  </div>
</div>

### Checks

To check generated files without rewriting them, run the individual builder with `--check`, or check the formatbook, manifest, docs, skill reference, and handwritten skill instructions together.

```bash
gwaslab-agent dev docs --check
gwaslab-agent dev check
```

A stale-file error names the output and the command to rebuild it. The combined check stops at the first failed step.

### Update the gallery

After running the figure script you edited, regenerate the gallery page from `examples/7_visualization/gallery.yaml` and compare the figures with the versions in Git.

```bash
python examples/7_visualization/gallery.py page
python examples/7_visualization/gallery.py page --check
python examples/7_visualization/gallery.py review
```

Open `build/gallery-review/index.html` to inspect the comparison.

## Related tasks

- <span id="inside-a-task-guide"></span>For templates and generated blocks, see [Update the guide](edit-a-guide.md#update-the-guide).
- <span id="one-source-per-fact"></span>For parameters, examples, or formulas, see [Find the source](edit-a-guide.md#find-the-source).
- <span id="auditing-an-op"></span>To compare a contract with an implementation and sample run, see [Audit an operation](audit-an-operation.md).
