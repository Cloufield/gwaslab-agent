---
name: gwaslab-dev
description: Develop GWASLab itself under its v5 architecture - adding or changing ops, plots, plot layers, style keys, pipelines, polars-accelerated functions, or moving code between layers. Use when editing files under src/gwaslab_agent or src/gwaslab_agent_cli, or when asked to fix, refactor or extend GWASLab.
---

# Developing GWASLab v5

`ARCHITECTURE.md` at the repository root defines the layer and ownership rules. Read the section
named in each step. Use the maintenance handbook to assess impact, choose checks, validate
scientific results, and prepare the handoff. [Maintain GWASLab](https://github.com/Cloufield/gwaslab-agent/blob/main/docs/dev/maintain-gwaslab.md)

## Before any change

1. Locate the code by layer (ARCHITECTURE.md §2, §3). The module path tells you what it may
   import; the function name tells you its module. One search by name should find it.
2. If the change crosses layers, the lower layer gets the logic and the higher layer only
   calls it. Data-model helpers (dtypes, STATUS, build codes, region parsing, column checks)
   live in `schema/`; pure maths in `algorithm/`.
3. Before adding an op, check §4.8: extend an existing op with a `Literal` choice or a
   parameter when one covers the concept.

## Add or change an op (§4.1, §5.3, §5.8)

1. Implement the logic as a plain L2/L3 function: first parameter `sumstats: pd.DataFrame`,
   everything else keyword-only, `log: Log` required, returns a new DataFrame or result,
   never mutates its input. No column-name parameters, no `**kwargs`, no call or mutable
   defaults, no `Sumstats` import.
2. Expose it in L4 with `@op(group=..., input=..., output=..., needs=[...], produces=[...],
   requires=[...])` on a mixin method (`sumstats/mixins/<group>.py`,
   `sumstats/multi_mixins/<group>.py`) or an `api/<group>.py` function. The body imports the
   implementation inside the body, calls it with `self.data`, assigns, returns. `@op`
   records the step; do not write meta by hand. An op that implements or calls a published
   method, tool or resource names it with `cite=("key", ...)`, keys of
   `gwaslab_agent/data/citations.yaml` (add the entry with its DOI checked against
   Crossref). A reference used only with some options goes in
   `cite_when={"key": "condition"}`, and the body calls `record_citation("key")` when the
   option is in effect. `@op` logs the references of the call, returns them in CLI and
   pipeline results and lists them in the manifest and generated docs; do not write
   citation log lines by hand.
3. Parameter names from the vocabulary (§5.8): `sig_level`, `window_kb`, `region`
   (`CHR:START-END`), `out`, `fmt`, `expr`, `build`, `seed`, `verbose`. Units in names.
4. Errors: raise `UsageError` / `InputError` / `DependencyError` / `OpError` from
   `common/errors.py`, with `hint_op=` / `hint_command=` when another op fixes the problem.
5. NumPy docstring with a unique summary line and every parameter: it is the CLI help, the
   `describe` output and the generated docs.
6. Regenerate with `gwaslab-agent dev formatbook` (format mappings only),
   `gwaslab-agent dev manifest`, `gwaslab-agent dev docs`, and `gwaslab-agent dev skill-ref` in that
   order, then run `gwaslab-agent dev check` (every generated file and the skill checks) and
   `gwaslab-agent dev structure --check`. Include the manifest diff with the change.
7. Run the remaining checks in the handbook's table: `ruff check src`, `lint-imports`, the
   affected tests, then the offline fast tier.

## Add or change a plot (§3 `viz/`)

1. Data shaping goes in `viz/prepare/` (no matplotlib), tested on values.
2. Drawing goes in `viz/layers/<layer>.py`: takes prepared data, an `Axes`, a resolved
   style section; draws one thing; returns nothing.
3. New appearance options are style keys: add them to `viz/themes/style_schema.yaml` with
   the default in `gwaslab.yaml` (the one theme; user theme files override sparsely). Use
   only the theme's GWASLab v4 colours (listed at the top of `gwaslab.yaml`). Follow the
   rules in ARCHITECTURE.md §3 "Visual style": shared palette, fonts, line widths, journal
   widths. No colour, font or size literals in `layers/`, `layout/`, `plots/`. Never add a
   `*_kwargs` parameter.
4. `viz/plots/<plot>.py` holds a plain L3 function composing prepare + layers + layout under
   `plt.rc_context`; it returns a `Figure` and writes `out` if given. The op is the L4
   method in `sumstats/mixins/viz.py` (or `multi_mixins/viz.py`, `api/viz.py`) with
   `needs`. Plots never fix or modify data.
5. Tests: values for prepare, artist properties for layers, one image snapshot per op.

## Add a built-in pipeline (§4.4)

`src/gwaslab_agent/data/pipelines/<name>.yaml`; typed `params`, `inputs` with `kind` and `fmt`,
steps use op names and op parameter names only; `${var}` substitution only. Add a test
running it on `test/raw` fixtures.

## Accelerate a function with polars (§7.1)

1. Benchmark first in `benchmarks/` on 1M and 10M rows, including `to_polars`/`to_pandas`.
   Proceed only at ≥ 2× end to end and peak memory ≤ 1.5× input.
2. Replace the pandas implementation inside the same function; keep the pandas signature.
   Convert only through `common/frames.py`. No `engine=` parameter, no second copy.
3. Add an output-equality test of the polars and pandas paths on the fixtures (§5.7
   "Accelerator parity").

## Never

- Re-export from a sub-package `__init__.py`, use relative imports, or import inside a
  function to dodge a cycle (the only function-level imports: L4 op bodies and optional
  extras, §5.1).
- Import `Sumstats` or `SumstatsMulti` below L4.
- Fix data inside a consumer (plots, analysis); declare `needs` and raise instead.
- Add defensive `.copy()` calls; copy-on-write is on (§7.3).
- Write temp files outside the per-run temp dir from `common/paths.py`.
- Catch with bare `except:`; return `(result, log)`; call `print` outside `gwaslab_agent_cli/result.py`.
- Add backward-compatibility aliases for old names.
