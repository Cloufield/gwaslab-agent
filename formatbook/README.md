# Formatbook sources

`formatbook/` holds the column mappings of the summary statistics formats that `load(fmt=...)`,
format detection and `to_format()` use. Each format is one file, `formats/<name>.json`.
`gwaslab-agent dev formatbook` checks the files and builds the bundled
`src/gwaslab_agent/data/formatbook.json`, which ships with each release. GWASLab never downloads
or rewrites the bundled book at run time. To use other mappings, point
`options.paths["formatbook"]` at your own book.

| Path | Holds |
| --- | --- |
| `formats/<name>.json` | One format: `meta_data`, `format_dict` (raw header → GWASLab header) and optional `format_dict_2`, `header_description`, `companion_meta` |
| `index.json` | The order of the formats in the built book; format detection follows it |
| `keys/auto_assumption_keys.json` | Raw headers whose meaning differs between the `auto*` presets |
| `docs/design.md` | The fields of a format file and the conventions for each |
| `docs/auto.md` | How the `auto*` presets are named and kept aligned |

## Change a format

1. Edit or add `formats/<name>.json`. Add a new format to `index.json`.
2. Run `gwaslab-agent dev formatbook` from the repository root. It runs the checks below, merges
   the shared aliases of `formats/auto_raw.json` into the other `auto*` presets, and rebuilds
   the bundled book.
3. Run `gwaslab-agent dev docs`: the reserved-columns reference lists example formats for each
   column. Then run `gwaslab-agent dev check` and the loading tests
   (`python -m pytest test/io -q`).

The checks:

- every format except the `auto*` presets and `template` maps only to GWASLab headers
  (the header packs and their passthrough columns), uses known `meta_data` fields, and lists
  only mapped columns in `format_col_order`;
- each `auto*` preset maps REF/ALT, A0–A2 and the frequency columns as its name states;
- no file repeats a key, and `index.json` lists every file once.

`gwaslab-agent dev check` fails when the bundled book differs from what these files build.

## Origin

These files were imported on 2026-12-05 from the
[FormatBook repository](https://github.com/Cloufield/FormatBook) (branch `v5`, commit
`4d650b6a2c`). The bundled book was newer than that branch, so the format files were split from the
bundled book. FormatBook's `formats/`, `keys/` and `docs/` became these folders. Its
`create_formatbook.py`, `check_format_jsons.py`, `check_auto_assumption_dict.py` and
`sync_auto_from_raw.py` became `gwaslab-agent dev formatbook`.

Two entries of that branch were not taken:

- `pheweb` maps `ac` to `N`. In PheWeb, `ac` is an allele count, not the number of samples
  (`num_samples`), so reading it as `N` would give a wrong sample size. `ac` stays unmapped.
- `pheweb` gives `format_separator` as "tab, space, or comma". The bundled entry keeps the tab
  separator and the note to pass `sep` for other delimiters.

The `position` alias, first added to `auto` only, is in `auto_raw.json`, so every `auto*` preset
reads a `position` column as POS.
