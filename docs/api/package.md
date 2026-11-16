# Package functions

Top-level symbols re-exported by `import gwaslab as gl` (excluding Sumstats classes and plotting helpers).

| Category | Examples | API page |
|----------|----------|----------|
| Plotting | `gl.plot_forest`, `gl.plot_power` | [Plotting](plotting.md) |
| Sumstats object | `gl.Sumstats(...)` | [Sumstats overview](sumstats/index.md) |
| Multi-study object | `gl.SumstatsMulti([s1, s2])`, `gl.load_multi(paths)` | [Meta-analysis](../MetaAnalysis.md) |
| Reference data | `gl.download_ref`, `gl.get_path` | [Reference & utilities](reference.md) |
| I/O | `gl.read_ldsc`, `gl.load_pickle`, `gl.load_multi` | [I/O helpers](io.md) |

Other `gl.*` helpers remain documented via `help()` and the narrative guides ([Download](../Download.md), [Format](../Format.md)).
