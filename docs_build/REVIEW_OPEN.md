# 逐层检查（L0 → L5）留下的问题

逐层检查于 2026-11-26 完成（L0–L5，最后一次提交 `e936ce89`），检查计划已删除。各层做了什么、跑了哪些检查，见 [REVIEW_BASELINE.md](REVIEW_BASELINE.md) 和 [REVIEW_L0.md](REVIEW_L0.md)–[REVIEW_L5.md](REVIEW_L5.md)。

这里只列还没处理的问题，按层分组。2026-11-26 整理时逐条核对过：已修好的不再列出（L1 的 GSF `nrows`；L0 转来的 `betap_to_se` 在 P=0 时、`get_lead(wc_correction=True)` 遇到 SE 为 NaN 时）。标 **会改结果** 的，要先请维护者确认。

## 2026-11-26 第二轮已修

维护者选定后修掉（测试与说明见提交信息）：读取器找不到文件、空 `.bim` 统一为 InputError；`@` 只在文件名中算染色体占位符（io 与 analysis 各模块）；BED/BEDPE 认 `.bgz`、`.zst`；GWAS Catalog 下载的 MD5 不符、无 URL 为 InputError，服务器故障为 NetworkError（退出码 4），`test_gwascatalog.py` 改为 network 标记；`fill_data(overwrite=True)` 填 EAF 时推不出的行保留原值（会改结果，维护者已确认）；gwaslab 格式补上 HWE_P 等 75 个保留列（Q 除外）；`open_panel` 支持 X/chrX；未拆分的多等位记录模拟时每个 ALT 一行；`legend.hide` 给未知名字时警告；`read_ldsc`/`read_popcorn`/`read_greml`/`read_prs`/`read_pipcs` 归入 `io` 组，参数 `filelist` 改为 `path`，旧命令留作别名；liftover 记录所用 chain，按名字选的参考和自动面板记录路径与 blake2b 指纹（`inputs`）。

## 每层都没做的

- [AUDIT.md](AUDIT.md) 的 Contract、Steps、Maths、Edges、Params、Docs 六列没有逐项填写；问题记在各层的 REVIEW 文件里，没有记进 `LOG.md`。
- 没跑：zensical build、网络测试、end-to-end 完整模式（需要下载数据）。

## L1：`io/`、`reference/`

- 暂不做（维护者 2026-11-26 决定）：§5.3 规定 `log` 只能用关键字传、且没有默认值。不符合的有：`read_bed`、`read_bedpe`、bigWig/bigBed 读写、FASTA 加载、`gtf_to_*`、tracks、regional、`io.table.write_table`、`vcf.check_*`。
- metal、fastgwa、bolt_lmm 写出再读回会丢 N；`io.write_sumstats` 拆分导出时返回的是带 `@` 的模式路径；文本格式里 23 号染色体读回为字符串 "X"（basic_check 前的设计）。
- 重组率压缩包解压后，登记的文件夹 `recombination_hg19/` 不存在（包是平铺的），`update_config` 会把这条登记清掉；读取不受影响。
- `reference/download.check_and_download` 失败时抛裸 `RuntimeError`，`download_ref` 在 MD5 不符时返回 `None`。
- `io.read_ld` 找不到文件时先报缺变异元数据，信息里没有路径。
- `hapmap3.py` 把非 `"19"` 的 build 都当 hg38；调用方已先校验，目前不会出错。

## L2：`qc/`、`harmonize/`、`ops/`

- 模拟时面板没有 INFO/AF 的变异，EAF 取 0.5，而不是由基因型算（会改结果）。
- `algorithm/finemapping/winners_curse._selection_threshold` 可改用 `chi2.isf(sig_level)`，以支持 sig_level < 1e-16；现在由 InputError 挡住。

## L3：`analysis/`、`extension/`、`viz/`

- `run_hyprcoloc`（`analysis/r/hyprcoloc.py`）没有测试。
- `prs.py` 的线型、compare_effect 的分类 marker、forest 的 marker 和粗体仍是字面量（低优先级）。
- `sankey.separator_*`、`scatter.dense_alpha` 还没有属性测试。

## L4：`sumstats/`、`phenotype/`、`api/`、`pipeline/`

- replay 不比较记录的输入指纹（`as_pipeline` 的 YAML 没有存指纹的字段，要改 pipeline 规格）。
- `SumstatsMulti` 没有 `history()`，多研究会话无法 replay。
- `SumstatsObject.md` 的代码块没有单独的文档测试（审阅时全部能跑）。

## L5：`gwaslab_agent/__init__.py`、`gwaslab_agent_cli/`、技能包

- 没有新的待办。
- `pipeline.runner.run(..., verbose=False)` 仍会把 `#WARNING!` 行打到 stdout。这符合 §5.4（警告总是显示），但从 Python 调用时可能不是想要的。
