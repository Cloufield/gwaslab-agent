# 逐层检查计划（L0 → L5）

2026-11-25 定。从底层逐层向上检查：一层查完、问题修完，再查上一层，这样上层的问题不会是下层带上来的。
分层和每层要证明什么见 [ARCHITECTURE.md](../ARCHITECTURE.md) §2 和 §5.7。

## 每层都做的三方对照

| 对照 | 查什么 | 不一致时 |
|---|---|---|
| 代码 ↔ 文档 | docstring 的参数、默认值、返回值、抛出的错误是否和代码一致；指南写的步骤（删了哪些行、改了哪个 STATUS 位、记了什么日志）是否和代码实际做的一样；计算页的公式是否就是代码在算的；v4 迁移说明是否还对 | 先确认哪边是对的。代码错就修代码；文档错就改源头（docstring 或 `docs_build/`），再重新生成，不手改生成出来的文件 |
| 文档 ↔ 测试 | 文档里写的每一条行为，都要找到对应的测试：边界情况、Troubleshooting 里列的情况、"X 时报错"之类的说法。指南示例要真能跑（`scripts/run_docs_tests.py`、`test_docs_examples`），图片要和代码对应（`test_gallery`） | 没测到的补测试；测不了的，把文档写的范围收窄 |
| 测试 ↔ 代码 | 期望值必须独立得出，不能由被测代码自己算；断言要够强，不能只检查"没报错"或"列存在"；xfail 的原因是否还成立；有没有测试测的其实是另一个模块 | 弱断言改强，已修好的 xfail 取消标记，测错地方的测试挪走或在 `COVERAGE_TARGETS` 登记 |

结果记在 [AUDIT.md](AUDIT.md) 的 Contract、Steps、Maths、Edges、Params、Docs 六列里，问题记进 `LOG.md`。

## 第 0 步：基线

- 按层统计覆盖率（`scripts/coverage_by_layer.py`，CI 选择），和 L0–L2 的最低覆盖要求比。
- 检查各层依赖（`scripts/layer_violations.py`、`lint-imports`）。
- 列出全部 xfail，按层归类。
- 文档：跑 `scripts/run_docs_tests.py`、`gwaslab dev check`、gallery 测试，记下目前就失败的项目。
- 列出没有测试的 op、没写进任何指南的 op、没有计算页的 Tier A op。
- 结果写入 [REVIEW_BASELINE.md](REVIEW_BASELINE.md)。

## L0：`algorithm/`、`common/`、`schema/`

要证明：数值正确。

- 代码：每个公式有独立对照结果（scipy/statsmodels，或 R、METAL、LDSC、MR-MEGA 等参考工具存下的输出，写明版本），加 hypothesis 性质测试（翻转两次等于原值、P ↔ MLOG10P ↔ Z 来回换算、P = 1e-300 不下溢、回文规则换链对称）。schema 查保留列的 canonical dtype，STATUS 各位的编码、解码和 legacy 转换互为逆运算。common 查错误类、Log、registry 和文档一致。
- 文档：`docs/calculations/*.md`（源头 `docs_build/calculations/`）front matter 的 `methods` 指向的函数，其 docstring 公式和文献与实际计算对应；[STATISTICS_AUDIT.md](STATISTICS_AUDIT.md)；ARCHITECTURE.md 的保留列和 STATUS 表；`docs/StatusCode.md`。
- 测试：计算页上写的每个数值性质都有对应测试。
- 已知问题：`STATISTICS_AUDIT` 的 4 个 xfail（SE ≤ 0 时 Z 未置缺失；偶数长度时 P 和 χ² 两条路的 λ 不一致；MLOG10P 超出浮点范围被转回 P = 0；quantile 只改了 null 值）。
- 完成标准：每个公式在 docstring 里有 Notes 和 References，并有一个对照测试。

## L1：`io/`、`reference/`

要证明：每个分支都处理了边界情况。

- 代码：读写用 `_support/edge_cases.py` 的命名用例参数化（每列 NaN、空表、整列缺失、性染色体、indel、多等位、重复 ID）。格式适配器查分隔符、压缩、−log10(P) 格式、dtype，写出再读回结果不变。reference 在无网络下查下载登记表、缓存键、文件命名。
- 文档：`docs/guides/load-save/`、`GSF_Format.md`、`VCF.md`、`Reference.md`、`Download.md`、`docs/concepts/intermediate-files.md`。格式说明列出的列、分隔符、缺失值写法和代码一致。
- 测试：格式说明里每条规则有往返测试。
- 已知问题：`read_ldsc` / `parse_*ldsc_summary` 的 5 个 xfail，`download_registry` 的 2 个 xfail。

## L2：`qc/`、`harmonize/`、`ops/`

要证明：每一行的处理都说得清。这一层改数据最多，风险最大。

- 代码：polars 与 pandas 两条路径用 `assert_stats_close` 比对；dtype 约定（Float32 输入保持 Float32，只有 `check_sanity`、`basic_check` 统一成 canonical dtype）逐个 op 检查；出错时抛文档写明的错误类，输入不变，不留下半写的 STATUS、列或 provenance。
- 文档：`docs/guides/qc/`、`QCDecisionTree.md`、`HarmonizationDecisionTree.md`、`DataValidationChecklist.md`、`StatusCode.md`、`docs/guides/loci/`。决策树每个分支、checklist 每一项对应到代码和一行 dirty-row 用例。
- 测试：dirty-row 目录和不变量测试覆盖决策树每个分支。
- AUDIT.md：填 Tier A op 的 Contract、Steps、Edges、Params。

## L3：`extension/`、`analysis/`、`viz/`

- 代码：analysis 每个分析和参考工具（LDSC、GenomicSEM、MR、SuSiE、PRS 等）的输出对照；包装外部工具的（Tier C）查输入、等位基因方向、输出解析。extension 只查接口和与上游的差异。viz 查契约和步骤：prepare 结果正确、布局走面板核心、外观只由 style 键控制。
- 文档：`docs/guides/analysis/`、`docs/guides/plot/`、各分析的计算页、`Styles.md`、`PanelSystem.md`、`Gallery.md`、[V5_VIZ_GAPS.md](../V5_VIZ_GAPS.md) 里标"已修复"的条目。
- 测试：每个分析参数有测试；每个 style 键真的起作用；指南代码的输出和文档里的数字、图片一致（`gallery.py review` 看渲染变化）。

## L4：`sumstats/`、`phenotype/`、`api/`、`pipeline/`

要证明：工作流稳定。

- 代码：每个 op 通过 Python API 和 CLI 结果一致；内置 pipeline 在 `test/raw` 上和 golden 输出一致；provenance 的 `replay` 完全重现；Sumstats / SumstatsMulti 的原地修改与副本、build 和 species 同步、日志完整。
- 文档：`SumstatsObject.md`、`docs/tutorial/`、`CLIWorkflowExamples.md`、生成的 `docs/reference/`。教程从头到尾能跑通，结果和页面一致。
- 测试：教程类测试（`api/test_tutorial_v5.py` 等）涵盖页面上的每一步。

## L5：`gwaslab/__init__.py`、`gwaslab_cli/`、目录数据

- 代码：启动只读目录数据、不导入执行包；CLI 语法、机器可读输出、错误码。
- 文档：`CLI.md`、ARCHITECTURE.md §4 的机器契约、`plugins/gwaslab/skills/`。
- 测试：CLI 语法和错误码；技能说明里的命令照着能跑。
- `gwaslab dev check`、`dev structure --check` 通过。

## 每层的做法

- 先查后修，问题记进 `LOG.md`。
- 修计算问题要给出独立算出的期望值。会改变已有公开结果的修改，先请维护者确认，再更新 golden 输出和计算页。
- 每层结束时跑本层测试、`dev check` 和导入约束检查，提交一次，汇报跑了哪些命令、结果、跳过了什么。
- 环境：本机缺 `docstring_parser`（2 个 contract 测试导入失败），是否安装由维护者决定。
