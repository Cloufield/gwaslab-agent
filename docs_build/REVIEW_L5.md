# L5 检查记录（2026-11-26）

逐层检查（计划已删除，见 [REVIEW_OPEN.md](REVIEW_OPEN.md)）的 L5：`gwaslab_agent/__init__.py`、`gwaslab_agent_cli/`、`_gwaslab_agent_catalog/`、manifest 与生成文件、技能包，要证明对外入口（Python 名字空间、CLI JSON 契约、dev 工具、给代理的技能）与代码一致。
四个只读审阅（CLI 运行时与 JSON 契约、dev 工具与 manifest、启动与公共 API、技能与生成文档）。修复分给三个代理按文件分头做（CLI 运行时；dev 工具、registry 与技能；启动、导入与 ARCHITECTURE 其余段落），共用文件（ARCHITECTURE §4.1/§4.5 余下句子、`docs/get-started/agents/reference.md`、`viz/prepare/variants.py` 提示、`ops/filter.py`、`extension/ldsc/ldsc_irwls.py`、基线、生成文件）自己改。每条标明处理：

- **已修**：本层修掉，附测试。
- **维护者决定**：会改变已有行为或机器契约，已问维护者。
- **待办**：留到之后。

## 维护者决定（2026-11-26）

| 问题 | 决定 |
|---|---|
| 结果 JSON 可含 `NaN`/`Infinity`（如 `h2-se-to-p --h2-se 0`），严格 JSON 解析器读不了；数组值 `.item()` 崩溃 | 非有限数、pd.NA/NaT 写成 `null`，`allow_nan=False` 输出；数组用 `tolist()` |
| Ctrl-C 打出 Python traceback，stdout 无 JSON | 一行 JSON 错误 `{"type": "Interrupted"}`，退出码 130；op 内 `sys.exit(n≠0)` 也是 JSON 错误（退出码 1）。文档写明 `gwaslab`、`--help` 只在 stderr 打印帮助 |
| 重复的列表参数（`--cols P --cols MAF`）只留最后一次 | 累加（`action="extend"`） |
| `dev manifest --check` 漂移退出码 5（OpError），`dev docs`/`skill-ref` 是 2；manifest 规则问题只当警告 | 漂移一律退出码 2；规则问题让 `dev check` 失败 |
| `plot_forest(meta=...)` 布尔参数被当作元数据字典从 manifest 中丢掉，CLI 无法关闭 | 以 `--meta/--no-meta` 暴露；`meta` 只在非布尔/数值/字符串类型时才算实现参数 |
| `--out` 写不进（父路径是文件、只读目录）时 op 先跑完再报 OSError，退出码 1 | 运行前检查，UsageError（退出码 2）；写出时的 OSError 也是 UsageError |
| `get_novel`（无 `known_path` 时查 GWAS Catalog）、`liftover`（未缓存的 chain）、`plot_region`（基因轨下载）会联网，但 `requires` 没有声明 | 新增 `network:optional`，manifest、`describe`、指南卡片、pipelines.md 都显示 |
| ARCHITECTURE 写了 `gl.run`、`gl.version`，代码没有 | 不导出，改文档：pipeline 用 `gwaslab-agent run` 或 `gwaslab_agent.pipeline.runner.run` |
| ARCHITECTURE 承诺 stderr 非 TTY 时输出 JSON 进度行，代码没有 | 不实现，删去承诺：日志总是纯文本，机器可读的是 stdout 的结果 JSON |

## CLI 运行时（`gwaslab_agent_cli/`、`pipeline/outputs.py`、`pipeline/runner.py`）

- 已修（维护者决定）：严格 JSON、Ctrl-C、`SystemExit`、列表参数累加、`--out` 检查，见上表。测试用 `json.loads(parse_constant=…)` 严格解析；`h2-obs-to-liab --se-obs inf` 的 h2 与 scipy 写出的闭式公式比对。
- 已修：`--in` 是损坏的 GSF、目录或不可读文件时退出码 1 → InputError（3），CLI 与 pipeline runner 一致。
- 已修：`--log` 在 op 失败时不写；现在 try/finally 写出，目录不存在时运行前报 UsageError。测试核对 `--log` 内容与 stderr 相同、`--quiet` 加 `--log`。
- 已修：`gwaslab-agent dev <cmd>` 的参数手写解析，未知参数（`--chek`）被忽略、`--root` 缺值崩溃；改用 argparse，都是 UsageError。没有 `docs/` 的根目录拒绝写生成文件。USAGE 列出 `--check`、`--write-baseline`、`--root`、`dev check/structure/audit`。`version extra`、`describe X --quiet` → UsageError。
- 已修：`gwaslab-agent version` 在没有发行元数据时失败；改为回退到 manifest 的 `gwaslab_version`。版本测试原来是循环比较，现在比 CLI、`gl.__version__`、manifest、pyproject 四处。
- 已修：`list formats` 导入整个 gwaslab（违背 §7.2）；改由 `_gwaslab_agent_catalog` 直接读 `data/formatbook.json`，加入导入预算测试，结果与 formatbook 键比对。
- 已修：`gwaslab-agent run` 失败时结果没有已完成步骤；现在带 `pipeline`、`steps`、`failed_step`（§4.5 原有承诺）。`--out-dir out/` 不再产生 `out//x`。
- 已修：`io history --as-pipeline` 结果不报告写出的文件、没有可重放步骤时写出空 pipeline（`run` 会拒绝）；现在报告 `outputs.as_pipeline`，无可重放步骤时 UsageError 且不写文件。
- 已修：表输出 op 的 `summary.rows_out` 是输入行数，改为输出表行数；`--threads` 的 metavar 为 `N`；`<group> --help` 标出别名。
- 已补测试：退出码 5（OpError）经 CLI；退出码 4 是真实的 DependencyError（`PATH` 为空目录时缺 bcftools）；缺输入只打印一行；错误类型。
- 偏离：缺父目录的 `--out` 不算错误，因为写出器会建目录、已有链式调用依赖这一点；`--log`、`--as-pipeline` 要求父目录存在。

## dev 工具、registry 与 manifest

- 已修（维护者决定）：漂移退出码、manifest 规则问题、`--meta`、`network:optional`，见上表。
- 已修：`--root` 对 manifest、structure 不起作用（读的是已安装的包）；现在按给定根目录读写，`dev structure` 量 `root/src`。测试在临时副本里制造漂移，`--check --root` 退出码 2（manifest、docs、skill-ref 各一个）。
- 已修：`structure --write-baseline` 会把增长写进基线，违反“基线只缩小”；现在有新增或增长时拒绝（退出码 2），只有过期条目时才提示 write-baseline。
- 已修：测试目录（test catalog）格式错误时 `dev check` 抛未处理的 ValueError；现在 “stopped at docs”，带文件与行号。
- 已修：`check_needs` 的提示命令由 op id 拼出（`gwaslab-agent ops get-ess`，旧别名），改用 manifest 的 `command`。`plot mqq` 缺 P/MLOG10P 时提示 `fill-data --cols MLOG10P`（需要 P）；改为 `--cols P`（`fill_data` 可从 Z 或 CHISQ 求 P，已读代码核对）。
- 已补测试：签名中除 `log`/`self`/sumstats 外的每个参数都在 manifest 里。
- 已修：`test_generated_files_in_sync[manifest|skill-ref]` 不到 1 秒，移出 slow_tests.txt。

## 启动与公共 API

- 已修：`import gwaslab_agent` 超出 0.5 秒预算（0.59–0.73 秒），因为模块顶层导入 `analysis.r.susie`、`qc.fill`、`viz.report`、`analysis.phenotype_pca`、`pyarrow.dataset`、`analysis.pipcs`。都改为用到时导入；`gl.run_susie_rss`、`gl.rank_based_int` 通过模块 `__getattr__` 懒加载，签名与文档不变。安静时约 0.26 秒（pandas 约 0.22 秒）。
- 已补测试（总是运行，不受 `GWASLAB_AGENT_PERF` 控制）：`import gwaslab_agent` 后没有 `gwaslab_agent.analysis*`、`gwaslab_agent.viz*` 模块；`__all__` 每个名字都能取到并在 `dir(gl)` 里。
- 已修：`gl.pd`、`gl.Any` 泄漏到名字空间，去掉。
- 已修（文档）：ARCHITECTURE §2 L5 行、公共 API 段（列出真实的 `__all__`）、§4.6 例子（`runner.run`，已在 test/raw 上运行通过）、§5.4、§7.2/§7.4（`list refs` 才导入 gwaslab）、原则 7（120 行允许、121 行失败）、§4.1/§4.5 的 `network:optional`、`describe` 不输出样式键（改为 `gwaslab-agent list styles` 与 `style_schema.yaml`）。README 的 `gl.read_plink` → `gl.io.open_genotypes`，`fmt=` → `format=`（原写法会 TypeError）。

## 技能与生成文档

- 已修：`check_skills` 不检查 `gwaslab-agent list|dev` 子命令、不要求每个 `references/tasks/*.md` 从 SKILL.md 可达；现在都检查。SKILL.md 任务表补上 smr、prs、genomic-sem 和任务索引；站点页 `docs/get-started/agents/reference.md` 补对应链接。
- 已修：工作流片段用旧别名（`harmonize infer-build` 之外的写法、`plot plot-mqq`），改为 `describe` 给出的命令。docs-architecture.md 的生成路线、gwaslab-dev SKILL.md 的 `hint_op`/`hint_command` 与 `dev check`、`dev structure --check`，handbook 写明基线只缩小。
- 已修（顺带）：`filter-value` 引用不存在的列时，polars 报 “valid columns: [SNPID]”（只传了被引用的列），改为 InputError 并列出全部列，附测试。`extension/ldsc/ldsc_irwls.py` 的调试 `print` 并入异常信息。

## 检查

- 全部离线测试（`python -m pytest test -n 8 -q -p no:cacheprovider -W ignore -m 'not network and not manual_io'`）：5601 passed，110 skipped，0 failed。
- 慢测试（`-m 'slow and not network'`）：228 passed。最后两处小改（`ops/filter.py`、`ldsc_irwls.py`）之后重跑 `test/ops test/extension test/contract`：1490 passed，21 skipped。
- `gwaslab-agent dev manifest`、`dev docs`、`dev skill-ref` 重新生成；`gwaslab-agent dev check`：manifest、docs、skill-ref、skills 全部通过。
- `gwaslab-agent dev structure --check`：ok（重复 0、死代码 0）。
- `lint-imports`：8 kept，0 broken。
- `python test/contract/test_module_map.py --write`：已更新基线。
- 导入预算（`GWASLAB_AGENT_PERF=1 pytest test/contract/test_budgets.py`，机器空闲时连跑 3 次）：每次 12 passed。
- 未跑：zensical build、网络测试、end-to-end 完整模式。AUDIT.md 的 L5 行未逐项填写。
