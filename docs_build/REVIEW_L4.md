# L4 检查记录（2026-11-26）

逐层检查（计划已删除，见 [REVIEW_OPEN.md](REVIEW_OPEN.md)）的 L4：`sumstats/`、`phenotype/`、`api/`、`pipeline/`，要证明工作流稳定。
四个只读审阅（Sumstats/SumstatsMulti 对象、Python API 与 CLI 对照、pipeline 与 replay、phenotype 与教程），加上 L0、L1 转来的各项。修复分给四个代理按文件分头做，共用文件（`ARCHITECTURE.md` 其余段落、`docs/CLI.md` 两处、`DataValidationChecklist.md`、`io/sumstats/load.py` 日志、`mixins/io.py` 文档、`viz/plots/power.py`、基线、生成文件、pipeline golden）自己改。每条标明处理：

- **已修**：本层修掉，附测试（期望值由公式或输入直接写出，不由被测代码算）。
- **维护者决定**：会改变已有行为或机器契约，已问维护者。
- **待办**：留到之后。

## 维护者决定（2026-11-26，全部按建议）

| 问题 | 决定 |
|---|---|
| SumstatsMulti 合并不同 build（如 hg19 与 hg38）或不同物种的研究，按 CHR/POS 错配，build 变成 99 | 已知 build 不同或物种不同抛 InputError（99 不参与比较） |
| CLI 和 pipeline 的 JSON 报告的输出路径是 `--out` 原样，`--out fixed.tsv` 实际写的是 `fixed.gsf` | 报告实际写出的文件 |
| replay 记录相对路径，换目录就失败；记录的 `out` 原样重放，写进当前目录 | 路径参数记成绝对路径；`as_pipeline` 把 `out` 改成 `${out_dir}/<文件名>` |
| `save(fmt="vcf", tabix=True)` 在 liftover 之后因未排序报 OSError（CLIWorkflowExamples 的流程也失败） | tabix 时先对副本按 CHR/POS 排序（bed 类再按 START），不改调用者的对象 |
| `filter_value_multi` → `to_gsf` → `load_multi` 之后 `merge()` 保留过滤（2 行），内存中则丢掉过滤（6 行） | 保持行为，写进 `merge()` docstring、SumstatsObject.md、multiple-studies.md，并有测试固定 |
| pipeline 中每个多研究步骤都从原始输入重建 SumstatsMulti，`filter_value_multi` 之后的 `run_meta_analysis` 用的是未过滤数据 | 同一 `on:` 集合的后续步骤沿用前一步的多研究结果（与单输入步骤原地修改一致）；checkpoint 一并保存，resume 可恢复 |
| `export_gwas` 把数字编码的分类协变量（site 1/2/10）原样写出，PLINK 当作连续变量，与 `residualize` 的分类模型不一致 | 写成 0/1 指示列 `<field>_<level>`，参照水平与 `residualize` 相同（排序后第一个）；与 patsy `C(site)` 的设计列一致 |

## sumstats/：对象

- 已修：`copy()` 的副本与原对象共用 `id` 和 offload 文件，`offload`/`reload` 会读回对方的数据。副本现在有自己的 `id` 和 `tmp_path`。
- 已修：从 GSF 读入（以及从多研究 GSF 重建）的对象不记录手动修改（`_tracking=False`），也没有 `mapper`/`chromosomes`，`liftover` 报 AttributeError。现在 `sumstats_from_frame` 统一建这些辅助对象并开启记录。
- 已修：`gl.load(..., species=X)` 读 GSF 时辅助对象仍按人类建；多研究 GSF 被 `gl.load` 当成单研究读入（列带 `_1` 后缀），现在抛 InputError 并提示 `io.load_multi`。
- 已修：`run_meta_analysis` 结果丢了物种（总是 homo sapiens）和历史；现在带物种，并在结果对象上记录这一步和日志（CLI 写出的 meta GSF 有历史）。`merge()` 后刷新多研究 meta（build、物种、traits 等）。
- 已修：`generate_qc_report(verbose=False)` 仍打印约 61 行，现在传给每一步；`test_report.py` 原来因缺数据文件总被跳过，改用 `test/raw`。
- 已修（L1 转来）：GSF 的 `nrows` 读完整个文件再截取，现在按 row group 读到够为止。
- 已修：每次 `load_gsf` 都记 "Path component detected… Creating path" 但并未建目录，删掉该日志。
- 已修：`read_ldsc`/`read_popcorn`/`read_greml` 的 `filelist` 可为空，输出只有表头的表；现在为空抛 UsageError。`read_bed`/`read_bedpe` 遵守 `verbose`。
- 已修（文档）：ARCHITECTURE §7.3 和反模式表说 `copy()` 是浅拷贝，实为深拷贝；§3 说 `is_harmonised`/`is_sorted` 由步骤记录算出，实为存储值（由 harmonize/qc 写，没有代码读）；`reload`、`offload`、`to_pickle`、`build`、`SumstatsMulti.__init__`、`Sumstats.__init__`、`check_id`（空操作）的 docstring；SumstatsObject.md 写明 `history()` 会追加一条 `io.history`、`SumstatsMulti.copy()` 共用各研究对象。
- 已补测试（L0 转来）：`Sumstats.get_ess(value=...)` 和计数为 0 的情况经包装层测试，期望值手算（3000、1000、0）；副本独立性、单研究 pickle 往返、多研究 GSF 往返的每研究 meta。

## api/ 与 CLI

- 核对无误：io load/save、qc、set-build、liftover、ops（get-ess、filter-*、hapmap3、lead、top、gc、power 等）、native clump、多研究 meta 与 lead、作图（字节相同的 PNG）、原始表输入、replay，两条路径结果完全一致；manifest 的参数名、类型、默认值与签名一致。
- 已修：全局 `--threads` 从未传给有 `threads` 参数的 op（17 个，如 basic_check、harmonize、clump）；`gwaslab-agent run --threads` 现在也填 pipeline 的 `threads` 参数（`--set` 优先）。
- 已修（错误类）：读不存在的文件 → InputError（原 FileNotFoundError，CLI 退出码 1 与 3 不一致）；未知格式 → UsageError（原 KeyError）；`save(fmt='nonsense')`、`remove_dup` 的非法 `mode`/`keep`、`get_density(window_kb<=0)`、`liftover` 未知目标 build（原来悄悄变成 99 再去下载 "19to99"）→ UsageError；`--dry-run` 缺输入与真实运行同为 InputError（退出码 3）。
- 已修：CLI 无法给默认非 None 的可选参数传 None（`remove_dup.keep_col` 等 6 个）——现在 `none`/`null` 表示 None；选项不区分大小写（`--mode z` → `Z`）。`api/reference.py` 三个函数和 `process_vcf_to_hfd5` 遵守 `verbose`。
- 已修：`plot_power_x` 在没有扫描量时（默认参数，或每个量只给一个值）报 `Categorical categories cannot be null`（`viz/plots/power.py`）。
- 已修：读入时 "Reading columns" 日志按集合顺序输出，每次运行不同；改为表头顺序。`save()` 文档说 `.gsf` "缺失时追加"，实为替换后缀，已改。
- 已修（文档）：CLI.md 的 `--style-overrides '{"ylim": ...}'` 改为 `axes.ylim`；写明 sumstats 输出的后缀替换与 `outputs.out`、`none`/`null` 与不区分大小写的选项、`--dry-run` 缺输入的错误；ARCHITECTURE 的 `save(out=...)` 例子改为前缀。
- 已补测试：`test_api_cli_parity.py` 原来只比 checksum，现在比列顺序、build、物种、步骤参数，并加表、值、无输入 op、作图、原始表输入、`--threads`；多研究 meta 的 CLI 结果与 `SumstatsMulti(...).run_meta_analysis()` 对照。
- 待办：`io.read_ldsc` 等在 CLI 下归在 `heritability` 组、参数名与 Python 路线不一致（命名问题，未改）。

## pipeline/ 与 replay

- 已修：手写 YAML 里不加引号的 `on:` 被 PyYAML 读成 True，多输入步骤永远报错；现在映射回 `on`。
- 已修（校验）：多输入 op 在多输入的 pipeline 里没有 `on` 时，运行到该步才失败，现在第一步之前拒绝；`version: one`、`params: [a]`、`inputs: [x]`、`op: [a]` 原来是 ValueError/AttributeError/TypeError，`checkpoint: "false"` 被当成 True，现在都是 UsageError；输入和 `io.save` 的格式也在开始前检查。`needs` 仍在读入后检查，文档措辞已放宽。
- 已修（replay）：numpy 标量、Series、ndarray、Index 原来记成 `'<Series>'` 之类的占位符却标记可重放；现在转成值，仍无法记录的标记为不可重放，`as_pipeline` 在此停止并说明原因。`run.json` 的 `params` 原来只有 `--set` 的值，现在是解析后的全部参数，并原子写入。
- 已修（测试）：golden 比较原来只比 STATUS 各值的计数，行间交换发现不了；现在逐行比较 STATUS。`qc-standard`、`qc-standard-keep` 两个 golden 重新生成，只多了 STATUS 列，其余值与原来完全相同（已逐列核对）。新增 liftover pipeline 的 golden（40 个位置与直接按 chain 文件换算的结果一致），更正 "liftover 需要参考文件" 的注释。replay 测试另比 build 和 meta；`.loc` 原地修改不会被记录（无法可靠记录），文档写明只有 `s[...] = …` 和给 `.data` 赋值会记录，测试固定这一行为。新增契约测试：STATUS 行间交换必须让 golden 失败。
- 已修：`infer_build` 推断不出（两种 build 匹配数相同，例如没有 HapMap3 变量）时把已知的 build（如 19）改成 99，STATUS 却仍是 19；GSF 重新读入时按 STATUS 恢复成 19，于是 Python 和 CLI 结果不同（加强后的 API/CLI 对照测试发现）。现在推断不出时保留原 build 并警告，与 docstring 的 "stays" 一致；测试另有单独一条。
- 待办：`SumstatsMulti` 没有 `history()`，多研究会话无法 replay；liftover、参考类 op 自动选取的 chain/参考文件未记录指纹；replay 不检查输入的 blake2b 和 gwaslab 版本。

## phenotype/ 与教程

- 核对无误：秩逆正态变换（含 14 个并列和缺失）、分性别变换、z 分数、残差化（与 statsmodels 差 ≤ 6e-15）、中位数中心化、病例/对照编码、样本对齐、计算页的例子。
- 已修（教程页面，代码正确、页面过时）：01-load 格式得分（41.839/17.322/15.936），删去顺序不定的列名行；02-qc 插入/缺失计数原来写反（经 `decode_status` 和等位基因长度核对：插入 313+2，缺失 695+1）、λ 日志措辞、messy 文件 STATUS 表与 "19 rows remain"；03-harmonize 改为 QC 之后 9,816 个无 rsID；multiple-studies 合并 13,479,295 行（全部研究共有 13,479,178，独立用 pandas 核对），示例脚本的断言同改。
- 已补测试：默认测试里比对 messy 文件的页面日志块和 STATUS 表（2.7 秒）；slow 里比对第 1、2 章页面输出；完整章节测试比对第 3 章和第 8 章 h2 表的每一位；MR 章节断言 IVW SE 0.0429、Egger 0.2952/0.1437/0.109。`GWASLAB_AGENT_TUTORIAL_DATA_DIR` 有 GTF 时完整章节测试不再需要网络标记。两个在负载下超时的测试放宽到 600 秒。
- 保留：LDSC 结果表的 `Catagories` 列名（代码注明是历史列名，改名会改变输出表）。
- 待办：`SumstatsObject.md` 的代码块没有单独的文档测试（审阅时全部能跑）。

## 检查

- 全部离线测试（`python -m pytest test -n 8 -q -p no:cacheprovider -W ignore -m 'not network and not manual_io'`）：5546 passed，109 skipped，0 failed。之前一次运行有 1 个失败（见下条 infer_build），修复后通过。
- L4 慢测试（`-m 'slow and not network and not manual_io'`，sumstats、api、pipeline、phenotype、cli、test_docs_guides）：88 passed；`test/contract -m slow`：14 passed。
- `gwaslab-agent dev manifest`、`dev docs`、`dev skill-ref`、`dev check`：ok。
- `gwaslab-agent dev structure --check`：ok；基线只缩小（`paths:_path` 182→178、`export:_to_format` 182→179、`pipeline.runner:run` 降到 120 行以下移出）。
- `lint-imports`：8 kept，0 broken。
- `test/contract/module_map_baseline.json`：去掉已有测试的 `api/reference.py`、`pipeline/spec.py`。
- 修复代理另跑：完整教程章节（离线、缓存 GTF）1 passed；`test/pipeline -m ""` 74 passed。
- 未跑：zensical build、网络测试、end-to-end 完整模式（需下载数据）。AUDIT.md 的 L4 行未逐项填写。
