# 第 0 步：基线（2026-11-26）

逐层检查第 0 步的结果（计划已删除，见 [REVIEW_OPEN.md](REVIEW_OPEN.md)）。分支 `viz-gaps-stage7`，提交 `341b67cc`；工作区只有两个重新编译的 `.so` 未提交（另有本基线带来的修改：`pyproject.toml`、`scripts/coverage_by_layer.py`）。

## 1. 覆盖率（CI 选择：`-m "not network and not manual_io"`）

`python scripts/coverage_by_layer.py --check -- -m "not network and not manual_io"`，环境的 `bin` 在 PATH 上。三层都高于最低要求（`test/coverage_floors.json`）。

| 层 | 覆盖率 | 最低要求 | 最弱的包 |
|---|---|---|---|
| L0 | 90.1% | 83 | common 85.7%（algorithm 93.3、schema 88.6） |
| L1 | 84.3% | 75 | io 82.0%（io/sumstats 87.7、reference 86.1） |
| L2 | 82.3% | 62 | ops 79.5%、harmonize 80.0%（qc 89.8） |
| L3 | 79.1% | — | extension 35.5%（vendored，只测接口）、analysis 74.4%（viz 93.1） |
| L4 | 81.8% | — | sumstats 78.1% |
| L5 | 71.5% | — | gwaslab_agent_cli 70.6% |

修正了 `scripts/coverage_by_layer.py` 的包归属：顶层 `io/*.py`（bgen、plink、prs、tracks 等）和 `phenotype/` 原来落在"other"，没有计入任何层；`io/sumstats/` 原来算作 L2，按 ARCHITECTURE.md §3 改为 L1。L2 的数字因此不含 io/sumstats。

## 2. 层依赖

- `lint-imports`：8 个契约全部保持。
- `scripts/layer_violations.py`：没有违反 §2 的直接导入；matplotlib 只在 `viz/` 里。

## 3. xfail（11 个，都是已知、未修的 bug）

| 层 | 测试 | 问题 |
|---|---|---|
| L0 | `algorithm/core/test_conversions.py::test_non_positive_se_gives_missing_z` | SE ≤ 0 时 Z 是有限值或无穷，没有置缺失；SE 校验归谁未定 |
| L0 | `algorithm/core/test_genomic_control.py::test_p_route_matches_chisq_route_for_even_lengths` | 偶数长度时 P 路线平均的是中间两个 P，不是中间两个 χ²（4.339 对 10.99） |
| L0 | `…::test_mlog10p_route_keeps_the_log_tail` | 超出浮点范围的 MLOG10P 被转回 P = 0，λ 变成无穷 |
| L0 | `…::test_quantile_applies_to_observed_and_null` | 非默认 quantile 只改了 null 值，观测统计量仍取中位数 |
| L1 | `io/formats/test_ldsc_results_parsing.py::TestReadLdscH2::test_constrained_intercept_keeps_h2` | 截距约束为 1 的日志没有 Ratio 行，IndexError 使整行（含 h2）变 NA |
| L1 | `…::TestReadLdscH2::test_liability_scale_log` | 只找 'Total Observed scale h2'，liability scale 的日志全为 NA |
| L1 | `…::TestReadPopcorn::test_sfile2_at_end_of_line` | `_SFILE_RE` 末尾写成 `[ /n]`（应为 `\n`），`--sfile2` 在行尾时文件被静默跳过 |
| L1 | `…::TestParseLdscSummary::test_constrained_intercept_keeps_h2` | 同上，`parse_ldsc_summary` 中整行变 NA |
| L1 | `…::TestParsePartitionedLdscSummary::test_categories_kept` | Categories 已解析，但输出的固定列表把它丢了 |
| L1 | `reference/test_download_registry.py::test_update_config_recovers_from_corrupt_file` | config.json 不是合法 JSON 时 `dicts` 未绑定（UnboundLocalError） |
| L1 | `…::test_url_to_local_file_name_dropbox_st_param` | 带 `?rlkey=..&st=..` 的新 Dropbox 链接匹配不上，抛 AttributeError |

## 4. 文档检查

- `gwaslab-agent dev check`：manifest、docs、skill-ref、skills 全部同步。
- `scripts/run_docs_tests.py`：22 通过、2 跳过。文档测试目录只选了 24 个用例，覆盖面窄。
- 决策树分支：90 个，全部关联到测试。
- Gallery 和文档图片测试（`test/viz/test_gallery.py`、`test_docs_examples.py`）：通过。
- docstring 契约：`docstring_parser` 原来没装，也没在 `pyproject.toml` 里声明，`test/contract/test_docstring_style.py`、`test_sumstats_doc_adapt.py` 无法导入。已装进 `gwaslab-v5` 环境，并加进 `dev` extra；两个文件 796 个用例全部通过。

## 5. op 对照（167 个 op：Tier A 61、B 82、C 24）

- AUDIT.md：每个 op 都挂在一个页面下；完整审过的只有 1 个。
- **没有测试调用入口的 op（5 个）**：`analysis.run_hyprcoloc`（需 R hyprcoloc）、`analysis.run_scdrs`（需 scdrs）、`io.read_pipcs`（只测了内部 `_read_pipcs`）、`ops.check_cs_overlap`、`ops.h2_se_to_p`。
- **Tier A 但没有计算页的 op（28 个）**：大多是 QC 和 harmonize 的规则类 op，它们的规格在决策树页，不需要计算页，L2 时对照决策树检查即可：
  - qc：`basic_check`、`fix_allele`、`fix_chr`、`fix_id`、`fix_pos`、`flip_snpid`、`normalize_allele`、`remove_dup`、`strip_snpid`
  - harmonize：`align_to_template`、`annotate_sumstats`、`assign_rsid`、`check_ref`、`harmonize`、`infer_strand`、`liftover`、`rsid_to_chrpos`
  - 其他：`multi.merge`、`ops.annotate_genes`、`ops.check_cis`、`ops.check_cs_overlap`、`ops.check_novel_set`、`ops.infer_build`、`phenotype.assemble`、`phenotype.qc`
  - 可能分错级：`phenotype.plot_ancestry_pcs`、`plot_covariates`、`plot_pcs` 是画图 op，按 AUDIT 的定义应为 Tier B。

## 6. 全量测试

环境的 `bin` 在 PATH 上时：4827 通过、116 跳过、11 xfail，没有失败。

bcftools、plink、plink2、tabix、bgzip 都装在 `gwaslab-v5` 环境里。之前那 8 个"缺 bcftools / plink2"的失败，是因为用完整路径调用环境里的 python 却没把环境的 `bin` 放进 PATH。跑测试前要先激活环境，或者 `export PATH=~/miniconda3/envs/gwaslab-v5/bin:$PATH`。

## 下一步（L0）

按检查计划的 L0 一节：先处理 4 个统计 xfail（会改变公开结果的先请维护者确认），再逐页对照 31 个计算页与 `algorithm/` 的 docstring 和测试。
