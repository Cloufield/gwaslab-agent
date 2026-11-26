# L3 检查记录（2026-11-26）

逐层检查（计划已删除，见 [REVIEW_OPEN.md](REVIEW_OPEN.md)）的 L3：`analysis/`、`extension/`、`viz/`，代码、文档、测试三方对照。
五个只读审阅（LD/clumping/精细定位、MR/PRS/其他分析、extension、viz 数据、viz 外观），加上 L1、L2 转来的两项。修复分给四个代理按文件分头做，共用文件（`api/panels.py`、`qc/normalize_args.py`、`analysis_variants.py` 的 `get_proxy` 文档、`multi_mixins/analysis.py` 的 `run_mtag` 文档、`docs/CLI.md`、基线、生成文件、图库图片）自己改。每条标明处理：

- **已修**：本层修掉，附测试（期望值由公式或输入直接写出，不由被测代码算）。
- **维护者决定**：会改变已有结果，已问维护者。
- **待办**：留到之后。

## 维护者决定（2026-11-26，全部同意修改）

| 问题 | 决定 |
|---|---|
| MAGMA 对整张表 `dropna`，任何稀疏列（INFO、EAF…）有缺失就丢行 | 只按写出的列去缺失 |
| LDSC 把 N 截成整数（12345.7 → 12345），缺失 N 用中位数填；h2、分区 h2、cts、rg 主性状不去重复 SNP | N 保持 float64；缺 N 的行删除并计数；每个输入按 SNP 去重（保留第一行），同上游 LDSC。`test/golden/ldsc_v101.tsv` 的对照仍在容差内 |
| clumping：MT（CHR 25）以 `--chr 25` 传给 PLINK，即 XY，结果 0 个 lead 且只记日志 | 传 X/Y/MT；某条染色体 PLINK 失败记 warning，全部失败抛 OpError |
| clumping plink2 后端预筛选用严格不等号，P = clump_p1 的位点被丢掉（native 后端和 PLINK 本身都包含） | 两个后端都按 P ≤ p1 |
| MR 只有一个工具变量、默认方法时 `mr` 表为空 | 默认加 Wald ratio（同 TwoSampleMR） |
| `extract_with_ld_proxy` 默认从不找 proxy（outer merge 后变量都"在表里"）；找到时取位置最前的，不是 r² 最高的 | 研究 2 缺该变量或 BETA/SE 无效时找 proxy；proxy 须两研究都有有效统计量；取 r² 最高，相同取距离近、位置小的 |
| Sankey MAF 预设分箱在 0.05 处重叠，EAF 0.05 和 0.95 进不同箱 | 箱为 (lower, upper]，标签 "Common (MAF>0.05)"；MAF 取 12 位小数，与方向无关 |
| compare_effect、trumpet 用 P < sig_level，与 `get_lead`（P ≤）和 Manhattan 不一致 | 统一为 P ≤ sig_level，图例 "P ≤ …" |
| CHR 0 或负数的变量 x 为 NaN，不画也不提示，并把 chr1 往右推 | 与无效 CHR/POS 一样删除并计入提示；chr1 偏移为 0 |
| QQ 图的 λGC 标签：文档说等于 `get_gc`，实际不含 X/Y/MT、去重、去掉无效 CHR/POS | 维护者选：只改文档。标签等于去重、去无效位置后的 `get_gc(mode="MLOG10P", include_xymt=False)` |
| 返回的 Figure 在 Jupyter 显示或 `fig.savefig` 时用 DejaVu Sans，不是主题字体（`out=` 写出的文件是对的） | rc `font.family` 改为 `[主题字体..., "sans-serif"]` |
| arcs、contact、LD 三角的颜色条用固定尺寸，不读 `colorbar.length/thickness/position` | 读这些键（长度上限：arcs 为面板宽 0.6，角落色条 0.36）；默认尺寸由约 12–14 × 1.2–1.8 mm 变为 25 × 2 mm |
| phenogram、phenotype 图绕过面板核心（`make_figure`+`subplots_adjust`、切换 constrained 引擎）；`Phenotype.plot_*` 没有 `style_overrides`、`out`、`title` 等参数 | 改走 `compose_grid`（新增 `Grid.margins`），图例和 QC 色条为面板核心的 Key；补齐参数。phenogram 图库图片不变 |

## analysis/：LD、clumping、精细定位

- 已修（L2 转来）：`clumping.py` 对 `CHR_bim` 做 `astype(int)`，X 崩溃。删掉该行（L2 的 `_match_sumstats_with_ref_bim` 已映射 CHR）；bfile、pfile 都有 chr1+chrX 测试。PLINK 循环拆到 `_run_plink_clumps`，`_clump_one` 由 332 行降到 246 行。
- 已修（L1 转来，部分成立）：`ld_sources.open_panel` 经 io 读 .bim，已带 L1 的 25/26 修复。LD bundle 和 legacy `ld_map` 按 GWASLab 编号（25 = MT），不按 PLINK 重映射；无法识别的 CHR 现在计数并警告，不再悄悄丢行。约定写进 `docs/concepts/intermediate-files.md`。
- 已修：SuSiE 单研究导出不去 BETA/SE 缺失，Python 后端得到 `ValueError: could not convert string to float: ''`；没有 N 列又没给 `sample_size` 报 KeyError，N 全缺失报 TypeError。现在去掉非有限 BETA/SE；N 取非缺失 N 均值的下取整（与 docstring 一致）；无 N 抛 InputError。
- 已修：coloc（Python）在需要估计 sdY 时，一个 EAF 缺失让五个 PP 全为 NaN，`SNP_PP_H4` 却报第一个 SNP。现在删除 EAF 缺失的行并记日志，全无则 InputError；有 NaN 时 `SNP_PP_H4` 为空。测试用写在测试里的 ABF 公式对照（rtol 1e-9）。
- 已修：`read_pipcs(group=...)` 无 PIP 列时 KeyError None → InputError；`get_cs_lead` 改稳定排序（平局保持表内顺序）。
- 已修（文档）：`extract_variants_in_locus`（精细定位、coloc）窗口是半开区间 `[POS−w, POS+w)`，`get_proxy` 两端都包含，写进计算页和 docstring；`TestGetProxyBasic` 的断言不再包在 `if len(...)` 里。
- 核对无误：signed LD 在等位基因翻转后（bfile、pfile、VCF 三条路）与 `np.corrcoef` 乘符号外积一致（≤4e-7）；SMR 的例子与 T = z1²z2²/(z1²+z2²) 一致。
- 待办：`ld_sources.open_panel` 用 `CHR == int(region.contig)`，非数字 contig 会失败。

## analysis/：MR、PRS、外部工具包装

- 核对无误：IVW、Egger（斜率、截距、SE、P）、Cochran Q、加权中位数与 statsmodels WLS 和 Bowden 2015/2016 公式一致到 1e-12；PRS 等位基因匹配和符号、GWAS Catalog 交换后的效应和 CI 正确；PRS-CS 输出标签与上游一致。
- 已修：MAGMA、CC-GWAS、scDRS、MTAG 外部程序失败只记日志、照常返回路径。现在失败抛 OpError；bash 脚本加 `set -e`；MAGMA 失败时保留临时文件；CC-GWAS 的 .R 脚本写到输出目录，成功后删除。scDRS 的 conda 激活改为 `eval "$(conda shell.bash hook)"`（`conda init` 在非交互 shell 不生效）。
- 已修：MTAG 脚本以 `&` 结尾，退出码永远是 0；`--foo` 和 `--perfect_gencov` 粘在一起；.sh 留在当前目录；缺 `Z_i/P_i/EAF_i/N_i` 报 KeyError。现在用 argv 列表直接运行、不写脚本、缺列抛 InputError。
- 已修：scDRS 的 score 文件路径忽略 `out_folder`，trait 名用研究名。现在是 `<out_folder>/<trait>.full_score.gz`，trait 取自基因集文件的 TRAIT 列（多个 trait 用 scDRS 的 `@`）；读取经 `io.formats.tabular.read_delimited`。
- 已修（错误类）：`ldsc.py`、`r/ccgwas.py`、`novel.py` 的 ValueError 改为 InputError/UsageError；`process_h5` 缺 bcftools 抛 DependencyError、VCF 无索引抛 InputError；LDSC 缺 N 或 rsID 抛 InputError；只给 `samp_prev`、`pop_prev` 其中一个抛 UsageError（原来悄悄停在观察尺度）。
- 已修（文档）：`phewas` 的 `fetch_metadata` 默认值写成 True，实为 False；LDSC munge 日志写 "MAF >= maf"，实为 `>`，并去掉 "strand-unambiguous" 的说法；CC-GWAS 页写明患病率上下界默认 1.1·K、K/1.1；MR 页写明单工具变量的行为。
- 已补测试：MAGMA、MTAG、scDRS、CC-GWAS、process_h5 原来没有测试，用假可执行文件测参数和失败处理。

## extension/

- 核对无误：模拟（EAS LD scores，120 万 SNP，真实 h2 = 0.3、rg = 0.5）得 h2 0.302、rg 0.487；液态尺度换算与 Lee 2011 一致；trait 2 翻转等位基因和 Z 后 rg 不变；运行后 `np.geterr()` 恢复；L2 的 `_ldsc_errstate` 覆盖所有依赖 raise 的路径。MR-MEGA 与 v0.2 golden 一致，未发现接口问题。
- 已修：rg 中一个表型失败且所有性状都有患病率时，`'NA' * c` 抛 TypeError，整个 rg 丢失。现在写 NA（上游 py2 也有此错）。
- 已修：参数长度检查用惰性 `map`，py3 下从不执行，长度不对时 rg 全为 NA 且无报错；现在抛 UsageError。数值或列表形式的 intercept 在包装层转成字符串。
- 已修（文档）：ld-score-regression.md 的 "Comparison with LDSC 1.0.1" 补上保留的上游行为（rg 默认不用 two-step、条件数检查实际不起作用、overlap_matrix 不缩减、缺失染色体直接跳过、cts P 单侧）和 GWASLab 的改动（`lstsq(rcond=None)`、errstate 限定在入口、默认 `munge=False`、`munge=True` 的额外过滤、rg 患病率需全部性状都有、rg 列名随元数据在 h2_obs/h2_liab 间切换），以及 N 和去重的新行为。
- 已补测试：`scripts/ldsc_agreement.compare()` 进入常规测试（约 3 秒，不需外部数据）；`np.geterr()` 不变；重复行与去重输入 h2、rg 相同；N×1.25 得 h2/1.25。

## viz/：数据

- 核对无误：QQ 期望分位数和 λ 标签（Z=[1,3] → 10.991）；y 轴截断的点和刻度（含 Miami 下半倒置）；数量和二分类性状 power（含文档 15.20% 的例子）；trumpet 等值线与 β = √(ncp/(2Np(1−p))) 相差 < 2e-4；VCF REF/ALT 互换时区域图 r²；compare_effect 翻转 BETA 和 EAF；X/Y/MT 编号和位置。
- 已修：forest 接受 SE ≤ 0（CI 倒置并进入 meta）、SE = 0 使固定效应为 NaN、分组缺失时报 `zero-size array`。现在删除非有限 BETA 或非有限、≤ 0 的 SE 并记日志，缺失分组显示为 "NA"；合并估计改用 `algorithm` 的 `fixed_effect_meta`（Q 仍在本地算，因为 algorithm 只有两研究的 `cochran_q_from_studies`）。
- 已修（文档）：QQ 参考分位数原引 R `ppoints`（n ≤ 10 时 a = 3/8，与例子不符），改为 "对所有 n 用 (i−0.5)/n"，例子改为 0.60206、0.12494；TrumpetPlot.md 写明只有 P 也可以，数量性状曲线假设表型方差为 1。
- 已修：compare_effect 因大小写不同丢掉的变量，另记一条警告，指向 `qc.fix_allele`（行为不变）。
- 已补测试：`test_prepare_qq.py`（λ 与 scipy 中位数对照到 1e-10、分组期望值、标签文字、含重复和 chrX 时等于常染色体去重值）；`test_prepare_power.py`（`ncx2` 闭式、文档二分类例子 0.1520、trumpet 等值线）；区域 r² 断言为确切值 8/11，并加 VCF REF/ALT 互换的 `region_panel` 测试；Sankey 原测试循环调用被测函数，改为写出的期望分箱。

## viz/：外观

- 已修：区域图 r² 的 `colorbar`、`bars` 两种图例不理会 `legend.hide: [r2]` 和 `legend.position: none`，`find_keys` 也找不到。
- 已修：`distribution.box_fraction` 文档里有、代码从不读。现在 `boxplot` 不给 `width` 时使用（所有调用方都给 width，默认图不变）。
- 已修（错误类）：非映射的 `style_overrides`（AttributeError）、`style=None`（TypeError，现在按 `gwaslab` 处理）、空 palette（ZeroDivisionError）、未排序的 `ld.bins`、反向或相等的 `axes.ylim`、非正的高度比例 → UsageError。schema 新增 `min_length`、`increasing`。面板 kind `association`、`regional` 缺 `data:`，`pip` 缺 `pipcs:` → UsageError（`api/panels.py` 也加了 pip 的检查）。layout 里错误的 `figure.width` 现在报 "in layout figure"。`region: "chr1:abc"` 原来报 "'snpid:flanking' requires sumstats"，现在列出合法格式（`qc/normalize_args.py`）。
- 已修：`save.format` 与 `out` 扩展名不一致时（如 pdf 写进 b.png）记警告，Styles.md 写明 `save.format` 优先。
- 已修（文档）：Styles.md 说 r² 色条在面板内，默认在上方；regional-plot.md 说 "去掉了多参考变量"，与同页内容矛盾，CLI 写法统一为 `gwaslab-agent plot region`；`docs/CLI.md` v4 对照表的 `plot-manhattan` 等改为 `plot manhattan`；PanelSystem.md 补 `aspect`，`height_ratios` 是 layout 字段不是 style 键；V5_VIZ_GAPS.md:544 补注单 lead 默认已改回 `colorbar`。
- 核对：V5_VIZ_GAPS.md 标"已修复"的 26 条抽查都确实修了。
- 已补测试：反向检查每个 style 键都被 viz 代码读取（白名单 2 个，经 f-string 读取）；power 图曲线数和颜色；rg 热图星号、数值、NaN 格；PNG/PDF/SVG 文件头和 PNG dpi。
- 待办：`prs.py` 的线型、compare_effect 的分类 marker、forest 的 marker 和粗体仍是字面量（低优先级）；`legend.hide` 给未知名字时不提示；`sankey.separator_*`、`scatter.dense_alpha` 还没有属性测试。

## 图库图片

用 `examples/7_visualization/render_all.py` 全部重画，45 张有变化。为区分来源，在 HEAD（ea7c7ce7）的临时 worktree 里也重画一遍对比：

- 本层修改引起（约 26 张）：compare_effect 三张（"P ≤"）；sankey 三张（标签和分箱）；ld_block、panels、arc_full、complex_alphagenome/chromatin/publication/finemap（颜色条尺寸）；其余 `*_full` 等高度差 1–16 像素（主题字体影响标题和文字度量）。
- HEAD 时就与代码不一致（约 20 张）：mqq、manhattan、manhattan_anno/highlight、region、snp_density、stacked_genome(_qq)、style_gwaslab、qq_stratified、effect*、prs_*、trumpet* 等。HEAD 代码重画出来与现在相同，与已提交图片不同（点更小、区域图缺 r² 的点改为 ×、部分图片原来没缩到 1600 px）。一并更新，使图片与代码一致。

`gallery.py page --check` 通过。

## 检查

- 全部离线测试（`python -m pytest test -n 8 -q -p no:cacheprovider -W ignore -m 'not network and not manual_io'`）：5426 passed，116 skipped，0 failed。修复中途一次运行有 1 个失败（`test_business_io`：scDRS 直接用 `pd.read_csv`），已改走 io。
- L3 慢测试（`-m 'slow and not network'`，analysis、viz、extension）：51 passed。
- `test/contract`、`test/schema`：通过（中途 `test_generated_files_in_sync[docs]` 因生成文件过期失败一次，重新生成后通过）。
- `pytest -m manual_io test/analysis/test_ldsc.py`（真实 EAS LD scores）：5 passed（修复代理运行）。
- `gwaslab-agent dev manifest`、`dev docs`、`dev skill-ref`、`dev check`：ok。
- `gwaslab-agent dev structure --check`：ok；基线只缩小（`_clump_one` 332→246、`process_vcf_to_hfd5` 190→184、`_run_ccgwas` 197→188、`_run_scdrs` 148→145）。
- `lint-imports`：8 kept，0 broken。
- `test/contract/module_map_baseline.json`：去掉 7 个已有测试的模块（magma、mtag、process_h5、r/ccgwas、scdrs、viz/prepare/power、viz/prepare/qq）。
- 未跑：zensical build、网络测试。AUDIT.md 的 L3 行未逐项填写。
