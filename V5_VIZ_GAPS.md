# v5 绘图细节缺失清单（对照 v4 / main 4.2.3）

审查方法：用同一份数据、尽量相同的参数，分别用 main 分支（v4.2.3）和 version5 渲染每类图，逐对比较画面；再读两边代码，确认 v4 有而 v5 缺失、默认关闭或写死的功能。

- 路径约定：`v4:` 前缀指 main 分支的 `src/gwaslab_agent/viz/`，`v5:` 前缀指本分支的 `src/gwaslab_agent/viz/`。
- 分类：**缺失** 指功能整块没有；**简陋** 指 v5 有，但默认更粗糙或不能调；纯风格差异不列入。
- 严重度：高 / 中 / 低。
- 状态标记：每条开头的方括号写明是否已修复、在哪个阶段修复（2026-11-18 按各阶段进展统一更新）。
- 下面 v5 侧的几条已复核过：`labels.max: 30`、`highlight_layer` 不传 group、图例 `loc` 写死、功效网格 `n_grid=500`、`feature_track` 基因名被裁掉。

---

## 0. 跨图的共性问题（优先处理）

| # | 问题 | 涉及图 | 严重度 |
|---|---|---|---|
| X1 | **标签没有避让，也不检查边界。** v4 的 repel / 肘形箭头 / expand-right-tight 三种排布，在 v5 只有 Manhattan 保留了。region 的 `lead_labels`、trumpet 和 phenogram 都是固定偏移，标签会溢出坐标轴或互相压住。schema 里已有 `labels.arrow_style/rotation/text_gap`，但这几个图层没有读取。**（阶段 3 已修复：`side_labels`；trumpet 在阶段 4 改为标签行。）** | region, trumpet, phenogram | 高 |
| X2 | **控制"标哪些点"的参数都没有了。** v4 的 `anno=True`（Chr:POS）、`anno_set`、`anno_alias`、`anno_max_rows`、`anno_sig_level`、逐个标签覆盖样式，v5 一律缺失。v5 的 `anno` 只接受列名、只标 lead。**（阶段 3 已修复：`select_labels`、`anno_set`、`anno_alias`；phenogram 未接入，逐个标签覆盖样式未做。）** | manhattan, miami, phenogram, trumpet | 高 |
| X3 | **散点默认无描边、大小统一。** academic 主题下 `edgewidth: 0`、`scatter.size: 3`。重叠的点糊成色块；显著点也不再按 P 值分档放大（v4 有 4 档）。schema 里没有表达"大小分档"的键。**（阶段 2 已修复：`scatter.significant_scale` 分档；LD 点加描边。）** | manhattan, region, trumpet, forest | 中 |
| X4 | **图例位置写死。** `v5:plots/qqplot.py:97` 是 lower right，`plots/power.py:73,115` 是 upper/lower right。分层 QQ 和 power_x 的图例压在曲线上。v4 用的是 `loc="best"`。**（阶段 1 已修复。）** | qq_stratified, power, power_x | 中 |
| X5 | **[已修复·阶段 6] 标题和轴标签没有入口。** v4 的 `title`、`mtitle`、`qtitle`、`xlabel`、`ylabel` 及字号、pad 都有参数；v5 的 plot_* 签名里没有，`font.title_size` 存在但用不上。 | 几乎所有图 | 中 |
| X6 | **默认画幅太小。** v5 全局默认 `figure.width: single`（89 mm），全基因组图也不覆盖，示例都要手动加 `style_overrides={"figure.width": "double"}`。v4 默认 15×5 英寸。**（阶段 2 已修复：全基因组图默认双栏。）** | manhattan, mqq, miami, stacked, snp_density | 中 |
| X7 | **classic 主题只还原了配色。** 斜体加 40° 标签、浅灰箭头、阈值线宽 2、点大小分级、v4 画幅都没还原。其中前几项 schema 里有对应键，只是 classic.yaml 没设。**（阶段 2 已修复。）** | 全部 | 中 |
| X8 | **基因名不是斜体。** `anno="GENENAME"` 时用的是 `labels.fontstyle: normal`，没有用 `genes.fontstyle: italic`。**（阶段 1 已修复。）** | manhattan, miami | 中 |

---

## 1. Manhattan / QQ / MQQ / SNP density

**Manhattan**
- **[已修复·阶段 3；`cut_log`、`ylabels`、`ystep` 未做] y 轴截断。** v4 有 `cut`、`cutfactor`、`cut_log`、截断线和锯齿断轴，还有 `skip`、`ylabels`、`ystep`（v4:viz_plot_mqqplot.py:256-266,675,1015；v4:viz_aux_quickfix.py:329,440,585）。v5 只有 `axes.ylim`。像 P≈1e-150 这样的峰，会把其余信号压扁在底部。
- **[已修复·阶段 1] 标签数被静默截断。** v4 `anno_max_rows=40`，超出时写日志。v5 `labels.max: 30`（v5:themes/academic.yaml:68）用 nlargest 直接丢弃（v5:layers/labels.py:77），不写日志。T2D 示例因此少了 IL20RA、DGKB、GCK、ARAP1 等 10 个基因。
- **[部分修复·阶段 1：每组单独取色；`highlight_lim`、`pinpoint` 未做] 多组高亮和 pinpoint。** v4 的 `highlight` 可以是列表的列表，每组单独着色，并有 `highlight_lim`；`pinpoint` 只点亮单个变异（v4:viz_plot_manhattan_mode.py:57-76,166-180）。v5 的 `highlight_layer` 调用不传 group（v5:panels/association.py:150），只能用一种颜色，schema 里写的 "in this order" 不生效。
- **[缺失·中] 附加阈值线。** v4 有 `additional_line` 加配色，`sig_line=False` 可关阈值线（v4:viz_plot_manhattan_like.py:238）。v5 没有。
- **[缺失·低] x 轴参数。** v4 的 `chrpad`、`xpad`、`use_rank`、`xtick_chr_dict`、`drop_chr_start` 在 v5 中写死（v5:coords/genome.py:23-27）。`use_rank` 已经实现，只是没暴露。v5 会自动隐藏会重叠的染色体号，但没法强制全部显示。

**QQ / MQQ**
- **[缺失·中] 分层 QQ 不能改分箱和颜色。** v4 有 `maf_bins`、`maf_bin_colors`；v5 的 `MAF_BINS` 写死（v5:prepare/qq.py:16）。
- **[缺失·中] QQ 的其他参数。** v4 的 `gc=False`、`include_chrXYMT`、`qq_xlim`、`expected_min_mlog10p`、`qq_line_color`、`qtitle` 在 v5 都没有。λ 固定排除 X/Y/MT（v5:prepare/qq.py:56），开关存在但没暴露，所以 λ 与 v4 略有差异（1.333 对 1.3344）。
- **[已修复·阶段 1–2] MQQ 的 QQ 面板丢了 y 轴标题。** v5:plots/manhattan_qq.py:63 设了 `show_ylabel=False`。另外 academic 主题下，QQ 的颜色与 Manhattan 不一致。
- **[缺失·低] MQQ 版式写死。** `WIDTH_RATIOS=(3,1)`、`WSPACE` 不可调；v4 的 `mqqratio`、`qqm` 左右互换都没有了。
- **[已修复·阶段 2，x 轴留 5% 余量；阶段 5 复核] presentation 主题下 QQ 最右的点被裁掉一半。** 原因是 `set_xlim(0, end*1.02)`（v5:plots/qqplot.py:85）。

**SNP density（Brisbane）**
- **[缺失·中] 均值和中位数参考线。** v4:viz_plot_manhattan_like.py:247-253。
- **[缺失·中] 按密度着色。** v4 用 `density_color`、`density_threshold`，Blues/Reds 双色段（v4:viz_plot_manhattan_mode.py:107-145）。
- **[简陋·低] 标记和标注。** v4 用方形大标记，形似柱状，能标注 top 密度变异，有 y 轴标题；v5 用圆点，不能 anno。
- **[已修复·阶段 1] 染色体宽度失真。** 设了 `sig_level` 后，x 轴染色体宽度取自子集的最大位置（v5:coords/genome.py:72-85），BMI 示例中各染色体宽度明显失真。

## 2. Regional / gene track / LD block / panels

> 只用 `style="classic"` 画单 lead 区域图，基本能还原 v4。缺的主要是多 lead 和 LD 分析能力、academic 主题的默认值，以及 `feature_track` 的 bug。

**Regional**
- **[已修复·阶段 3] 多 lead 区域图。** v4 的 `region_ref` 可以传列表：每个 lead 有自己的色系和形状，变异按 LD 最高的那个 lead 着色，色条按 lead 分行，每个 lead 一条同色引线（v4:viz_plot_regional2.py:177-186,389-394,666）。v5 的 `plot_region(lead: str)` 只接受单个 lead（v5:plots/region.py:40）。
- **[缺失·中] LD link。** v4 有 `ld_link`、`ld_link_thr`（v4:viz_plot_ld_link.py）。v5 的 `layers/arcs.py:80` 注册了 `ld_links` 图层，但没有任何地方调用，是死代码。（阶段 5 决定：保留图层；接入要先有从 VCF 取成对 r² 并按 `ld_link_thr` 过滤的 prepare 函数，归入需要设计的大块。）
- **[缺失·低] 其他参数。** v4 的 `show_ld_score`、`region_title`、`region_grid`、`region_step` 在 v5 都没有。
- **[部分修复·阶段 2–3：默认开启，按 lead 着色；仍是整高竖线] lead 引线默认关闭。** academic 设 `ld.lead_line: false`（v5:themes/academic.yaml:88）。打开后是一条整高的 axvline，不是 v4 那种"关联面板里画到点为止、再贯穿基因轨道、颜色随 lead"。
- **[已修复·阶段 2] 图例里的 lead 标识。** 图例写死为 "Lead"（v5:layers/ld.py:84），v4 显示真实变异 ID，标题是 "LD r² with variant"。即使没有缺失值，图例也总带一个 "NA" 项（ld.py:85 `show_missing=True`）。
- **[已修复·阶段 2] 重组率轴。** academic 设 `ylim: null`，自动取最大值（v5:layers/recombination.py:35-39），曲线顶到面板上沿，和显著点叠在一起。v4 固定 0–100，曲线压在下部。
- **[已修复·阶段 3] lead 和 highlight 标签没有避让**，即 X1。实测标签会压在重组率轴标签上，并溢出坐标轴。
- **[部分修复·阶段 2：高亮色去掉蓝色；#D55E00 与 r² 0.4–0.6 档仍接近] 颜色难区分。** highlight 的 #D55E00 与 r² 0.4–0.6 档的 #FD8D3C 几乎分不出来；lead 用的粉色菱形 #CC79A7 也与色阶无关。

**Gene track（`plot_track` / panels 里的 `feature_track`）**
- **[已修复·阶段 1、3] 边缘基因名被裁掉或消失。** `feature_track` 把名字放在 `(start+end)/2`，并设 `clip_on=True`（v5:layers/signal_track.py:119）。track.png 中 ZNF800 只剩 "00"，SND1 的名字完全看不到。regional 图走的是 `genes` 图层，有 `stack_genes` 夹紧，所以正常。两套基因轨道的实现不一致。（阶段 3 已修复。）
- **[已修复·阶段 3] 名字重叠。** feature_track 堆叠时不计入名字宽度，GCC1、ARF5、FSCN3、PAX4 互相挤在一起，并压在 lead 线上。（阶段 3 已修复。）
- **[已修复·阶段 3] 名字颜色。** feature_track 的名字固定黑色，不随高亮色变化，与 genes 图层不一致。（阶段 3 已修复。）

**LD block**
- **[缺失·中] `ld_block_anno`**：左侧变异名标注。
- **[缺失·低] 其他参数。** `anno_cell`（格内显示 r²）、`ld_block_grid`、连续 colormap、`vmin`、`vmax`、`cbar_label`（v4:viz_plot_ld_block.py:897-938）都没有，v5 `plot_ld_block` 无对应参数。
- **[简陋·低] 细节简化。** 位置条没有灰底；色条标题只有 "r²"，刻度只标 0、0.4、0.8。

**Panels**
- **[已修复·阶段 5] LD block 面板没有 r² 色条。** v5:plots/panels.py:123 只给 arcs 加色条。（`plot_panels` 给每个 ld_block 面板加 r² 色条，独立的 `plot_ld_block` 共用它。）
- **[已修复·阶段 6] 字典式 kind 不全。** 只有 association、regional、genes、pip；ld_block、track、arc、chromatin 要手工组装。（每个图层加载器都可以当 kind 用：`{kind: ld_block, vcf: ...}` 等于一个只有这一层的面板。）~~也没有按类型的默认高度比（v4 是 4/4/2/2/1/3），panels.png 里 LD 三角被压扁。~~（阶段 5：含 LD/contact 三角的 layers 面板默认高度比 3，其他 1。）
- **[缺失·低] 面板标题。** v4 有 `titles`、`title_pos`；v5 的 titles 只能当 y 轴标签用。

## 3. Phenogram / Trumpet / Power / Effect / Forest

**Phenogram**
- **[已修复·阶段 1] 位点标记线几乎看不见。** v4 是红色 2pt 横条，横跨整条染色体（v4:viz_aux_phenogram.py:1890-1911）；v5 是橙色 0.6pt 细线（v5:layers/ideogram.py:111，academic 的 `phenogram.line_*`）。
- **[已修复·阶段 4] 形状和颜色不能分别编码两列。** v4 有 `anno_shape` 和 `anno_color`，图例分 Shape、Color 两行（v4:viz_aux_phenogram.py:2385-2590）。v5 只有一个 `group`，形状和颜色同步轮换（v5:layers/ideogram.py:122-131）。
- **[已修复·阶段 5] 选标参数（X2）。** 标签值缺失时，v5 只画一个没有文字的圆点，没有回退到 SNPID 或 Chr:POS。
- **[部分修复·阶段 4：粗细、白色光晕可调；逐个覆盖未做] 标签样式不可调。** v4 默认粗斜体加白色光晕，可逐个覆盖；v5 只有 `phenogram.fontstyle`。
- **[部分修复·阶段 4：标记描边] 其他简化。** 连线没有箭头，v4 是 `-|>`；分组标记没有描边，`linewidths=0` 写死；不带标签时，默认每个位点都多画一个大蓝点。
- 设计变化（文档需写明）：`anno="GENENAME"` 不再自动注释基因，需要先跑 `annotate_genes`。

**Trumpet**
- **[已修复·阶段 4] 标签布局。** v4 把标签竖排在喇叭口外，肘形箭头连回点，并做 repel；可以用 `anno_x`、`anno_y` 只标稀有且效应大的点（v4:viz_plot_trumpetplot.py:470-575）。v5 只在点旁偏移 (2,2)pt 写一段文字（v5:plots/trumpet.py:111）。
- **[已修复·阶段 4，`pinpoint` 未做] 点编码。** v4 有 `size`、`hue` 两种编码和第二个图例，以及 `pinpoint` 分色；v5 是单色散点。
- **[已修复·阶段 1] 功效曲线粗糙。** `n_grid=500` 写死（v5:prepare/power.py:46），而且网格在对数 x 轴上是线性分布，低 MAF 端出现直线段，高 MAF 端呈阶梯状。v4 是 `n_matrix=1000`，可调。
- **[部分修复·阶段 4：`xlim`、`ylim`] 若干参数。** `xscale`、`or_to_rr`、`yscale_factor`、`xlim`、`ylim`、`xticks`、`title`、`xlabel`、`ylabel`。
- **[已修复·阶段 4] x 轴左端留白过多。**

**Power / power_x**
- **[已修复·阶段 2] 有序量用了分类调色板。** v4 用连续 cmap，能看出顺序（v4:viz_plot_trumpetplot.py:692-703）；v5 用分类色（v5:plots/power.py:35,108）。
- **[已修复·阶段 1] 图例遮挡曲线（X4）；曲线呈阶梯状。** 后者原因同 Trumpet。
- **[缺失·低] 参数没暴露。** `maf_range`、`beta_range`、`ylim`、线性 x 轴、只看上半支。

**Effect（单研究）**：画面 v5 更好（95% CI 比 v4 的 ±1 SE 清楚），缺的是可定制性。
- **[已修复·阶段 7] 编码参数。** `hue` 只在 L3 层有，`Sumstats.plot_effect` 没暴露；`size`、`style` 完全没有。（现有 `hue`、`size`、`shape`。）
- **[已修复·阶段 7，`rename_dic` 不做] 分组和排序。** v4 的 `group`、`y_sort`、`gap`、`rename_dic`；v5 固定按 CHR/POS 排序。（`order`、`group`；改名用 `label=` 指定的列。）
- **[已修复·阶段 5] EAF 侧栏不固定 0–1。** 示例里是 0–0.8，条形长度之间的比较会误导。
- **[缺失·低] 文本参数。** 标题、轴标签参数写死。

**Forest**
- **[已修复·阶段 1] 方块大小几乎不随权重变化。** v5 直径在 3–5pt 之间按 √w 插值（v5:plots/forest.py:93）；v4 面积与逆方差权重成正比（v4:viz_plot_forestplot.py:302-320）。
- **[已修复·阶段 1] 合并估计处的竖直虚线**（v4:viz_plot_forestplot.py:358）。
- **[已修复·阶段 1] 文本列表头。** v4 有 "Groups"、"Odds Ratio"、"[95% CI]"（v4:viz_plot_forestplot.py:383-387）。
- **[已修复·阶段 1、4] 方块和菱形没有黑色描边；** 不能改颜色和列宽。（描边阶段 1 已加，颜色和列宽阶段 4 已可调。）
- v5 新增了分组标题和每组 Q/I²，比 v4 好。

## 4. rg / Sankey / 其他图

**整类删除，需决定是否替代**
- **[缺失·中] `gl.plot_lead_overlap`**（v4 里用 Venn / UpSet 画多研究 lead 重叠）：v5 没有替代图。`get_lead_multi()` 只给表；`common/extras.py:19` 仍登记着 matplotlib-venn。
- **[缺失·中] `gl.scatter`**（任意两列散点，带误差棒、回归线、"y=a+bx, p, r" 文本、45° 线）：v5 的 `layers/regression.py` 只在 compare_effect 和 compare_af 内部使用，没有公开入口。
- **[部分修复·阶段 6：整包展开、三行标签、ALT − REF、变异竖线；sashimi 线宽未做] AlphaGenome。** v4 的 `plot_ag_tracks` 一次画出整个 bundle；REF/ALT 用交错的半高轴，带等位基因标签和变异竖线；y 标签三行（组织 / CURIE / assay）；sashimi 线宽按 junction 编码。v5 每个 entry 只画一条轨道，REF/ALT 叠在同一轴，标签只有 name。（`kind: alphagenome` 一个 bundle 每条轨道一个面板；REF/ALT 同轴叠画，下面加 ALT − REF 面板，没有沿用 v4 的交错半高轴。）
- **[已修复·阶段 5 前整理，改指 `gwaslab_agent.viz.prepare.bundles`]** `data/legacy_module_map.json:126` 把 alphagenome 映射到 `gwaslab_agent.viz.plots.alphagenome`，这个模块不存在。同一文件里还有 5 条非绘图模块的映射目标不存在（`gwaslab_agent.common.decorators`、`gwaslab_agent.analysis.runners.command`、`gwaslab_agent.analysis.runners.python`、`gwaslab_agent.analysis.r.susie2`、`gwaslab_agent.analysis.plink_filter`），不在本清单范围，未改。

**rg 热图**
- **[已修复·阶段 4] 半矩阵模式。** v4 下三角画显著性方块，上三角写 rg 数值（色条同色、粗体），还有 full 和 nb 两种模式（v4:viz_plot_rg_heatmap.py:292-320）。v5 的 `show_rg=True` 用黑字替换所有格子里的星号，方块照常缩放（v5:plots/rg_heatmap.py:64-67），数字压在小方块上或落在空白处，星号也没了。（阶段 4 已完成。）
- **[已修复·阶段 4] 显著性规则写死。** 星号固定为 * 原始 P / ** FDR(BH) / *** Bonferroni（v5:prepare/rg.py:85-87）。v4 的 `sig_levels` 列表、`corrections`、`panno_texts`、`fdr_method` 都没有了。（阶段 4 已修复。）
- **[已修复·阶段 4] 去掉了格子网格线和刻度。** 小方块或缺失格很难对应到行列。（阶段 4 已修复。）
- 说明：v4 渲染时 `p1order` 没有生效，两版 rg 用的性状集合不同，只比较了画法。

**Sankey**
- **[已修复·阶段 4] 语义配色丢失。** v4 的 MAF 用有序蓝、P 用红 / 橙 / 灰、BETA 用紫色渐变（v4:viz_aux_sankey.py:28-30,212-225）；v5 统一用分类调色板（v5:plots/sankey.py:77-81）。（阶段 4 已修复。）
- **[已修复·阶段 4] 参数收缩。** 透明度、节点宽度、曲率写死为常量（v5:plots/sankey.py:20-22）。`stage_labels`、`colors`、`link_alpha`、`title` 都没有暴露；`column_map`、`beta_bins`、`gap_frac` 在 prepare 层支持，但没有传上来。（阶段 4 已修复。）
- **[已修复·阶段 4] `color_by="source"` 时节点和流颜色对不上。** 节点色带用入流的 key，流出的 ribbon 用源类别 key，文档示例 sankey_three 可见。（阶段 4 已修复。）
- **[已修复·阶段 4] 节点色带之间没有白色分隔线。**（阶段 4 已修复。）

**arc**
- **[已修复·阶段 4] score 着色要显式开启。** v4 只要有 score 列就自动着色；v5 必须传 `score_col`。
- **[已修复·阶段 2，`arcs.outline_alpha`] 轮廓太重。** 轮廓完全不透明、0.6pt（v5:layers/arcs.py:67），弧一多就糊成一片；v4 轮廓半透明、线宽减半。
- **[已修复·阶段 4] 色条刻度拥挤，并压住右侧的弧。** v4 会把色条收缩到面板内。

**credible sets**
- **[已修复·阶段 4；非 CS 点改灰在阶段 2] 标记形状和颜色。** 每个 CS 不再用不同形状（v4 依次用 X/o/^/s/D），v5 全是圆点，灰度打印无法区分。非 CS 点用浅蓝，和 CS#1 太接近；v4 是灰色 X。

**associations**
- **[部分修复·阶段 4：文字颜色；参数未做] 文字颜色和参数。** 深色格子上文字固定为黑色，v4 会自动切换黑 / 白。`vmin`、`vmax`、`center`、`fmt`、`sort` 都不可调。（文字颜色已在阶段 4 修复，参数未动。）

**gwheatmap（phe_heatmap）**
- **[已修复·阶段 4] 没有 −log10P 点大小图例。** 现在图例只有 Cis/Trans，看不出点大小代表什么。
- **[已修复·阶段 2，`scatter.dense_alpha`] 不透明。** alpha 1.0，cis 对角线上大量点互相遮挡；v4 是 0.5。
- **[已修复·阶段 7] 顶部密度 / 曼哈顿面板 `add_b` 没有了。** v4 默认关闭。（`manhattan=True`，高度 `gwheatmap.top_ratio`。）
- **[已修复·阶段 2，`thresholds.color`] 分隔线用浅蓝**，和数据点抢视线；v4 是灰色。

**DAF / compare_af 直方图**
- **[已修复·阶段 1] [0,1] 之外的值被截掉。** 分箱写死为 `linspace(0,1,41)`（v5:plots/compare_af.py:68），RAF 超出 [0,1] 的变异被丢弃，而显示这些值正是这张诊断图的用途。
- **[已修复·阶段 1] 默认尺寸下布局拥挤。** 图例压在数据和刻度上，右图 ylabel 贴着左图，离群点显得过粗。
- **[缺失·中] 拿不到离群变异表。** v4 返回 `(fig, outliers)`，v5 只返回 fig。

## 5. 两研究 / 多研究图

**Miami**
- **[已修复·阶段 1] 标签截断（X2 和 1 节同一问题）。** 默认上限 30，BMI 面板因此丢了 GON4L、STK39、HHEX 等约 10 个基因名。
- **[简陋·中] 两面板强制同一 y 轴范围。** v5:plots/miami.py:95 用两个研究的最大值定一个 ylim，BMI 面板的峰被挤在底部；v4 两半各自定范围。目前没有开关。
- **[已修复·阶段 3，`per_study`] 面板不能分别设参数。** v4 任何 mqq 参数都可以加 1/2 后缀（如 `anno_set1`、`sig_level2`、`pinpoint`、`additional_line`，见 v4:viz_plot_miamiplot2.py:397）。v5 只有 `highlight_by_study` 能按研究分别设置。（阶段 3 已改为 `per_study`，见下文进展。）
- **[简陋·低] 染色体标签。** 下半面板没有刻度，重叠的染色体号被隐藏，中缝也更宽。

**Stacked（区域）**
- **[已修复·阶段 1] 没有重组率。** `regional_panel` 本身支持 `recombination`，但 `v5:panels/kinds.py:96-105` `_build_regional` 没有传进去，所以 stacked 区域图里永远不会出现。**这是接线遗漏，改起来便宜。**
- **[已修复·阶段 3] 不支持多参考变异 LD。** 与第 2 节的多 lead 是同一问题。
- **[缺失·中] 没有染色质轨道入口。** v4 有 `region_chromatin_files`、`region_chromatin_labels`、`region_chromatin_height`；v5 只能在 `plot_panels` 里手工组装。
- **[已修复·阶段 2] 贯穿各面板的 lead 竖线默认关闭。** v4 默认用红色虚线贯穿所有面板。
- **[简陋·中] 面板标题和高度。** v4 在面板左上角写标题，`mqq_height`、`gene_track_height`、`region_hspace` 可调；v5 把名字放进 y 轴标题，`PANEL_ASPECT` 写死。
- **[已修复·阶段 3，合并基因轨道] 基因轨道。** 示例中只画出 MC4R 一行，需要用同一区域再核对一次。

**Stacked（全基因组）**
- **[已修复·阶段 6] 不能逐面板选模式。** v4 的 `mode="mqq"` 和 `pm=[...]` 可以逐行混排 Manhattan 和 QQ。（`plot_stacked(qq=True)`，按研究用 `per_study={"BMI": {"qq": True}}`；YAML 里 `kind: association` 加 `qq: true`。）
- **[部分修复·阶段 3：`per_study` 可设 `anno`、`anno_set`；`anno_style`、pinpoint 未做] 不能按面板设置标注。** v4 有 `anno_set1/2`、`anno_style`、按面板的 pinpoint。

**compare_effect**
- **[部分修复·阶段 3：侧边标签避让、选标函数；`anno_min`、`anno_diff`、`anno_het` 未做] 标注能力。** v4 支持 `anno=True`、列名、GENENAME 或 dict，`anno_het`，`anno_min`、`anno_diff` 过滤，按对角线左右分组做避让并画箭头（v4:viz_plot_compare_effect.py:940）。v5 只有固定偏移 (3,3) 的 annotate（v5:plots/compare_effect.py:84-89）。
- **[简陋·中] 回归文字只剩一种。** v4 的 `reg_text` 有 full、r、r2 三种模式，带 jackknife r SE、`reg_box`、`null_beta`，P 用 2.13×10⁻³ 这种格式；v5 只有固定一行 "P = 0.002"。
- **[缺失·中] OR 模式等。** `mode="OR"`、`maf_level`、`allele_match`、`include_all` 都没有了；v5 只认 BETA/SE（v5:prepare/compare.py:146）。
- **[已修复·阶段 1] 误差线和点同色。** Height 那一簇糊成一片橙色；v4 是浅灰 #cccccc，画在点的后面。
- **[已修复·阶段 1] 回归线与 "Height only" 同色。** 两者都是 #D55E00（academic.yaml:117），分不清哪条是拟合线；v4 是浅灰虚线。
- **[已修复·阶段 1] 异质性图例只剩一条。** v5 只有 "Heterogeneity FDR < 0.05"，缺 Phet 不显著那条；v4 有 "Heterogeneity test:" 小标题，黑边和白边各一条。het 图的图例标题还和对角线重叠。
- **[已修复·阶段 5] 格式细节。** 图例里的 P 写成 "5e-08"，v4 是 5×10⁻⁸；x 轴刻度标签互相重叠。（P 已是 5×10⁻⁸，文档图片原先过时；两轴最多 5 个刻度；回归文字用真减号。）

**effect_multi**
- **[已修复·阶段 7] 不能映射列和分组。** 没有 `size`、`hue`、`style` 映射，没有 `group`、`y_sort`，没有标题。整体视觉比 v4 好。（颜色固定为研究；`size`、`shape`、`order`、`group`、`title` 已有。）

**compare_af**
- **[已修复·阶段 1] 图例越界。** 右侧直方图的长图例盖到左侧散点图上；y 轴显示 "1e6" 偏移记号。回归线是橙色实线，盖住了对角线。改起来便宜。
- 第 4 节 DAF 中的 [0,1] 截断和不返回离群表两个问题，这里同样存在。

**SNP density**
- **[已修复·阶段 1] 设了 `sig_level` 后坐标轴失真。** v5 先筛出显著子集，再只用这个子集建 `GenomeCoord`（v5:plots/snp_density.py:62-72），chr7 被拉宽，没有显著位点的染色体直接消失。应改为按全基因组建坐标轴。
- 按密度着色和均值线缺失，见第 1 节。v4 的均值线在实图里画到了 y≈0，疑似 v4 本身就有 bug。

---

## 6. 建议优先级

**便宜且明显（建议先做）**
1. `feature_track` 的基因名裁切和重叠：复用 `genes` 图层的夹紧和避让，或者干脆合并成一个图层。
2. stacked 区域图接上重组率（`kinds._build_regional`）。
3. SNP density 设 `sig_level` 时按全基因组建坐标轴。
4. `labels.max` 恢复到 40，截断时写日志；`anno="GENENAME"` 默认斜体。
5. `highlight_layer` 传入 group，支持多组颜色。
6. 图例位置改为 `best`，涉及 QQ、power、compare_af。MQQ 的 QQ 面板恢复 y 轴标题。
7. compare_effect：误差线改浅灰，回归线改用中性色，补上 Phet 不显著那条图例。DAF 直方图不截断 [0,1]。
8. 功效曲线改用对数网格；phenogram 标记线加粗；forest 方块面积与权重成正比，加回合并估计线和表头。

**阶段 1 完成情况（2026-11-17）**：上面 8 条都已完成。

已做的改动：
- **`feature_track`**：名字的分行和边界夹紧改用 `stack_genes`。
- **stacked 区域图**：接上了重组率，plot_panels 的 regional 面板同样接上（默认 `recombination: true`）。重组率轴标题全图只写一次。
- **SNP density**：坐标轴改按全基因组建立。
- **标签**：
  - `labels.max` 改为 40，截断时写日志；
  - GENENAME 标签改用 `genes.fontstyle`。
- **高亮**：每个高亮位点按 `highlight.colors` 依次取色。
- **QQ、power**：图例改用 `best`；MQQ 的 QQ 面板恢复 y 轴标题。
- **compare_effect**：
  - 误差线改用 `errorbar.dense_color`（浅灰）；
  - 回归线改为 #333333；
  - 补上 Phet 不显著那条图例；
  - 图例移到坐标轴外。
- **compare_af**：直方图不再截掉 [0,1] 之外的值，y 轴刻度改成 k/M 形式，图例移到直方图上方。
- **功效曲线**：网格改为对数间隔，再沿 β 插值，不再出现阶梯。
- **Phenogram**：位点线加粗到 1.5pt，引线宽度单独设键 `leader_linewidth`。
- **Forest**：
  - 方块面积与权重成正比（`errorbar.weight_size`），方块和菱形加黑色描边；
  - 每组加合并估计虚线；
  - 加表头。

阶段 1 渲染时看到、但没在这一阶段处理的问题：
- 第二个高亮色 #0072B2 和染色体蓝色太接近（阶段 2 调主题）。
- stacked 中重组率曲线压过数据点；academic 主题的 `recombination.ylim` 仍是自动（阶段 2）。
- ~~stacked 里的 regional `genes` 图层，基因名会压住基因体，底行名字还会被裁掉。~~（阶段 3 合并基因轨道时已修复。）
- Phenogram 中标签值缺失的位点只画一个点（阶段 3 的选标函数处理）。

**阶段 2 完成情况（2026-11-17）**：主题默认值已补回，渲染结果和 v4 逐张对照过。

机制：
- **全基因组图默认双栏宽**：`Style.explicit` 记录用户或主题明确设过的键。`genome_wide(style)` 只在 `figure.width` 未被明确设置时，把宽度改为 double。涉及 manhattan、mqq、miami、snp_density、stacked 全基因组。
- **散点大小分档**：`significance_sizes` 在 P < 5e-4、P < suggestive、P < sig_level 三处分三档放大，最大到 `scatter.significant_scale` 倍（直径）。
- **有序配色**：`ordered_colors(style, n)` 从 `sequential.colors` 由浅到深插值，用于 power 曲线和分层 QQ。单条 QQ 序列用染色体第一色。

academic 主题：

| 项目 | 新默认值 |
|---|---|
| 显著点放大倍数 | `significant_scale` 1.6 |
| 密集点透明度 | `dense_alpha` 0.5（phe_heatmap 使用） |
| 高亮色 | 不含蓝色 |
| LD 点描边 | #4D4D4D，0.3pt |
| lead 竖线 | 默认开启 |
| 重组率 y 轴 | 固定 0–100 |
| 有序配色 | `sequential.colors` #9ECAE1 → #08306B |
| arc 描边 | 半透明 0.6 |

classic 主题：
- `significant_scale` 设为 1.4。v4 的 `marker_size=(5,20)` 是面积，显著点直径约 4.5pt。v5 底点为 3.5pt，乘 2 会成团，乘 1.4 约 4.9pt，与 v4 一致。
- 标签斜体，旋转 40°，引线浅灰。

LD 图例：
- 把 lead 变异 ID 写进图例；只有非 lead 变异缺 r² 时，才显示 NA。
- 图例拆成两个：上行是 r² 分档，下行是 NA 和 lead。这样长 ID 不会撑开分档列，也不会撞上重组率轴。

其他：
- 分层 QQ 的图例放在 λGC 文字下方，不再重叠。
- 分层 QQ 的 x 轴留出 5% 余量。
- credible sets 中不属于任何集合的点用 `ld.missing_color`。
- phe_heatmap 的分隔线用 `thresholds.color`。

阶段 2 渲染时看到、但没在这一阶段处理的问题：
- stacked 区域图里，上下两个面板的重组率刻度在交界处，“100”和“0”挨得很近（阶段 3 的 stacked 布局一起处理）。
- v5 默认图幅按期刊尺寸，比 v4 小得多。所以即使点的绝对大小与 v4 相同，密集峰仍显得更粗重。是否给全基因组图再降底点大小，留到阶段 3 一起看。

**阶段 3 进展**

- **对照脚本**：放在 `examples/7_visualization/v4_compare/`。
  - `render_v4.py` 在 v4 环境里渲染文档图的 v4 版本；
  - `compare.py` 把它和 `render_all.py` 的输出左右拼成对照图，并生成 `index.html`。
- **标签图层（1/6）**：`layers/labels.py` 新增 `side_labels`，用于把标签放在点的侧边。
  - region 的 lead 标签、trumpet、compare_effect 都改用它。
  - 它与 Manhattan 上方的标签行读同一组 `labels.*`：箭头、两端间隙、字体。
  - 放置规则：每个标签依次尝试首选侧的同高位置、上下最多 4 行、另一侧，取第一个空位。空位必须在坐标轴内，并且不压已放的标签、图例和被标注的点。找不到空位的标签不画，函数返回实际画出的个数。
  - compare_effect 让标签朝远离对角线的一侧。
  - 标签按点的单位计算位置，所以改到坐标轴范围确定之后再画。`draw_panel` 在画图层之前就设好 x 范围。

  遗留问题：在 compare_effect 的异质性图这类密集图里，标签仍会压住未被标注的点。另外默认标注数（`labels.max` = 40）对散点图太多。这两点交给下一步的选标函数处理。
- **选标函数（2/6）**：新增 `viz/prepare/labels.py` 的 `select_labels`。Manhattan、MQQ、Miami、stacked（association 和 regional 两种面板）、region、trumpet、compare_effect 都改用它。
  - 规则：
    1. `anno_set` 给出时，替换各图的默认候选（lead、lead 加高亮、最大效应、异质性变异）；
    2. 标签文字来自 `anno` 列。也可以用伪列 `CHR:POS`，或 `GENENAME`（表中没有该列时取最近基因）；
    3. 文字缺失时回退为 `CHR:POS`；
    4. `anno_alias` 覆盖指定变异的文字；
    5. 按重要性排序，截到 `labels.max`，截断时写日志。
  - 以上 7 个 op 都新增了 `anno_set: list[str]` 和 `anno_alias: dict[str, str]`。只给 `anno_set` 或 `anno_alias` 而不给 `anno` 时，报 UsageError。
  - 标注数上限仍由 style 键 `labels.max` 控制，不另设参数。
  - op manifest 和 `docs/reference/viz.md` 已重新生成。`docs/reference` 的其余文件（architecture、modules、explorer）里的行数统计本来就过期，属于另一份未提交的文档工作，这次没有动。
  - 遗留问题：
    - 只给 `anno_set` 时，所有面板都用同一份。按研究分别设置，交给"按面板参数"处理。
    - 用 `CHR:POS` 标注时，X 染色体显示为数据里的 23，没有换成 X。
    - phenogram 还没有接入。
    - 侧边标签仍可能压住未标注的点。
- **按面板参数（3/6）**：`plot_miami` 和 `plot_stacked` 新增 `per_study={"研究名": {...}}`，为单个研究覆盖共享参数，删除 `highlight_by_study`（高亮改为共享的 `highlight` 加 `per_study`）。
  - 可按研究设置的键（`panels/kinds.py`）：全基因组面板为 `anno`、`anno_set`、`anno_alias`、`highlight`、`sig_level`、`suggestive_level`、`window_kb`；regional 面板为 `anno`、`anno_set`、`anno_alias`、`highlight`、`sig_level`、`lead`。
  - 研究名不存在，或者键不能按研究设置（例如 `build`、`style`），都报 UsageError。
  - Miami 两个面板各用自己的阈值线和标签；y 范围按较小的 `sig_level` 计算，两面板保持对称。
  - 顺带修复：阶段 1 的 `plots/forest.py` 直接导入了 `matplotlib.pyplot`，违反 ruff 的 TID251 规则，改为读 `matplotlib.rcParams`。
- **y 轴截断（4/6）**：新增 `viz/coords/yaxis.py` 的 `YAxis`，作为全基因组面板的 -log10(P) y 轴。Manhattan、QQ、MQQ、Miami、stacked 的全基因组面板都用它。
  - 实现方式：用 matplotlib 的函数刻度（function scale）压缩轴，数据仍是原始 -log10(P)。所以散点、阈值线、高亮、标签图层都不用换算坐标，`Coordinate` 协议也不用扩展（原计划第 3 条）。
  - 新 style 键（不设 op 参数，与 `axes.ylim` 并列）：
    - `axes.cut`：高于此值的部分被压缩；
    - `axes.cut_share`：压缩部分占轴高的比例，默认 0.25。压缩倍数由最高点算出，取代 v4 的 `cutfactor` 和 `cut=True` 自动模式；
    - `axes.cut_line_color`：截断处的虚线颜色；
    - `axes.skip`：y 轴起点，低于它的点不画；
    - `axes.break_size`：y 轴脊线上锯齿断轴标记的大小，`cut` 处和 `skip` 处各画一个。
  - 刻度：截断以下均匀取整数刻度；截断处一个刻度；截断以上取少数几个，显示未压缩的原值，并与截断刻度保持距离。
  - 给了 `axes.ylim` 时，`skip` 不生效，`cut` 仍然生效。
  - `docs/Styles.md` 的常用键表已补上这几个键。
  - 没做的：v4 的 `cut_log`（对数压缩）、`ylabels`、`ystep`。regional 图不支持截断。
- **多 lead（5/6）**：`plot_region` 和 `plot_stacked`（以及 `plot_panels` 的 regional 面板）的 `lead` 改为 `list[str]`，单 lead 也写成 `lead=["rs1"]`。传字符串时报 UsageError，提示改写法。
  - 数据：`prepare/region.py` 的 `join_ld` 对每个 lead 算 r²。`R2` 取对各 lead 的最大值，新列 `LEAD_GROUP` 记录 r² 最高的那个 lead（v4 的规则）。
  - 着色：多 lead 时，变异取所属 lead 的颜色和形状，r² 越低颜色越浅。新 style 键 `ld.multi_colors` 和 `ld.multi_markers`，academic 用 Okabe-Ito 色，classic 用 v4 的颜色。lead 数超过颜色数时报 UsageError。lead 竖线和基因高亮也按 lead 着色。
  - r² 图例：多 lead 时是放在面板上方的一组带框色条，每个 lead 一条，框的左端是 lead 的形状，名字在框左边。stacked 只在最上面的 regional 面板画一次，颜色按 lead 顺序对应，所以各研究应保持相同的 lead 顺序。
  - 标签避让：侧边标签现在也避开面板内的 inset 坐标轴（色条、网格）和按坐标轴定位的文字。
  - 顺带修复：
    - `SumstatsMulti.plot_stacked` 原来没有把 `lead` 传给绘图函数，regional 模式下给的 lead 一直被忽略。
    - `gwaslab-agent dev structure --check` 从阶段 1 起就不通过，之前提交时只跑了 ruff、manifest、skill 三项检查，没发现。已修复：
      - 合并 `prepare/trumpet.py` 和 `prepare/manhattan.py` 里重复的 `highlight_groups`；
      - `plot_stacked` op 的 regional 输入移到 `_stacked_region_inputs`；
      - `region_genes`、`region_recombination` 移到 `sumstats/viz_data.py`，让 `mixins/viz.py` 回到基线行数以内。
  - 没做的：stacked 里各研究 lead 列表不同时，只有最上面的面板有图例。
- **合并基因轨道（6/6）**：`genes`（regional 的基因轨道）和 `feature_track`（`plot_track`、`plot_panels` 的 GTF/BED 轨道）共用 `layers/genes.py` 的 `draw_features`。
  - 分行：两者都用 `stack_genes` 加 `name_bp_per_char`（`prepare/region.py`），名字宽度计入占位，名字以可见部分为中心并夹紧在窗口内。ZNF800、SND1 的名字完整，GCC1、ARF5、FSCN3、PAX4 不再互压。
  - y 范围按点数（pt）拟合，顶行和底行的名字都留在面板内，外圈再留 0.2 行空白。stacked 底行名字不再被裁。
  - 名字带方向箭头，统一写成 `NAME →` / `← NAME`。名字颜色默认跟随基因颜色（高亮基因用高亮色）；`tracks.label_color` 改为可空，academic 设为 null。
  - 有外显子的基因画线加方框；没有外显子时，基因画线，`feature_track` 的 BED 区间画方框。
  - 面板高度：基因轨道的高度比例按"行数 × `genes.fontsize` × 2.8"算（`row_height_pt`），不再用固定的 `ASPECT_WITH_GENES`。region、stacked、panels 共用 `STUDY_ASPECT`。

**阶段 4 进展**

- **rg 半矩阵（1/8）**：`plot_rg` 的 `show_rg` 从 bool 改为 `"none"`、`"upper"`、`"all"`。
  - `"upper"`：上三角写 rg 数值，粗体、用色阶颜色；下三角照常画方块和星号。需要 `order`，保证两轴性状相同。对应 v4 的 `rganno="half"`。
  - `"all"`：每个非对角格只写数值，星号接在数值后面。对应 v4 的 `rganno="full"` 加 `nb`。
  - 数值颜色：取色阶颜色，越接近 0 越向 `labels.color` 靠拢，所以接近 0 的值不会因颜色太浅而看不清（v4 的 RdBu 在 0 附近是白字）。字号按格子大小缩小，保证数值不出格。
  - 星号规则：新参数 `stars`，是一组校正方法，按从宽到严排列，第 k 个通过的规则给 k 颗星。默认 `["none", "fdr", "bonferroni"]`，与之前相同；`[]` 表示不画星号。所有规则共用一个 `sig_level`。
  - `order` 现在同时定义两轴，矩阵为方阵。原来行取 `p1`、列取 `p2`，Height 只出现在行上。
  - 格子网格线恢复，新 style 键 `heatmap.grid_color`、`heatmap.grid_linewidth`、`heatmap.value_fontweight`。
  - `heatmap` 图层：方块上的文字自动在黑白之间切换（深色满格用白字），associations 热图也因此修复；星号下移到格子中心。
  - 没做的：v4 的多个 `sig_levels`、`fdr_method="by"`。缩小后的数值字号不在主题字号表里。

- **Sankey 语义配色（2/8）**：
  - 预设阶段用有序色阶（取 v4 的颜色），新 style 键 `sankey.maf_colors`（深蓝到浅蓝）、`sankey.p_colors`（红、橙、灰）、`sankey.beta_colors`（深紫到浅紫）。BETA 分档数与颜色数不同时，沿色阶插值。其他阶段按类别顺序取 `palette`。
  - 原来写死的常量改为 style 键：`sankey.link_alpha`、`sankey.node_width`、`sankey.node_gap`、`sankey.curvature`。节点色带之间加白线（`sankey.separator_color`、`sankey.separator_width`）。
  - 新参数：`stage_labels`、`colors`（按类别覆盖颜色）、`beta_bins`。`column_map` 不暴露，按 v5 的惯例先改列名。没有 `title`。
  - 修复 `color_by="source"` 时节点和流颜色对不上：`source`、`target` 模式下，每个节点画一条自己颜色的色带。
  - 顺带修复：
    - 节点原来按类别名的字母序排列（P 阶段成了 Non-significant、P<5e-6、P<5e-8），改为预设顺序，第一个在最上面；
    - 流按去向和来源的位置堆叠，交叉更少；
    - BETA 分档的阈值从大到小覆盖，导致最高档 `|BETA|>0.3` 永远不会出现，已改正。

- **Forest（3/8）**：方块面积按权重、合并估计虚线、表头和描边在阶段 1 已完成。这次补上可调项，新 style 键：
  - `forest.study_color`、`forest.summary_color`：研究方块和合并菱形的颜色，null 表示取 palette 前两色；
  - `forest.table_width`：右侧文本列相对作图列的宽度；
  - `forest.decimals`：文本列的小数位数。

  没做的：随机效应合并、按研究单独着色。
- **Trumpet（4/8）**：
  - 标签按 v4 排成两排：正效应在喇叭口上方，负效应在下方，竖排或按 `labels.rotation` 斜排，肘形引线连回点。坐标轴为两排标签各留一条带，y 刻度只留在数据范围内；有标签时图例移到右侧，从上方标签带下面开始依次排列。
  - 默认每个 locus（`highlight_window_kb`）只标效应最大的一个。`anno_max_maf`、`anno_min_effect` 对应 v4 的 `anno_x`、`anno_y`，只标稀有且效应大的点；`anno="GENENAME"` 配合 `build` 可用。
  - 新增 `hue`（分类列着色，带图例）、`size`（数值列按面积缩放，带图例）、`xlim`、`ylim`。x 轴默认从最小 MAF 所在的数量级开始，左端不再大片留白。
  - `labels` 图层新增 `below=True`，标签排在点的下方。

  没做的：`xscale`、`or_to_rr`、`yscale_factor`、`title`、`xlabel`/`ylabel`、`xticks`；v4 的 repel；功效曲线网格（另列）。
- **Phenogram（5/8）**：
  - `plot_phenogram` 新增 `shape`、`color` 两个参数（对应 v4 的 `anno_shape`、`anno_color`），形状和颜色分别编码两列；`group` 仍表示一列同时决定形状和颜色。每个位点按（形状，颜色）组合各画一个标记。
  - 两列不同时，图例分 Shape、Color 两行，Shape 行的标记用 `phenogram.legend_color` 着色；同一列时仍是一行。
  - 新 style 键：`phenogram.fontweight`；`phenogram.halo_width`、`phenogram.halo_color`（标签白色光晕，默认 1.5pt）；`phenogram.marker_edgecolor`、`phenogram.marker_edgewidth`（标记描边，原来写死为 0）。
  - 内部：`phenogram_hits` 输出 `shape_index`、`color_index`，block 的 `groups` 改为（形状，颜色）对。

  没做的：标签值缺失时回退到 rsID 或 Chr:POS（X2）；连线箭头；逐个标签覆盖样式。另外 academic 的 `phenogram.line_color` 与 `phenogram.colors` 第二色相同（#D55E00），颜色编码时第二类标记和位点线同色，以后可考虑改线色。

- **gwheatmap（6/8）**：
  - 新增 −log10(P) 点大小图例，放在 Cis/Trans 图例下方。点面积按值线性增长，从 `scatter.size` 到新键 `scatter.size_max`（academic 6pt，presentation 10pt）；原来按直径线性、上限借用 `highlight.lead_size`（5pt），大小差别几乎看不出。
  - 图例的示例值取整：在数值范围内等距取三个，按间距的数量级取整（如 7.3–90 给出 10、50、90）。
  - 单栏宽度下染色体刻度标签会挤在一起，现在逐个检查，碰到前一个的就不写。
  - `layers/scatter.py` 新增 `area_sizes` 和 `size_legend`，trumpet 的 `size=` 也改用它们。

  没做的：顶部密度 / 曼哈顿面板 `add_b`（v4 默认关闭）。~~Manhattan 等其他全基因组图的染色体刻度没有做同样的稀疏处理。~~（复核：`GenomeCoord.decorate` 早已用 `_visible_labels` 稀疏，单栏 Manhattan 显示 1、3、5…X。）

- **Arc（7/8）**：
  - `score_col` 默认 `"auto"`：BEDPE 的 `score` 列是数值时自动按它着色（同 v4）；`None` 或 `"none"` 关闭。panels 布局里 `arcs` 图层的 `score:` 同样默认自动。用到的列记在表的 `attrs["score_col"]`，日志会写出来。
  - 色条不再压住弧：在弧上方加一条带放色条，名字写在色条左边，刻度最多三个。带高按点数计算，最多占面板一半。

  没做的：色条位置和宽度不可调（常量）。

- **Credible sets（8/8）**：
  - 每个 credible set 用不同形状（新 style 节 `credible_sets.markers`：o ^ s D v P），颜色仍按 palette，灰度打印也能区分；集合标记加白色细描边（`credible_sets.edgecolor`、`credible_sets.edgewidth`）。不在任何集合的点用 `ld.missing_color` 和 `credible_sets.other_marker`。
  - 图例不再压住右上角的点：`plot_pipcs` 单图时放在坐标轴上方一行（同 LD 图例）；stacked / panels 里的 PIP 面板放在面板右侧，避免撞上上一个面板。`draw_pipcs(legend=)` 取 "above" / "right" / None。

  没做的：v4 非 CS 点是灰色 X，v5 保留灰色圆点（`credible_sets.other_marker` 可改）。

阶段 4 全部完成。

**阶段 5 进展（第二轮"便宜且明显"）**

- **`CHR:POS` 标签**：`chr_pos` 把 23/24/25 写成 X/Y/MT（按物种的染色体表），所有用 `anno="CHR:POS"` 或缺失回退为 Chr:POS 的标签都受益。
- **Phenogram**：标签值缺失时回退为 `CHR:POS`（与其他图相同），不再只画一个没有文字的点。academic 的 `phenogram.line_color` 改为暗红 #B2182B，不再与第二个标记色 #D55E00 相同。文档的 phenogram 图片已重新生成。
- **Effect**：EAF 侧栏固定为 0–1，条形长度可以跨图比较。presentation 主题下 QQ 最右点被裁的问题复核过，阶段 2 的 x 轴余量已解决。
- **染色体刻度稀疏**：复核 Manhattan 等全基因组图已在 `GenomeCoord` 里稀疏，无需改动。
- **`ld_links`**：保留图层，接入 v4 式 `ld_link` 需要成对 LD 的 prepare，移到需要设计的部分。
- **Panels**：ld_block 面板自带 r² 色条（右下空角）；不写 `height_ratio` 时三角面板默认 3、轨道 1，panels.png 的 LD 三角不再被压扁。
- **compare_effect**：两轴最多 5 个刻度，单栏宽度下 −0.125 这类标签不再重叠；回归文字的负数用真减号，−0.00 写成 0.00。文档图片重新生成（图例 P 显示为 5×10⁻⁸）。

**需要设计的大块**
- 通用标签排布（避让、引线、按对角线或方向分组），统一给 region、trumpet、phenogram、compare_effect 使用（X1）。
- 选标参数集：`anno_set`、`anno_alias`、`anno=True`、`max_rows`、按面板设置（X2，以及 Miami、stacked 的按面板参数）。
- ~~y 轴截断：`cut`、`skip`，加锯齿断轴。~~（阶段 3 已完成，见上文。）
- ~~多 lead 区域图和 stacked 的多参考变异 LD。~~（阶段 3 已完成，见上文。）
- ~~rg 半矩阵模式；Sankey 语义配色。~~（阶段 4 已完成。scatter 大小分档已在阶段 2 完成。）
- 决定 `plot_lead_overlap` 和 `gl.scatter` 是否需要 v5 替代；如果不做，记入 FUTURE_PLAN.md。

## 7. 根因与架构调整

### 根因

重写时，每个图各写一个函数。v4 中几张图共享的能力（标注、截断、按面板参数），在 v5 被每张图各自重写成最简版。具体表现：

- **标签。** 只有 Manhattan 有避让，region、trumpet、phenogram、compare_effect 都是固定偏移。`prepare/label_positions.py` 的 `spread_positions` 和 `spread_intervals` 已经写好，但只有 `layers/labels.py` 和 `prepare/phenogram.py` 在用。
- **写死的常量。** 很多绘图常量写在 `plots/` 里，没有放进 style：图例位置、功效网格、MAF 分箱、面板比例、Sankey 的透明度和曲率等。
- **schema 键没人读。** schema 里有些键，对应的图层并不读取，例如 `labels.arrow_style` 和 `labels.rotation` 对 region 的 `lead_labels` 不生效。
- **基因轨道有两套实现。** `layers/genes.py` 和 `layers/signal_track.py:feature_track` 各写了一份，只有前者做了边界夹紧和避让。

### 架构：不改方向，补共享组件

prepare → layers → layout 和"一个 op 对应一个图"都保留，不回到 v4 那种 `mode` 加多态参数的做法。需要补的是下面这些。

1. **通用标签图层。** 在 `layers/labels.py` 上扩展几种排布方式：
   - 上方横排（Manhattan、Miami）；
   - 侧边竖排（region、trumpet、phenogram）；
   - 对角线两侧分组（compare_effect）。

   所有图都用这一个图层，读同一组 `labels.*` style，箭头、旋转、斜体、边界约束只实现一处。对应第 0 节的 X1 和 X8。
2. **统一的选标函数，放在 prepare 层。** 形如 `select_labels(df, anno, anno_set, anno_alias, max_rows, sig_level)`，返回一张标签表，截断时写日志。
   - 参数保持显式、单一类型，不恢复 `anno=True/列名` 那种多态。
   - Chr:POS 标签用伪列名 `anno="CHR:POS"` 表示。

   对应 X2。
3. **y 轴坐标对象。** `coords.Coordinate` 协议现在只管 x 轴。新增 y 轴对应的对象，支持线性、`cut`、`skip` 三种变换：
   - 散点、阈值线、标签、高亮图层都经它换算坐标；
   - 由它画锯齿断轴和刻度。

   这是唯一需要扩展核心协议的地方。
4. **按面板设参数。** stacked 已经用面板条目字典描述每个面板（`panels/kinds.py`）。`plot_miami` 和 `plot_stacked` 增加按研究分组的参数，例如 `per_study={"BMI": {...}}`，再转成面板条目。不用 v4 的 `1`/`2` 后缀。
5. **多 lead 的数据模型。** `prepare/region.py` 的 LD 表改为每个 lead 一列，并给每个变异分配所属的 lead；`layers/ld.py` 的着色和图例按 lead 分组。stacked 的多参考变异 LD 走同一条路径。
6. **合并基因轨道。** `genes` 和 `feature_track` 合并为一个图层，只保留一份夹紧和避让逻辑。

**规矩：绘图常量一律进 style schema。** 配一个测试做双向检查：

- schema 中的每个键至少被一个图层读取；
- 图层读取的每个键都在 schema 中。

还要做两件事：

- **补 schema 键。** 点大小分档、`scatter.edgecolor` 等目前没有对应的键。
- **默认画幅按图种类定。** 全基因组图默认 double。

### 修复顺序

| 阶段 | 内容 | 规模 |
|---|---|---|
| 1 | 第 6 节"便宜且明显"的 8 条 bug 和接线遗漏 | 小，每条改一处 |
| 2 | academic 调默认值：描边、点大小分档、lead 线、重组率 0–100、标签上限 40 加斜体、图例位置用 `best`。classic 补全 v4 细节。以 v4 对照图做视觉回归 | 小到中，主要改主题 yaml |
| 3 | 共享组件依次做：标签图层 → 选标函数 → 按面板参数 → y 轴截断 → 多 lead → 合并基因轨道。每块单独提交 | 中到大 |
| 4 | 单图功能：rg 半矩阵、Sankey 语义配色、forest、trumpet 标签、phenogram 双编码、gwheatmap 大小图例、arc、credible sets | 中，依赖阶段 3 的标签部分 |
| 5 | 第二轮"便宜且明显" | 小（已完成） |
| 6 | 面板核心扩展，见下文"阶段 6" | 中到大 |
| — | D 类重做（2026-11-18 决定）：`gl.plot_scatter`、`plot_lead_overlap`（UpSet，按位点合并 lead）、stacked 逐面板 m/mqq、AlphaGenome panel kind。后两项依赖阶段 6 | 中 |

阶段 3 之前，先把这次 v4/v5 的成对渲染固化成可重复运行的对照脚本，例如放在 `examples/7_visualization/` 或 `test/viz/` 下，作为后续视觉回归的基准。

### 阶段 6：面板核心（核心设计，2026-11-18 定）

**规则**：所有组图（多于一个 Axes 的图）都走面板核心（`viz/layout/` 的 `Panel` + `LayerCall` + `compose`，kind 在 `viz/panels`），任何 plot 不再自己用 `make_figure` 拼网格。见 ARCHITECTURE.md §3 L3 viz 规则 8。

**现在不合规的组图**：`plot_mqq`（Manhattan + QQ）、`plot_effect`（侧栏共用 y）、`plot_forest`（图 + 文字表）、`plot_af_comparison`（散点 + 直方图）、`plot_phenogram`（按染色体分行）。

**核心要补的能力**（按依赖顺序）：
1. **二维网格。** 由一列（`Stack`）扩展为行 × 列：每列共用 x 坐标，每行可选共用 y 范围；格子可以空，也可以跨列。`Stack` 保留为单列的特例，现有调用不变。
2. **行坐标。** 除了 `GenomeCoord`、`RegionCoord`，再加一个按类别排行的坐标（变异、研究），供 effect、forest、effect_multi 共用 y。
3. **面板尺寸约定。** 面板声明自己的偏好（固定宽高比，如 QQ 方形、LD 三角；或按内容算，如基因轨道行数），由网格统一求整张图的尺寸，取代各 plot 里的 `ASPECT`、`WIDTH_RATIOS` 常量。
4. **面板装饰进核心。** 面板标题、x/y 轴标题（即 X5）、图例位置（上方一行 / 右侧）、色条位置（arc、r²）、panel 字母，由核心统一处理并互相避让；不再由各 plot 临时处理（如 `_arc_colorbar`、`_r2_colorbar`、credible sets 的 legend 参数）。
5. **单图都提供面板。** 每个 plot 拆成 prepare → `draw_x(ax, prepared, style)` / 面板工厂 → 一层薄的 figure 包装（单图也走 1×1 网格）。这样 QQ、PIP、compare_effect、forest 都能作为别的图的格子。
6. **kind 登记表统一。** kind 可以产出多个面板；每个图层加载器自动生成同名 kind（带默认高度比）；单图面板也登记成 kind（`qq`、`effect`、`forest`…），YAML 可以拼任意组合。

**迁移顺序**（每步单独提交；每次迁移用 `render_all` 渲染，与迁移前逐像素比较，有差异要说明原因）：
1. 核心：二维网格 + 行共用 y（能力 1）。
2. `plot_mqq` 迁到网格，要求像素一致。
3. stacked 逐面板 m/mqq（D 类第 3 项）。
4. kind 产出多个面板 + 图层加载器即 kind（能力 6 前半）→ AlphaGenome kind（D 类第 4 项），同时解决 C 类"字典式 kind 不全"。
5. 面板装饰（能力 4），同时解决 X5 标题和轴标题入口。
6. 行坐标 + 尺寸约定（能力 2、3）→ 迁移 effect、forest、compare_af。
7. 单图面板化（能力 5），逐图迁移。
8. phenogram 最后评估：它的行是各自的染色体坐标、共用 Mb 比例，若硬套网格得不偿失，可作为记录在案的例外。


**阶段 6 进展**
- **第 1、2 步（二维网格 + MQQ）**：`layout/compose.py` 新增 `Grid`（行 × 列，格子可空）、`Column`（列的 x 坐标、宽度比、哪个面板带刻度）和 `compose_grid`。同一列共用 x，只在有坐标的列上画刻度和竖线，y 轴标题按列对齐，面板字母按行编号。`Stack` / `compose` 改为单列 `Grid` 的特例，调用方不变。一行里共用 y 范围由搭面板的 plot 传同一个 `YAxis` 实现（MQQ 就是这样），核心不用 matplotlib 的 `sharey`，以免断轴的刻度格式串到 QQ 上。不做跨列格子：跨列会让同一列的 x 宽度不一致、位置对不齐。`plot_mqq` 改为一行两格（`manhattan_panel` + 新的 `qq_panel`），删掉自己拼网格的代码。`render_all` 的全部 39 张文档图片与迁移前逐字节一致。
- **第 3 步（stacked 逐面板 m/mqq）**：`Panel.side` 是放在旁边的面板，`compose` 遇到带 side 的面板就加一列较窄的副列（`SIDE_WIDTH_RATIOS` 3:1、`SIDE_WSPACE`，取自原 MQQ），没有 side 的行留空，主列宽度不变。副列共用 x 时只在最下面的面板写刻度和标题。`plot_mqq` 改为"带 QQ side 的 Manhattan 面板"。QQ 代码移到 `viz/panels/qq.py`（与 `panels/association.py` 对应），`plot_qq` 也走面板核心。`association` kind 新增 `qq`：每行的 Manhattan 和 QQ 用同一个 `YAxis`；整列 QQ 的 x 取所有研究里最大的期望值（画时读取）。`plot_stacked(qq=...)`、`per_study` 的 `qq`、YAML `qq: true` 都走这一条路径。新增文档图 stacked_genome_qq.png；其余图片逐字节不变。
- **第 4 步（kind 多面板、图层即 kind、AlphaGenome）**：kind 的构建函数可以返回多个面板，`build_stack` 依次展开。api 层：layout 里 `kind:` 写图层名时，转成只有这一层的面板（高度比默认值同 layers 面板：三角 3，其余 1），`list_panel_kinds` 同时列出两类。新 kind `alphagenome`（`viz/panels/alphagenome.py`）：
  - TrackBundle 每条轨道一个信号面板；
  - OverlayBundle 的 REF/ALT 叠在同一轴（带图例），默认再加一个 ALT − REF 面板，两者都画变异竖线；
  - ContactBundle 每个图一个三角（高度比 3）；JunctionBundle 每条链一个弧面板。
  - y 标题横排，最多三行：biosample、ontology CURIE、assay（逻辑取自 v4 `_default_ag_ylabel`）。
  - `tracks`、`difference`、`strand` 选择内容；layout 里写 `ag_spec:` 时由 api 层取回 bundle。
  - 为了分层，`contact_matrix` 移到 `prepare/tracks.py`，`TRIANGLE_RATIO` 移到 `layout/panel.py`。
  - 没做：sashimi 线宽按 junction 值编码；junction 弧的色条没有标题（沿用 arcs 图层）。
- **第 5 步上半（X5 标题和轴标题）**：所有 26 个出图 op 都加了 `title`、`xlabel`、`ylabel`，画完后统一交给 `layout/titles.py` 的 `label_figure`：
  - `title` 放在所有已画内容（含面板上方的标签）之上，左边与最左的文字对齐，字号 `font.title_size`；
  - `xlabel` 换掉主面板上显示的 x 标题；
  - `ylabel` 换掉每个有 y 标题的主面板的标题，多行标题（研究名 + −log10(P)）只换最后一行，研究名保留；基因轨道等没有 y 标题的面板不加。
  - 主面板 = 网格第一列（`compose_grid` 记在 `fig._gwaslab_primary`），不走网格的图取第一个轴。副列（MQQ 的 QQ）保留自己的标题。
  - 不给参数时图片逐字节不变。v4 的 `mtitle`、`qtitle` 和单独的字号、pad 参数没有沿用：字号走主题，面板标题等第 5 步下半。
  - `sumstats.mixins.viz` 模块和多研究 `plot_stacked` 因每个 op 多 9 行（3 个参数 + 6 行文档）超过结构基线，基线只改了这两项。
- **第 5 步下半（图例、色条进核心）**：新增 `layout/keys.py`。面板把图例和色条列为 `Panel.keys`（`Key`：怎么画 + 想要的位置），核心在所有面板、刻度、面板字母画完后统一放：
  - 位置四种：`above`（轴上方一行）、`right`（右边外侧）、`top`（抬高 y 上限在轴内顶部留一条，arc 分值色条）、`corner`（轴内右下角，LD 三角旁的 r² 色条）；
  - 互相避让：想放 `above` 的 key，若同一列上方还有面板，改放 `right`；同一 `group` 的 key 整张图只画第一个；
  - 迁过来的：`plot_panels` 的 arc 色条和 r² 色条（`layer_keys`），credible sets 图例（`pip_legend`；`pip_panel` 不再有 `legend` 参数，由位置决定：顶上一行，其他放右边）。
  - 行为变化只有一处：layout 里 PIP 面板在最上面时，图例从右边改为上方一行（同 `plot_pipcs`）。
  - 已迁：区域图的 r² 图例。带框色条（和 markers）是 regional 面板的 key（`r2_key`，slot `above`）；上方有别的面板时不放右边（右边是重组率轴），而是放进面板顶部的一条带里（Key 新增 `fallback`，这里是 `top`，靠抬高 y 上限腾出空间）。"只画一次"仍由 kinds 判断。`ld.legend: colorbar` 且单 lead 时仍由 `draw_region_panel` 画在面板内右上角，因为它要在画点时就按图例留顶部空间。
- **复杂示例（docs/ComplexFigures.md，`examples/7_visualization/complex.py`）**：六张组合图：两个 lead + PIP + 基因；两研究区域 + PIP；全基因组逐研究选项（BMI 标注、Height 配 QQ、断轴）；调控背景（信号、染色质状态、带分值色条的环）；AlphaGenome（REF/ALT、ALT − REF、DNase、接触图）；presentation 主题加自定义标题。PIP、染色质、ATAC、环、AlphaGenome 数据是固定种子生成的示意数据，页面上写明了。
  - 已修：只有顶行面板带标签时，行间距不再按标签高度留（顶行标签在上边距里）。原来全基因组 stacked 给 BMI 加 GENENAME 后，BMI 和 Height 之间空出一大块。
  - 发现未修：
    - **[已修复] PIP 颜色和 lead 颜色对不上。** 多 lead 时 lead 用 `ld.multi_colors`（第一个橙、第二个蓝），credible set 用 `palette`（#1 蓝、#2 橙），同一个信号在上下两个面板颜色相反。credible set 和 lead 的对应关系目前不知道，要按位置配对。（credible set 按位置配对 lead：取每个 set 的最高 PIP 变异，与 lead 由近到远配对，每个 set、每个 lead 只用一次，距离不超过 250 kb；配上的 set 用该 lead 的颜色和形状（`ld.multi_colors`、`ld.multi_markers`）。lead 在画 PIP 面板时才读取，所以和面板顺序无关。单 lead 时不变。）
    - **[中] 宽区域的 LD 三角不可读。** 550 kb 里几千个变异，顶部连线成了一堵灰墙，三角几乎全是浅色。v4 同样问题；可以按 MAF / 位置抽稀，或限制最多变异数。complex_finemap 因此没放 LD 三角。
    - **[已修复] 接触图没有色条。** `contact_map` 面板没有 key，看不出数值范围；可以像 r² 一样放 `corner` key。（`layer_keys` 给 contact_map 加一个 `corner` 色条：`contact.cmap`，矩阵最小值到最大值，3 个刻度。）
    - **[已修复] 单栏图的 r² 刻度值挤在一起。** 带框色条宽度固定为面板的 36%，单栏（89 mm）加 NA 格时，"0.2 0.4 0.6 0.8" 连成一串。（每格至少 2.6 个字宽，面板窄时色条向左加长，右端不动；测试检查刻度值互不重叠。）
    - **[已做] Gallery 覆盖全部图种。** `examples/7_visualization/gallery.yaml` 列出每张图（分区、函数、代码片段、指南链接、用到的面板种类和图层），`gallery.py page` 由它生成 docs/Gallery.md，每张卡片可展开代码。`test/viz/test_gallery.py` 检查：26 个画图函数、全部面板种类和图层至少出现一次，每张图已渲染，docs 里每张图都在清单里，页面与清单一致。新增 `gallery_only.py` 补上 `plot_daf`、`plot_gwheatmap`、`plot_associations`、`plot_pipcs`、`plot_arc` 和 `ld_links` 图层的示例。`gallery.py review [REF]` 生成 build/gallery-review/index.html：与 REF 相比有变化的图新旧并排，其余为缩略图。
    - **[已修复，复核] gwheatmap 字号和图例太小。** 图例圆点和字只有正文的一半左右，双栏也一样。
    - **[已修复，复核] DAF 图的图例压在点上。** `|difference| ≤ 0.16` 放在左上角，正好是数据最密的地方。
    - **[低] 染色质状态没有图例。** 15 种状态颜色没有说明。
    - **[已修复] 多 lead 的 r² 图例容易看混。** 旧的网格把 lead 的形状和名字放在色阶左边的框外，形状和它那条色阶的对应不明显。（`ld.legend: bars`，单 lead 和多 lead 同一版式：每个 lead 一条带框的色条，框的左端是一格 lead 的形状，后面是 5 格 r² 色阶，ID 写在框左边；r² 值和短 tick 只在最下面一条的分档边界上；有变异缺 r² 时，最下面一条右边加一格灰色"NA"。单 lead 默认也改用这一版式，`markers`、`colorbar` 仍可选。）（补记，L3 复核：单 lead 的默认后来改回 `colorbar`（`gwaslab.yaml` 的 `ld.legend: colorbar`，位置由 `colorbar.position` 决定，默认在面板上方右对齐）；多 lead 仍是每个 lead 一条带框色条。三种模式都是 key `r2`：`legend.hide: [r2]` 和 `legend.position: none` 会去掉它，`find_keys` 能找到它。）
    - **[已修复] 区域图颜色改回 v4。** academic 的 r² 五档改为深蓝、浅蓝、绿、橙、红，缺 r² 为浅灰，单 lead 为红色三角；多 lead 的颜色和形状用 v4 的 `region_ld_colors_m` 和 `region_marker_shapes`；基因为深蓝，含 lead 的基因为红色。多 lead 时含 lead 的基因用该 lead 的颜色，一个基因含两个 lead 时用 P 最小的那个（`gene_leads`）；其他 lead 的竖线照样穿过基因。注意 v4 的绿和红对色盲读者不友好，academic 其他部分仍是 Okabe–Ito。

**阶段 7 进展（2026-11-25）**

本轮按架构分三类处理：多 Axes 的图一律迁到面板核心；"怎么画"的缺口做成 style 键（ARCHITECTURE §3 viz 规则 4、5），不加 op 参数；需要改数据的 v4 选项不在绘图里做。

- **面板核心（阶段 6 第 6、7 步）**：
  - 新增行坐标 `coords/category.py` 的 `CategoryCoord`（类别行的 y 位置、名字、范围、字重）。`Grid.row_coords` 让同一行的面板共用 y：第一个面板写类别名，其余不画 y 轴。
  - `Column.shared=False`：一列里互不相关的面板（每个协变量一张直方图）各用自己的 x。
  - 迁到网格：`plot_effect` / `plot_effect_multi`（效应 + EAF/SNPR2 侧栏共用变异行）、`plot_forest`（估计 + 文字列共用研究行）、`plot_compare_af` / `plot_daf`（散点 + 直方图）、`plots/phenotype.py` 的 PC 散点和协变量分布。现在只有 phenogram 还自己拼网格：它每行是各自染色体的坐标，按第 8 步记为例外。
  - `Panel.heading`：面板左上角的标题，与 y 轴标题分开；`plot_panels` 的 YAML 写 `heading:`（kind 展开成多个面板时放在第一个上）。对应 2 节"面板标题"。
  - 面板尺寸约定（能力 3）没做，各图仍用自己的 aspect。（阶段 7 已做，见下。）
- **新 style 键**：
  - `thresholds.extra_levels`、`extra_color`、`extra_linestyle`：全基因组面板上的附加 P 值线（v4 `additional_line`），Manhattan、MQQ、Miami、stacked 都生效。
  - `miami.shared_ylim`：false 时两半各按自己的研究定 y 范围（默认 true，保持阶段 3 的对称做法）。
  - `figure.side_ratio`、`figure.side_wspace`：MQQ 和 stacked QQ 的主副列宽度比和间距（原常量 `SIDE_WIDTH_RATIOS`、`SIDE_WSPACE`）。
  - `qq.maf_edges`：分层 QQ 的 MAF 分箱（原写死的 `MAF_BINS`），颜色仍是 `qq.maf_colors`。
  - `density.mean_line`、`median_line`、`color_by_density`、`levels`：SNP density 的均值 / 中位数线和按密度分级着色。
  - `ld_block.max_variants`（默认 400，均匀抽稀，保留高亮变异）、`cell_values`、`value_fontsize`、`labels`（`none` / `highlight` / `all`）：宽区域 LD 三角、格内 r²、变异名。抽稀在 `prepare/ld_block.thin_ld_block`。
  - `regression.text`：`full` / `r` / `r2` / `none`（compare_effect 的回归文字）。
  - `heatmap.vmin`、`vmax`、`value_decimals`：associations 热图的色阶范围和小数位。
  - `chromatin.state_names`：染色质状态图例（`plot_panels` 的 chromatin 面板在右侧加图例）。
- **D 类重做**：`gl.plot_scatter`（任意两列，可选误差棒、回归、y = x、hue）和 `SumstatsMulti.plot_lead_overlap`（UpSet：各研究 lead 在 `window_kb` 内合并为一个位点；新图层 `upset_matrix`）。`common/extras.py` 不再登记 matplotlib-venn。Gallery、EffectSize.md、MiamiPlot.md 已加示例。

- **LD link**：`ld.links`（默认关）、`ld.link_threshold`（默认 0.2）。`prepare/region.ld_link_pairs` 按 `LEAD_GROUP` 把 r² ≥ 阈值的变异连到各自的 lead，regional 面板在散点之下画 `ld_links` 图层。gallery 的 ld_links 示例改用这个 key。
- **Effect 排序和分组**：`plot_effect` / `plot_effect_multi` 加 `order`（`position` / `given` / `effect` / `p`）和 `group`（按列分块，块标题加粗）。实现在 `prepare/effect.effect_rows`，标题行进 `CategoryCoord`。

决定不做（原因）：
- compare_effect 的 OR 模式：绘图不改数据，先用 `fill_data` 从 OR 得到 BETA。
- DAF 返回离群变异表：绘图 op 只返回 Figure；离群变异用 `filter_value` 按差值筛出。
- compare_effect 的 `anno_min`、`anno_diff`、`anno_het`：用 `anno_set` 传要标的变异，不再加过滤参数。
- `pinpoint`、`highlight_lim`：多组高亮已各自取色。
- `cut_log`、`ylabels`、`ystep`、`chrpad`、`use_rank`、`xtick_chr_dict`、`show_ld_score`、`region_grid`、`region_step`、sashimi 线宽：低优先级，暂不做。
- stacked 的染色质入口：用 `plot_panels` 组装。
- QQ 的 λ 是否含 X/Y/MT：这是统计口径，不是画法，保持现状（排除）。

- **Effect 映射**：`plot_effect` 加 `hue`、`size`、`shape`，`plot_effect_multi` 加 `size`、`shape`（颜色是研究）。形状轮换新键 `errorbar.markers`，面积用 `area_sizes`（`scatter.size` 到 `scatter.size_max`）；每种映射一个 key。合并后才加到 `SumstatsMulti.data` 的列按 SNPID 映射回来。
- **gwheatmap 顶部面板**（v4 `add_b`）：`plot_gwheatmap(manhattan=True)` 在热图上方加同一批关联的曼哈顿面板，与热图共用基因组 x；高度为热图的 `gwheatmap.top_ratio`（默认 0.3）。图改由 `compose_grid` 组装，单面板输出与之前逐字节相同。Gallery 的 gwheatmap_full 示例打开了它。
- **面板尺寸约定（能力 3）**：`Panel.aspect` 声明面板高 / 宽。网格未给 `aspect` 且每行都有声明时，`panel_sizes` 取每行 max(aspect × 列宽份额) 作行高，整图 aspect 为各行之和。qqplot、susie_diagnostic、manhattan、credible_sets、snp_density、miami（每半 0.3）改为声明面板尺寸，渲染与改前逐字节相同。按内容算高度的图（region 基因轨道、forest、effect 行数）仍自己算 aspect。
- **低优先级视觉复核**：DAF 的图例已在坐标轴上方，gwheatmap 的 key 字号已与刻度一致，两项关闭。

决定不做（补充）：
- Effect 的 `rename_dic`：用 `label=` 指定一列做行名。

## 附：对照素材

素材放在会话临时目录 `scratchpad/`，重启后可能被清空：
- `v4img/`、`v5img/`：同数据的成对渲染图。
- `extra/`：补充对照，包括 v4 多 lead、arc、credible sets、gwheatmap、DAF，以及 v4 官方 stacked 示例。
- 渲染脚本：`render_v4.py`。

v4 power_x 和 v4 stacked 没能渲染出来：前者是 v4 自身 bug，后者是 VCF 参数问题；stacked 改用 main 分支文档里的示例图做对照。
