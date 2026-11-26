# L0 检查记录（2026-11-26）

逐层检查（计划已删除，见 [REVIEW_OPEN.md](REVIEW_OPEN.md)）的 L0：`algorithm/`、`schema/`、`common/` 与 31 个计算页、ARCHITECTURE.md 和测试三方对照。
五个只读审阅（计算页分四组，schema/common 一组）加上 4 个已知 xfail。每条标明处理：

- **已修**：本层修掉，附测试。
- **待确认**：会改变已有公开结果，等维护者决定。
- **转 Lx**：问题在更高层的代码里，到那一层处理。

## 已确认并修复（维护者决定）

| 问题 | 处理 |
|---|---|
| λGC 三套实现结果不同：Z=[1,3] 时 P 路线 4.339、QQ 标签 10.445，正确值 10.99；`level=0.9` 只改分母；MLOG10P=400 得 ∞ | 已修。所有路线先转 χ²，取观测 χ² 的 `level` 分位数除以零分布同一分位数；MLOG10P 走对数尾部；QQ 标签调用同一函数；日志改为 "at quantile {level}" |
| SE ≤ 0 时 Z 为 +∞ 或符号反转 | 已修。SE 非有限正数时 Z、P、MLOG10P 为缺失 |

## 计算页

### z-p-chi-square
- 转 L2：`betap_to_se` 在 P=0 时得 SE=0（待确认：改为缺失）。
- 转 L2：`fill_data(cols=["MLOG10P"])` 顺带写出没要的 Z 列（qc/fill.py:404）。
- 转 L2：`fill_p` 把 DOF `astype(int)`，缺失 DOF 报错，DOF=1.5 截成 1；MLOG10P 路线不截断（qc/fill.py:241, 461）。
- 转 L2：`test/qc/test_fill.py` 多处只查范围或符号；DOF≠1 未测。
- 缺测试：`CHISQ=1600, DOF=2` 得 ∞ MLOG10P；`check_data_consistency` 把下溢的 P=0 报为不一致。

### genomic-inflation
- 已修：见上。
- 转 L4：`test/sumstats/test_sumstats.py:108/130` 两个同名 `test_get_gc_lambda_value`，后者遮蔽前者，只查类型。
- 缺测试（L2）：`get_gc` 自动选列顺序、`include_xymt`。

### effective-sample-size
- 转 L4：`test_sumstats.py:119` 只查列存在；`get_ess(value=...)` 与零计数未测。

### allele-frequency
- 转 L2：`fill_eaf`（qc/fill.py:115-155）无测试；`check_af` 只查列存在。
- 待确认：`eaf_to_maf` 不校验范围，EAF=1.2 得 MAF=−0.2（改为缺失？）。

### hardy-weinberg
- 缺测试（L1/L2）：`HWE_P` 的读入、`check_sanity` 和过滤行为没有任何测试；页面说法经脚本确认成立。

### statistical-power
- 弱测试：`test_power.py` 的 genotype-RR 和 Zhang–Yu 路线只和自身存下的基线比；页面例子 RR=1.2 → 0.809320 未测。审阅者用独立公式复现了 0.80932、0.86553、0.11521。
- 文档不符：`power.py:241` 定量性状 NCP 引用 Skol et al. (2006)（两阶段病例对照设计）。

### heritability-scale
- 文档不符：`api/ops.py:204` 写 "One-sided P"，代码用 |z|（双侧）；页面和核心 docstring 正确。
- 缺陷：`h2_obs_to_liab` 只有一个患病率为 NaN 时返回 NaN 而不报错；`h2_se_to_p(0.2, 0.0)` 抛 ZeroDivisionError。
- 缺测试：`h2_se_to_p`、`h2_obs_to_liab` 的 SE 输出、两个 NaN 时返回标量、`ValueError` 分支。

### per-snp-r2
- 测错模块：`test_two_sample_mr_core.py:32-40` 测的是 `mr_r2_from_bsen`（N−2），不是 `per_snp_r2_from_se`（N）。`per_snp_r2_*`、mode "b"、adjusted、F、单态返回 NaN 都没测。
- 待确认：二分类 R² 卡片挂在 `population_allele_frequency` 上，实际在 `ops/h2.py:112-113` 用 V_G=β²p(1−p)（TwoSampleMR 约定，无因子 2），却引用 Lee et al. (2012)（2p(1−p)β²）。
- 转 L2：`adjusted=True` 缺 N 时抛裸 `KeyError`，不是 `InputError`。

### meta-analysis
- 转 L2（崩溃）：`ops/meta.py:137-138` 把 N 强转 Int64，非整数 N（有效样本量常见）使整个 meta 抛 TypeError。
- 弱测试：页面例子只在 `algorithm.heterogeneity.meta` 上验证，不是 `meta_analyze_multi`；`TestMetaAnalyzeMulti` 多数断言在 `if len(...)>0` 后且只查范围；METAL 对照只跑本机二进制，没有存档输出。

### mr-mega
- 文档不符：系数 SE 按残差加权平方和/(K−p) 缩放且没有下限 1，页面没写；完美拟合时截距 SE≈4.8e-17，`Z=BETA/SE` 约 1e15，而 `P` 是联合检验，两列不一致。
- 文档不符：输入以 float32 存储（为对齐 v0.2），精度约 1e-7，页面没说。
- 缺测试：页面例子（截距 0.20、斜率 0.10）。

### two-sample-mr
- 缺测试：页面例子（−0.40、0.08、5.7330e-7）、等位基因整体反转不变；MR-Egger 暴露无变异、中位数/众数法工具变量少于 3 时返回空结果的两条路径。

### smr-heidi
- 文档不符：`heidi_p` 最后的正态尾部用 Abramowitz–Stegun 26.2.17 近似（与 SMR 1.4.3 一致），docstring 没说；z=10 时相对误差 2%。
- 缺测试：`_weighted_chi2_sf` 鞍点分支只经 SMR 金标准间接覆盖。

### winners-curse
- 缺陷：数组 `beta` 配标量 `se` 时抛 IndexError，docstring 允许每个参数各自是标量或数组。
- 缺测试：页面例子 0.228284；`sig_level=1e-20` 报错。转 L2：选中 lead 的 SE 为 NaN 时 `get_lead(wc_correction=True)` 整体中止。

### cojo
- 文档不符：沿用 GCTA 的主元规则（Cholesky 对角最大 > 30×最小，按频率缩放的协方差），会因等位基因频率差别大而拒绝不相关的条件集合；页面只说奇异或共线。
- 缺测试：`phenotype_variance` 中位数公式；GCTA 对照只跑本机二进制，没有存档输出。

### lead-variants-and-density
- 转 L2（缺陷）：`ops/density.py:40-41` 在转数值前按 POS 排序，字符串位置按字典序，计数错误。
- 缺陷：`density_summary.max_index` 索引的是去掉 NaN 后的数组（[nan,1,5] 得 1 而不是 2），测试只把 NaN 放在最大值之后；src 里没有调用者。
- 文档不符：`window.py` 说 `window_bp` 是"簇内最大距离"，实为相邻最大间隔；`window.py`、`signal.py` docstring 引用 v4 路径。
- 转 L2：无效位置在 signal 模式得 DENSITY 0、默认模式得 NA，没有文档和测试。

### abf-finemapping
- 缺测试：`make_credible_set`、`run_abf_finemapping` 只有冒烟调用；页面例子、0.8/0.95 可信集大小、严格越过规则未测。
- 转 L2：SE=0 或 BETA 为 NaN 时 PIP 静默为 NaN，其余位点重新归一化，没有报错或日志。

### colocalization
- 转 L3：`run_hyprcoloc` 无测试；`run_coloc_abf` 窗口为半开区间 `[POS−w, POS+w)`，没写也没测；页面暗示 `run_coloc_abf` 有后端选项，实际只有 `run_coloc_susie` 有；`test_finemapping_coloc.py:57-58` 的硬编码概率没注明来源。

### susie-finemapping
- 缺测试：纯度过滤（`min_abs_corr`）、去重、`n_purity` 抽样；无 N 拟合只查 PIP 不查可信集。
- 转 L3：`get_cs_lead` 的测试只有单变异可信集；选 lead 的 `sort_values` 不稳定。

### linkage-disequilibrium
- 文档不符：卡片 "Signed dosage correlation and squared LD" 指向只返回 r² 的 `ld_r2`；有符号 r 在 `ops/ld.py:_dosage_r`。
- 转 L3：`RSQ > ld_threshold` 等号、窗口下限 1、VCF 矩阵单态 NaN、翻转后负 r、页面例子都没测；`TestGetProxy*` 的断言都在 `if len(result)` 后面。

### ld-clumping
- 文档不符：页面例子说相距 1 kb、半径 1 kb 时第二个变异进 SP2；代码 `radius = ceil(kb*1000) − 1`，1000 bp 在窗口外（999 bp 在内）。代码与 PLINK 2 对照测试一致，改文档。
- 弱测试：PLINK 2 对照用本机 `plink2` 现场生成，不记版本、不存输出。

### fst-and-ancestry
- 文档不符：摘要写 "Wright's F_ST"，公式和文献是 Nei 的 G_ST（与 (H_T−H_S)/H_T 代数相等）。
- 弱测试：`test_ancestry_infer.py:71-81` 的期望值按代码同样的约定构造；审阅者用 1kg EAS 面板独立确认代码正确。双方频率都为 1 的 NaN 未测。

### ld-score-regression
- 转 L3：`test/golden/ldsc_v101.tsv` 只被 `scripts/ldsc_agreement.py` 用，没有 pytest 检查页面说的一致性；`test_ldsc.py` 标 `manual_io` 且只查非空；`_to_ldsc_columns` 的 Z=BETA/SE 和报错未测。

### cc-gwas、mtag、magma、scdrs（外部工具包装，转 L3）
- cc-gwas：R 失败只记日志仍返回结果；`.R` 写到当前目录；患病率边界 K·1.1、K/1.1 未说明；只有可调用性测试。
- mtag：生成的脚本以 `&` 结尾，退出码恒为 0，失败检测不到；`extra_args` 拼接缺空格；无测试。
- magma：`sumstats.dropna()` 按所有列丢行（EAF 缺失的变异被静默丢掉）；失败只警告仍返回不存在的路径；`build` 参数没用到；删临时文件的说明不对；无测试。
- scdrs：页面说输入是 MAGMA gene z 文件，代码原样传给 `munge-gs`，不做转换，不读 sumstats（中等把握）；失败只记日志；无测试。
- 另：`analysis/genomicsem.py:326,421`、`analysis/ldsc.py:314,773` 直接算 `BETA / SE`，不经过 L0 的 SE 校验。

### genomic-sem、polygenic-scores
- 无问题。genomic-sem 一处措辞：`ldsc_multi.py:203` 说两个患病率都给时才用 liability 因子，实际未给患病率的性状因子为 1，混合协方差仍会缩放。

### prs-evaluation
- 缺测试：默认 `standardize=True`（总体 SD，ddof=0）的数值；入口处的 `R2_LIAB_*`、`DELTA_R2_LIAB`。

### phenotype-processing
- 缺测试：PCA 的报错分支（样本或性状少于 2、常数列、超出数值秩）；`components` 小于秩时解释方差比例的分母。

### summary-statistics-simulation（转 L2）
- 待确认（疑似缺陷）：`ops/simulate_ld.py:28-38` 二分类 liability 缩放用 √(K(1−K)/φ(t))；标准的 liability→观测尺度系数是 φ(t)/√(K(1−K))，只在 K≈0.5 时接近（K=0.01 时 0.61 对 0.27）。
- 弱测试：`test_global_h2_near_target` 从不计算 h2；`lambda_gc=1.1` 只查 >1.05；E[Z]、Cov(Z)、SE、BETA 的公式都没测。

## schema / common

### schema/status
- 缺陷：位字段写入不检查范围，溢出到下一个字段（`set(strand="forward")` 再 `set(fixed=0x100)` 得 strand='reverse'）。
- 缺陷：保留位能写不能读：`fixed=0x40` 存进去后 `get` 返回 'none'，`is_(fixed='none')` 却是 False。
- 缺陷：`is_(s, fixed=0)` 恒为 False，`fixed="none"` 为 True。
- 文档不符：`to_legacy` 对小于 10⁷ 的任意数原样返回，`from_legacy` 对同样输入报错；`to_legacy` 把 align `no_ref` 变成 v4 的 "unchecked"，v5→v4 丢失的信息（no_ref、panel/dup/stats/filled）没有文档。
- 文档不符：hm_code 15 在 `strand == 5` 时也产生，文档只写 panel 4；首次检查（unchecked→值）时不触发重置，文档只写"值改变时"；align 的所有者列表与代码不符；`from_hm_code` 丢掉输入索引。
- 缺测试：§5.7 要求的 hypothesis 性质测试（`get(set(s,f=v),f)==v`、`from_legacy(to_legacy(v))==v`、`from_hm_code(to_hm_code(v))`）；溢出、保留位、`version` 只能 1–7（`new_status(version=8)` 抛 OverflowError 而不是 ValueError）。
- 弱测试：`test_status.py:130-139` 的 `set(changed) <= set(range(3,8))` 恒真；STATUS 金标准是代码自身生成的快照。

### schema/headers
- 文档不符：ARCHITECTURE.md:276 的 kind 表写的 `minor_freq`、`id`、`pos`、`enum` 不存在；实际是 `frequency`、`variant_id`、`position`、`integer`、`real`、`allele_freq_difference`、`status`。
- 缺陷（测试支持）：`test/_support/compare.py` 的 `KIND_TOLERANCE` 没有 `allele_freq_difference`，DAF 按精确比较；没有测试保证每个浮点 kind 都有容差。
- 文档不符：`cast_frame` 原地修改输入（§5.3 说 L4 以下不改输入）。
- 弱测试：`canonical_dtype(header) == h.dtype` 按定义恒真。

### 其他 schema
- 文档不符：ARCHITECTURE.md:220 把 `patterns.py` 列在 schema/，实际在 common/；§5.3 说 schema 不记日志、`log` 无默认值，实际多个函数有 `log=None` 参数，`ensure_status_int`、`write_status` 原地修改。

### common
- 文档不符：`check_requires` 接受 `ref:` 和 `network` 但从不检查（§5.4 第 1 步说入口处检查）；`@op` 仍接受文档说已不用的 `name=`、`params_from=`；错误类的 `hint_op`/`hint_command` 与文档的 `hint` 写法不同。
- 缺测试：每个错误类到退出码的映射；只有最外层 `@op` 记录步骤。
- Log：与 §5.4 一致，测试完整。

## 处理状态（2026-11-26）

**维护者确认后改变结果的修改**
- λGC 统一到 χ² 尺度（见上）。
- SE 非有限正数时 Z、P、MLOG10P 为缺失。
- `betap_to_se`：P=0，或 BETA=0 且 P<1 时 SE 为缺失。
- `eaf_to_maf`：EAF 超出 [0,1] 时 MAF 为缺失。

**不改变有效结果的修复**
- schema/status：未定义的字段值（含溢出、保留位）和 1–7 以外的版本报 `ValueError`；`is_(fixed=0)` 等同 `"none"`；`from_hm_code` 保留索引；`to_legacy` 与 `from_legacy` 共用输入检查（v4 七位码照常放行）。新增 hypothesis 性质测试（`test/schema/test_status_properties.py`），修正恒真断言。
- `test/_support/compare.py`：DAF（`allele_freq_difference`）加绝对容差，并测试每个浮点 kind 都有容差。
- `winners_curse_correct` 支持标量与数组混用；`density_summary.max_index` 按原数组索引；`h2_obs_to_liab` 只给一个患病率时报错；`h2_se_to_p` 在 SE 非有限正数时返回缺失。
- 文档：ARCHITECTURE.md 的 kind 表、`patterns.py` 位置、align/source 所有者、重置规则、v5→v4 丢失的信息、hm_code 15；`docs/StatusCode.md`；power 定量 NCP 去掉错误引用、改写推导；fst 写明 Nei G_ST；LD 卡片挂到 `ops.ld._dosage_r`；window/density 的 v4 路径；HEIDI 正态尾近似；MR-MEGA 的 SE 缩放与 float32；COJO 主元规则；clumping 窗口 |Δx| < 1000·kb 及例子；coloc 后端说明；ldsc_multi 的 liability 因子；`api/ops.h2_se_to_p` 说明实际算的是 1−Φ(|h2/SE|)。
- 新测试（独立期望值）：h2 与 per-SNP R²（含 adjusted、F）、power 三条路线（独立公式，替换自存基线）、winners' curse 页面例子与报错、two-sample MR 页面例子与等位基因反转、MR-MEGA 页面例子与 statsmodels WLS、ABF 页面例子、PCA 报错分支、density NaN 位置。

**维护者决定（2026-11-26）**
- `h2_se_to_p` 改为单侧检验 H₁: h2>0，P = 1−Φ(h2/SE)：h2=−0.2、SE=0.05 由 3.2e-5 变为 0.99997；正的估计值不变。

**本层未做，留待之后**
- schema：`cast_frame`、`ensure_status_int`、`write_status` 原地修改输入；多个 schema 函数带 `log=None`（§5.3 说不记日志）；STATUS 金标准是代码自身生成的快照。
- common：`check_requires` 不检查 `ref:`、`network`；`@op` 仍接受 `name=`、`params_from=`；`hint` 命名；错误类到退出码的映射和"只有最外层 op 记步骤"缺直接测试。
- 缺测试：SMR `_weighted_chi2_sf` 鞍点分支、COJO `phenotype_variance`、SuSiE 纯度过滤、F_ST 双方频率为 1、`CHISQ=1600, DOF=2`。
- 二分类 per-SNP R²：代码与 TwoSampleMR `get_r_from_lor` 一致（V_G=β²p(1−p)，无因子 2）；只需把引用和页面说明改成 TwoSampleMR 约定。
- 标"转 L2/L3/L4"的各项在对应层处理。
