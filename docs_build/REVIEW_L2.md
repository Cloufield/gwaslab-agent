# L2 检查记录（2026-11-26）

逐层检查（计划已删除，见 [REVIEW_OPEN.md](REVIEW_OPEN.md)）的 L2：`qc/`、`harmonize/`、`ops/`，代码、文档、测试三方对照。
四个只读审阅（qc、harmonize、统计类 ops、signals/LD/模拟），加上 L0 转来的各项。修复分给四个代理按文件分头做，共用文件（checklist、StatusCode 源头、基线、生成文件、`api/ops.py`、`analysis/clumping.py`）自己改。每条标明处理：

- **已修**：本层修掉，附测试（期望值由公式或输入直接写出，不由被测代码算）。
- **维护者决定**：会改变已有结果，已问维护者。
- **转 Lx / 待办**：问题在别的层，或留到之后。

## 维护者决定（2026-11-26，全部按建议）

| 问题 | 决定 |
|---|---|
| `fix_chr(remove=True)` 在 CHR 全为数字时不删 26、300 等无效编号 | 删除。v4 对照测试原来锁定了这个错误，已改为明确的差异测试 |
| `remove_dup` 遇到两个以上 P=0 时改写用户的 MLOG10P，并新增 Z、P_MANTISSA、P_EXPONENT | 只用临时排序键，不写任何列 |
| `fill_data` 写出没要的列（Z、OR_95L/U），`overwrite=False` 仍覆盖 OR_95L/U，删除已有的 P_MANTISSA/P_EXPONENT；`only_sig` 不起作用 | 只写要求的列，不删已有列；`only_sig` 生效并写 `filled=p` |
| DOF：P 路线把 1.5 截成 1，MLOG10P 路线不截；缺失 DOF 报错 | 按给定值用（CHISQ=10、DOF=1.5 → P=0.0035261）；缺失 DOF 给缺失 P |
| `get_density` 在转数值前按 POS 排序，字符串位置得到负的计数 | 先转数值；signal 模式两边 CHR 按染色体编号匹配 |
| `merge`：未 QC 的研究里 `X`、`chr1` 被置空，同一位点拆成每个研究一行 | 按 `fix_chr` 的规则映射成编号 |
| HapMap3：有 rsID 列就只按 rsID 匹配，即使全缺失（5 个位点匹配 0 个） | 逐行：缺 rsID 的行按 CHR:POS |
| `rsid_to_chrpos`：CHR 部分缺失时，缺 CHR 或没有 h5 文件的染色体上的行被悄悄丢掉（5 进 2 出） | 一行不丢、保持输入顺序；缺 CHR 的行在所有 h5 里找 |
| 回文 SNP 只有等位基因顺序相反的面板记录时，把该记录的 ALT AF（NEA 的频率）当作 EA 频率，正确的正链被判为反链并翻转 BETA | RAF = 1 − AF，与 `check_af` 一致；只有反序记录的 indel 只检验反序，不匹配则不判定。决策树和 checklist 05.010/05.012/05.013/05.015 已改 |
| liftover 经过反向链块时等位基因不取反向互补，indel 起点不重新锚定 | SNP 取反向互补并记 `fixed=rc`；indel 正确的左锚需要目标 FASTA 的填充碱基，改为 unmapped 并记日志，写进 LiftOver.md |
| ABF：BETA 缺失或 SE=0 的位点 PIP 为 NaN，其余悄悄重新归一化；全为 NaN 时仍标为 credible set | 排除这些位点并警告；PIP 缺失、CREDIBLE_SET 为 False；空或全无效的 locus 抛 InputError |
| 模拟二分类性状的 liability 系数用 √(K(1−K)/φ(t)) | 改为 √N_eff 尺度下的 φ(t_K)/(2K(1−K))（K=0.01 时原系数小 2.2 倍）；新增 `prevalence=`，默认样本病例比例。推导：Cov(x,y)=φ(t)b，E[Z]=√N_eff·b·φ(t)/(2K(1−K))；个体水平阈值模型 Monte Carlo 与公式一致 |
| 模拟：`region=None` 跨染色体按 POS 匹配基因型；多等位拆分后各行拿到同一份基因型；缺失 GT 当作 REF/REF | 逐染色体模拟；按 (POS, REF, ALT) 匹配；缺失 GT 先置 NaN 再均值填补 |
| `get_lead`：Float32 MLOG10P 与 float64 阈值比较，P=5.0000001e-8 在 5e-8 下判为显著 | float32 下这两个值的 −log10 相同，无法只靠 MLOG10P 区分：有有限非零 P 的行按 `P ≤ sig_level` 判定，P 缺失或为 0 时用 MLOG10P；排序仍按 MLOG10P |
| `check_novel_set` 只把参考表的键转成字符串，整数分组键永远匹配不上 | 两边都按字符串比较，输出保留原值 |

## qc/

- 已修：`fix_pos` 遇到 `inf`、`1e20` 报 OverflowError/TypeError，改为缺失并记无效状态；`remove is True` 改为按真值判断；`sort.py` 的小数位置改为缺失，与 `fix_pos` 一致（共用 `fix_helpers._whole_numbers_int64`）。
- 已修：`fill_data` 的 SIG 目标：写的是 SIGNIFICANT，原来每次都警告 "Could not fill ['SIG']"，`overwrite=False` 也不跳过；Float32 列覆盖后保持 Float32；`fill_eaf` 没有 `ref_path` 抛 UsageError，缺列抛 InputError。
- 已修：`check_data_consistency` 没有 SNPID/rsID 时报 KeyError；单侧缺失的行在不同检查里计数不一致；"超过 1% 等于最小值" 的警告在不到 100 行的表上总会出现，现在要求至少 10 个。
- 已修：`check_sanity` 的 `ranges` 长度不对改抛 UsageError；没有范围检查的列（如 HWE_P）在日志里点名。`normalize_allele` 日志用行标签当位置，例子和计数行被吞掉。
- 已修：`qc/build.py` 的 `_check_build` 没有调用者，删除；`_normalize_region` 改抛 UsageError/InputError。
- 已修（文档）：`QC&Filtering.md` 是 v4 的旧页面（`check_sanity(p=, beta=, info=)`、"只标记不删除"、DIRECTION、mac、SE>0、OR 范围、`remove_dup` 参数和顺序、`fix_id_kwargs` 等），按 v5 重写；`QCDecisionTree.md` 更新 CHR 删除、POS 解析、P=0 去重三个分支；z-p-chi-square 页说 `check_sanity` 会标记 SE=0，实际不会，已改。
- 已修（测试）：`test_fill.py` 只查范围或符号的测试改为由 scipy 公式写出的确切值；补 DOF≠1、缺失 DOF、`only_sig`、只写要求列、SIG、Float32 的测试；`fill_eaf` 方向测试（期望 0.8、0.2、0.6、0.3、NaN）；HWE_P 当前行为的测试；脏行目录加 MAF、T、F、HR、DOF 和重复 P=0 的用例。
- 已修：`StatusCode.md` 的 `filled` 写着 beta_se、n，实际只写 eaf、p；在 `schema/status/fields.py` 里注明这两个值保留未用，重新生成页面。
- 待办：`fill_data(overwrite=True)` 填 EAF 时，参考里找不到的行原有 EAF 变成缺失（会改结果，未改）。
- 待办：HWE_P 在 `fmt="gwaslab"` 读入时除非 `other=["HWE_P"]` 否则被丢掉。
- 转 L1：`gl.Sumstats(DataFrame)` 读入 POS=inf 时在 loader 里报 OverflowError。

## harmonize/

- 已修：RAF 原来是 object dtype、STRAND 也是 object；改为 float64 和字符串。内部列 `ALLELE_FLIPPED` 不再出现在输出里；`_annotate_sumstats`、`_infer_strand_with_annotation` 不再修改输入。
- 已修：`plink_match` 只认数字染色体编号，X、chrX、MT 全部匹配不上；现在走 `contig_number`。`_match_sumstats_with_ref_bim` 不再修改输入（改为返回副本），`analysis/clumping.py` 的调用已同步。
- 已修（测试）：`test_rsid_to_chrpos.py` 的 `assertGreaterEqual(pos, 0)`、只看 `CHR.notna()`、0.8 容差都改为按 VCF 文本写出的确切结果；脏行目录加回文反序记录的正链和反链用例；反向链块的 SNP 和 indel 测试。
- 转 L3：`analysis/clumping.py:215` 对 CHR 做 `astype(int)`，X/MT 会崩。
- 备注：面板 REF 与 FASTA 不一致的回文位点，旧的 "reverse" 结果可以理解为一种链方向判断；现在按决定统一为 RAF = 1 − AF。

## ops/（统计类）

- 已修：`meta` 把 N 之和强转 Int64，非整数 N（有效样本量）报 TypeError。现在全是整数时保持 Int64，否则 float64。
- 已修：`get_gc` 缺列、`include_xymt=False` 没有 CHR 报 KeyError，`level=0`/`1.5` 报 ZeroDivision/IndexError；改为 InputError/UsageError。mixin 文档里 "观测中位数不变" 的说法错误，已改。新增自动选列顺序（P、Z、CHISQ、MLOG10P）和 `include_xymt` 的测试。
- 已修：`get_per_snp_r2` 缺 N/SE 报 KeyError，改为 InputError（checklist 09.024）；`filter_flanking` 中心位点 POS 缺失时 `int(NaN)` 报错，改为 InputError，CHR 按编号比较；`get_ess` 的 `value` 必须 > 0，零计数得 0 且不再出除零警告。
- 已修（测试）：`test_sumstats.py` 两个同名 `test_get_gc_lambda_value`（后者遮蔽前者）拆开，各自断言确切值（5.94708；去掉 23 号染色体 3.47354，用 scipy 独立算）；新增 gc、ess、ABF 的测试文件（ABF 页面例子 log ABF [0.795281, −0.804719]，PIP [0.832018, 0.167982]）；`test_density.py` 的条件断言改为无条件。
- 已修（文档）：mixin `get_density` 写的是 "显著变异数"，实际是所有其他变异。

## ops/（signals、LD、模拟）

- 已修：winner's curse 在 `get_lead` 里逐个 lead 求根，任何一个 SE 缺失整次调用中止、SE=0 除零；现在逐行保护，无效的 lead 得缺失 BETA_WC 并警告；`sig_level=1e-20` 抛 InputError；`plot_compare_effect` 同样处理。
- 已修：没有显著位点时返回的空表缺 BETA_WC/LOCATION/GENE 列，CHR 类型也不对；`annotate_genes` 遇到缺失 CHR 报错；`check_cis` 遇到文本 CHR 报错；`ld.py` 中 `vcf_path=None` 报 TypeError。
- 已修：模拟里 `n_drop_rate` 对二分类只降 N 不降 N_eff，N 与 N_CASE+N_CONTROL 不一致；参数错误改抛 UsageError/InputError。
- 已修：`ld.py` 中没有调用者的 `_get_lead_id`、`process_vcf`、`prepare_vcf_context` 删除。
- 已修（文档）：lead-variants.md 写 "小于 window_kb"，实际等于 window_kb 也并为一个 locus；`SimulateSumstats.md` 的 `region` 写成必填 tuple，实际是可选字符串；补充：二分类模拟的 BETA 尺度（SE=1/√N_eff，不是 log OR）、未匹配位点得 Z=0/P=1/BETA=0、LOCATION=1000000/GENE=Unknown 哨兵值和符号、chrX 单倍体调用在 LD 里当缺失。
- 已修（测试）：`test_global_h2_near_target` 原来从不计算 h2，现在由 VCF 独立算 (1/n)‖X_c β‖²，误差 1e-6；`lambda_gc=1.1` 原来只查 >1.05，现在断言 λ 比值 1.21；新增 E[Z]、Cov(Z) 的矩检验（150 个种子，4·SE，标 slow）；get_lead 的 `len > 0` 断言改为确切的 lead 列表。
- 待办：`algorithm/finemapping/winners_curse._selection_threshold` 可改用 `chi2.isf(sig_level)` 以支持 sig_level < 1e-16，目前由 InputError 挡住。
- 待办：未拆分的多等位记录模拟时仍只出一行（第一个 ALT），已写进文档。

## 其他

- 已修：`extension/ldsc` 两个模块在导入时调用 `np.seterr(divide='raise', invalid='raise')`，影响整个进程（两个 merge 测试在全量运行时因此偶发失败）。改为只在 `estimate_h2`、`estimate_rg`、`cell_type_specific` 内部用 `np.errstate`。
- 已修：`simulate_*` 里 5 处 `.astype(str)` 违反分类列内存约定，改为 `np.asarray(..., dtype=str)`。

## 检查

- `pytest test -n 8 -m 'not network and not manual_io'`：5324 passed，116 skipped，0 failed。
- `pytest -m slow test/qc test/harmonize test/ops`：53 passed。
- `test/contract test/schema`：1376 passed。
- `gwaslab-agent dev manifest`、`dev docs`、`dev skill-ref` 重新生成，`StatusCode.md` 由 `sync_status_page` 重新生成；`gwaslab-agent dev check` ok。
- `gwaslab-agent dev structure --check` ok（基线重写，只有缩短和删除；`api/ops.py` 两个模拟入口加了 `prevalence=` 后压回原长度）。
- `lint-imports`：8 kept，0 broken。
- 模块对照基线：去掉已有测试的 `ops/abf_finemapping.py`、`ops/ess.py`、`ops/gc.py`、`ops/ld.py`、`ops/simulate_ld.py`、`ops/simulate_vcf.py`、`qc/sanity_check.py`。新测试 `test/ops/test_ld.py` 与 `test/io/formats/test_ld.py` 同名导致导入冲突，改名为 `test_ld_vcf_matrix.py`。
- 没跑：`zensical build`、联网测试。
