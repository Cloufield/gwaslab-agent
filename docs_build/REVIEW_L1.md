# L1 检查记录（2026-11-26）

逐层检查（计划已删除，见 [REVIEW_OPEN.md](REVIEW_OPEN.md)）的 L1：`io/`（含 `io/sumstats/`、`io/formats/`）和 `reference/`，代码、文档、测试三方对照。
三个只读审阅（sumstats 读写、基因组文件格式、reference），加上 7 个已知 xfail。修复分给三个代理按文件分头做，reference 部分自己做。每条标明处理：

- **已修**：本层修掉，附测试（期望值由输入直接写出，不由被测代码算）。
- **维护者决定**：会改变已有结果，已问维护者。
- **转 Lx / 待办**：问题在别的层，或改动面太大，留到之后。

## 维护者决定（2026-11-26）

| 问题 | 决定 |
|---|---|
| 读入 NEAF 时缺失的行也被删掉 | 保留这些行，EAF 记为缺失；超出 [0, 1] 和非数值的仍删。`DataValidationChecklist.md` 01.006 已改 |
| PLINK contig 25 被当作 MT，26 变成缺失；`region="MT:…"` 返回的是 PAR 位点 | 按 PLINK 编码：26 → MT（CHR 25），25 → 单独的 `XY` 标签，没有染色体编号 |
| SSF 元数据的 `minor_allele_freq_lower_limit`、`sample_size` 一直写 Unknown | 现在填实际值；下限取 min(min(EAF, 1−EAF))，也就是真正的 MAF |
| 包里随附的 `data/config.json` 是维护者自己的下载登记（21 条 `/home/user/...`） | 清空为 `{"downloaded": {}}`，迁移逻辑因此跳过它 |

## 已知 xfail（7 个，全部取消标记）

- `read_ldsc` / `parse_ldsc_summary` / `parse_partitioned_ldsc_summary`（5 个）：改为按标签解析。液化尺度、约束截距（`Intercept: constrained to 1` → `("1.0", "NA")`）、`Ratio` 为 NA 或 "Ratio < 0" 都能解析；`--sfile` 正则修正。
- `update_config` 遇到损坏的 JSON（1 个）：原来报 UnboundLocalError；现在把坏文件移到 `config.json.invalid`，警告后建空登记表。
- Dropbox 新式链接 `?rlkey=..&st=..&dl=1`（1 个）：只要查询串里有 `dl=1` 就去掉整个查询串。

## reference/

- 已修：MD5 校验失败的文件留在原地，之后 `scan_downloaded_files` 会按文件名登记它，`check_and_download` 也会一直重查同一个坏文件。现在移到 `<file>.md5_failed`，重试会重新下载。原测试断言坏文件还在，已改。
- 已修：`dbsnp_v151_hg19` 和 `dbsnp_v151_hg38` 都存成 `00-All.vcf.gz`，先下 hg19 再下 hg38 时 hg38 会登记成 hg19 的文件。目录条目加 `local_filename`（`00-All.b151.hg{19,38}.vcf.gz`），扫描时也按它匹配。新增测试：随附目录里所有本地文件名不重复。
- 已修：只有 `*.vcf.gz` 才下载 `.tbi`，dbSNP v157 的 `GCF_*.gz` 拿不到索引。现在看目录条目里有没有 `tbi`。
- 已修：`.fa.gz` 和压缩包第一次 `download_ref` 返回压缩文件路径，登记表和之后的调用却给解压后的路径。现在统一返回解压后的路径。
- 已修：`get_recombination_rate` 下载后又用不带 `filter="data"` 的 `extractall` 解压一次。删掉，`download_ref` 已经安全解压。docstring 改为：不支持的 build 返回空表，下载失败抛 `NetworkError`。
- 已修：`get_gtf` 遇到不支持的 build/source（`"hg19"`、`19`、`"Ensembl"`）会悄悄返回并缓存空表。现在抛 `InputError`（调用方 `viz_data` 已先规范 build）。`GTF.md` 里 build 的默认值 "19" 不存在，已改。新增 `get_gtf`、`get_recombination_rate` 的离线测试。
- 已修：`reference/ancestry.py`、`analysis/infer_ancestry.py` 原来抛 `ValueError`，改为 `InputError`（§5.4）。
- 已修（文档）：`InferAncestry.md` 说明面板的频率是 `REF` 列那个等位基因的频率，而这一列不一定是基因组参考等位基因（rs12913832 的 `REF`=G，是 hg19 的 ALT）；自定义文件如果来自 VCF 的 `AF`，要注意方向。代码的判断与数据一致。
- 已修（文档）：`Download.md` 列了不存在的 `1kg_*_tbi` 关键词，漏了 `19to38`、`38to19`、`19to38_bridge`、`testlink`；`Reference.md` 的 Ensembl release 87 链接指向 release-109。
- 待办：重组率压缩包解压后，登记的文件夹 `recombination_hg19/` 不存在（包是平铺的），`update_config` 会把这条登记清掉；读取不受影响（直接按路径找文件）。
- 待办：`hapmap3.py` 把非 `"19"` 的 build 都当 hg38，调用方已先校验，目前不会出错。
- 待办：`gwascatalog` 在 MD5 不符和缺 URL 时抛裸 `RuntimeError`/`ValueError`；`test_gwascatalog.py` 整个模块 skip 且没写原因；`pgscatalog` 扫描时不核对 `.md5sum.txt`。

## io/sumstats/（读入）

- 已修：GSF `filters=` 里的 `|` 实际按 AND 算，文档里的两个例子都返回 0 行。改为“若干 AND 组的 OR”，`&` 优先于 `|`，与 pandas `query` 一致。原来包在 `if len(...) > 0` 里的断言改为无条件。
- 已修：过滤条件在类型转换后出错时只警告，返回未过滤的全部行。现在抛 `InputError`。
- 已修：读 GSF 不检查格式版本。写出时已存 `gwaslab_version="1.0"`；读到更新的版本时警告。`GSF_Format.md` 已写明。
- 已修：`gl.load("x.gsf", build=, study=, nrows=)` 悄悄忽略这些参数。现在应用 `nrows`、`study` 等元数据；build/species 冲突时抛 `InputError`，与 `read_sumstats` 一致；不适用于 GSF 的列参数抛 `InputError`。
- 已修：parquet 输入忽略 `chrom_pat`/`snpid_pat`，`nrows` 报 TypeError。现在都支持；DataFrame 输入原来也忽略这两个参数，一并修好。文本文件同时给两个参数时原来只用 `chrom_pat`。
- 已修：没有列映射到 CHR 时用 `chrom_pat` 报 UnboundLocalError；现在抛 `InputError`（`snpid_pat` 同理）。
- 已修：分隔符写错时得到 0×2 的表，只有一个警告。现在没有任何列能映射时抛 `InputError` 并提示检查分隔符（`load.md` 写的就是这样）。
- 已修：空文件抛 pandas 的 `EmptyDataError`，改为 `InputError`；只有表头的文件仍读成 0 行。
- 已修：重复列名（`BETA BETA`）第二列被悄悄丢掉，现在警告。
- 已修：P 以字符串 `1e-400` 读入后变成 0，没有提示。现在警告 P = 0 的行数（值不变；无法区分真 0 和下溢）。
- 已修（文档）：`load.md` 把 `chrom_pat` 限定于 `chr@` 文件，实际适用于所有文本文件和 parquet。
- 待办：GSF 的 `nrows` 是读完再截取（`load_gsf` 在 L4 的 `sumstats/sumstats.py`）。
- 待办：父目录名含 `@` 时读入把路径当成按染色体拆分的模式，报 IndexError（read_table.py）。

## io/sumstats/（写出）

- 已修：`save(verbose=False)` 仍打印约 20 行日志（`deepcopy(log)` 丢掉了静音状态）。
- 已修：P = 0、MLOG10P 缺失的行写出时 P 为空。原因是回填时用了整个索引。现在只替换真正回填的行。
- 已修：`ssf_meta=True` 用浅拷贝，把对象自己的 meta 改了（`variant_number` 变成导出的行数）。
- 已修：GWAS-VCF 把缺失值写成 `nan`；现在写 `.`。EAF 同时写入 FORMAT `AF`，读回来是 EAF。
- 已修：两个等位基因都长于 1 且长度不同（GCC>AT）时，bed 行是空的。现在按 NEA 的范围当作替换处理；vep 的 MNP 区间也修正为 POS 到 POS+len−1。
- 已修：文件名含 `@` 的按染色体拆分导出完全不能用（gwaslab/plink 报 InputError，ssf 报 KeyError）。
- 已修：formatbook 的 `plink2` 写出 `CHROM` 而不是 `#CHROM`，没有 NEA 列，回读丢掉 NEA。改为 `#CHROM` 并以 `OMITTED` 写出 NEA。
- 已修（文档）：`save.md` 说每个输出旁都有 `.log`；GSF 不写，也忽略 `write_log`、`include_status`。
- 新增：12 种格式的写出再读回测试，EA/NEA/BETA/SE/P（或 MLOG10P）保持不变；已知损失（ldsc 无 SE，regenie/vcf 只存 MLOG10P）在参数里写明。
- 待办：metal、fastgwa、bolt_lmm 写出再读回会丢 N；`io.write_sumstats` 拆分导出时返回的是带 `@` 的模式路径；文本格式里 23 读回为字符串 "X"（basic_check 前的设计）。

## io/formats/

- 已修：`_build_reference_chr` 把编号映射到最后一个别名，参考 VCF 的 contig 是 `chrM` 时得到 `chrMt`，按此取数会取空。现在映射到参考文件里实际出现的标签。原来两个测试只要 `chr`+`MT|M` 大小写不敏感就算对，已改为断言确切标签。
- 已修：PLINK 25/26，见“维护者决定”。
- 已修：BED/BEDPE 用 `\s+` 切分，名字带空格时后面的列全错位；`usecols` 按位置重命名；空文件或只有 `track` 行的文件报 EmptyDataError；只认 `.gz` 压缩。现在按制表符切分（第一条记录没有制表符时退回空白），按原列号命名，空文件返回空的 BED3/BEDPE6，压缩由 `open_text` 判断。
- 已修：GTF 里映射不了的 contig 变成字符串 `"nan"`（`KI270728.1` 丢失）；属性按 `;` 切分不管引号；GFF3 的 `key=value` 属性完全不解析；`frame` 的 `.` 变成 0；`gtf_to_*` 假定路径以 `.gtf.gz` 结尾。都已修，GFF3 现在解析 `ID`/`Name`/`biotype`。
- 已修：`_flanked_0based((1,100,200), 0)` 得 `(99,199)`，bigWig/bigBed 查询漏掉最后一个碱基；现在是 `(99,200)`。
- 已修：`build_fasta_records({})` 报错，改为返回空数组。
- 已修（文档）：`FASTA.md` 写的 `chr_dict`、`chr_dict_keys`、`verbose` 参数不存在；`VCF.md` 给 `check_vcf_*` 传 `verbose=`，并介绍不存在的 `_get_ld_matrix_from_vcf`。
- 新增：BED/BEDPE 坐标换算测试，(0,100] → START 1、END 100，零长度区间单独测。
- 转 L3：`analysis/ld_sources.py` 也把 .bim 的 CHR 直接过 `contig_number`，PLINK 25/26 同样有错。
- 待办：`contigs.BED_SUFFIXES` 只有 `.bed`、`.bed.gz`，`io.read_intervals` 不认 `.bgz`/`.zst`，除非给 `format=`。
- 待办：§5.3 规定 `log` 只能用关键字传、且没有默认值；`read_bed`、`read_bedpe`、bigWig/bigBed 读写、FASTA 加载、`gtf_to_*`、tracks、regional、`io.table.write_table`、`vcf.check_*` 都不符合。改动面大，单独做。
- 待办：文件不存在时各读取器报的错不同：BED 报 `FileNotFoundError`，GTF 报 `ValueError`，VCF/PLINK/chain 报 `InputError`；空 `.bim` 报 `EmptyDataError`。

## 没发现问题

- GWAS-VCF 基因型解码（多等位、缺失、相位、单倍体 chrX、DS、区域查询）、PLINK BED（与 `plink2 --export A` 一致）、PGEN、BGEN 1.2/1.3、`GenomicInterval.parse`、`chain.py`。
- formatbook 的分隔符和 `format_na` 在读写两边都生效；gzip 级别和 md5sum 与文档一致；STATUS v4→v5 转换；`Sumstats(df)` 和 `save` 不改输入。
- `pgscatalog`、`catalog_data` 的下载暂存和回滚；`gwascatalog` 的解析和分页。

## 检查

- `pytest test -n 8 -m 'not network and not manual_io'`：5188 passed，116 skipped，0 failed。第一次跑时 `test_run_plan.py::TestRunProgressTracker::test_log_progress` 失败一次，单独跑 3 次、全量重跑都通过，与本层改动无关，记为偶发。
- 原来的 7 个 L1 xfail 全部取消；全量里不再有 xfail 以外的已知失败。
- `gwaslab-agent dev manifest`、`dev docs`、`dev skill-ref` 重新生成；`gwaslab-agent dev check` ok。
- `gwaslab-agent dev structure --check` ok（基线重写，只有缩短和删除；`chromosome_mapper.py` 压回 1000 行以内）。
- `lint-imports`：8 kept，0 broken。
- `test/contract`：1232 passed。模块对照基线删掉了已有测试的 `bed.py`、`tracks.py`、`common_data.py`、`gene_annotation.py` 等条目；新测试文件按模块命名（`test_load_edge_cases.py`、`test_export_findings.py`、`test_export_roundtrip.py`、`test_gene_annotation.py`、`test_common_data_recombination.py`）。
- 没跑：`zensical build`、联网测试。
