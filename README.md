# snpkit — 便携式核心基因组 SNP 分析工具

`snpkit` 把一个细菌 SNP / 谱系分析中常用的四步操作打包成单个命令行工具：

| 子命令 | 作用 |
| --- | --- |
| `shared-snp` | 找出**所有输入菌株都携带**、且不同于参考基因组的 SNP |
| `depth` | 逐 contig 绘制覆盖度/深度图，并输出窗口化深度表 |
| `snp-status` | 用一批 SNP 位点对多个菌株分型，输出碱基数与匹配统计 |
| `extract` | 提取比对到指定参考位置的 reads，并给出位点统计 |

设计原则：

1. **计数可复核**。所有碱基计数都来自 `samtools mpileup`，与手工运行
   `samtools mpileup -Q <min_bq>` 的结果一致。
2. **输入统一**。基因组 FASTA、原始 FASTQ（可 `.gz`）、已比对的 BAM 用同一套命令处理。
3. **依赖极少**。Python 侧只强依赖 `pysam`；外部程序只需要 `minimap2` 和 `samtools`。
   `matplotlib` 仅在画图时需要，`numpy` 可选（没有也能画图，只是慢一点）。
4. **跨平台**。Windows / Linux / macOS 均可运行；不依赖外部 `gzip`、`awk` 等命令。

---

## 1. 安装

### 1.1 外部程序

| 程序 | 用途 | 是否必需 |
| --- | --- | --- |
| `minimap2` | 把 FASTA / FASTQ 比对到参考基因组 | 是（BAM 输入除外） |
| `samtools` | `faidx` / `sort` / `index` / `depth` / `mpileup` | 是 |
| `bcftools` | 当前版本未使用 | 否 |
| `matplotlib` | 仅 `depth` 画图 | 否 |
| `numpy` | 仅加速 `depth` 的分箱 | 否 |

推荐用 conda 安装外部程序：

```bash
conda create -n snpkit -c bioconda -c conda-forge python=3.10 minimap2 samtools
conda activate snpkit
```

### 1.2 安装 snpkit

```bash
# 从源码（仓库根目录，包含 pyproject.toml）
pip install -e .              # 基础安装
pip install -e ".[plot]"      # 同时安装 matplotlib，用于 depth 画图

# 发布后也可直接从 GitHub 安装
pip install git+https://github.com/zhangwencdc/snpkit.git
```

验证：

```bash
snpkit --version
snpkit --help
```

Python 版本要求：`>=3.8`。

### 1.3 指定外部程序路径

按以下优先级解析：

1. 命令行 `--minimap2` / `--samtools`
2. 环境变量 `SNPKIT_MINIMAP2` / `SNPKIT_SAMTOOLS`
3. `PATH`

```bash
snpkit shared-snp -r ref.fa -i s1.fa s2.fq.gz -o shared.tsv \
    --minimap2 /opt/bio/bin/minimap2 --samtools /opt/bio/bin/samtools
```

> `.gz` 文件由 `minimap2` 直接读取，不再需要系统里的 `gzip` 命令。

---

## 2. 五分钟上手

假设参考基因组为 `ref.fa`，两个基因组草图为 `strainA.fa` / `strainB.fa`，
两个测序样本为 `A.fq.gz` / `B.fq.gz`。

```bash
# 1) 两个基因组之间共有的 SNP
snpkit shared-snp -r ref.fa -i strainA.fa strainB.fa -o shared.tsv --with-counts

# 2) 画每个 contig 的深度图（PNG）并输出窗口深度表
snpkit depth -r ref.fa -i A.fq.gz -o depth_dir --format png --window 500

# 3) 用 SNP 列表对多个菌株分型
snpkit snp-status -r ref.fa -s snps.tsv -i A.fq.gz B.fq.gz strainA.fa -o status.tsv

# 4) 查看某个位点原始 reads 的证据
snpkit extract -r ref.fa -i A.fq.gz --pos chr1:1000 --pos chr2:500 -o extract_dir
```

所有命令都支持 `-i` 重复传入，或用 `--list` 从文件读入路径列表：

```bash
snpkit snp-status -r ref.fa -s snps.tsv --list inputs.txt -o status.tsv
# inputs.txt 每行一个路径，# 开头为注释；也支持 .gz
```

---

## 3. 通用约定

### 3.1 输入类型识别

按文件后缀自动判断：

| 后缀 | 类型 | 默认 minimap2 preset |
| --- | --- | --- |
| `.fa` `.fasta` `.fna` `.fas`（及 `.gz`） | 基因组装配 | `asm5` |
| `.fq` `.fastq`（及 `.gz`） | 原始测序 reads | `sr` |
| `.bam` | 已比对 BAM（跳过比对，直接使用） | — |
| 其他后缀 | 按 reads 处理 | `sr` |

长读长数据请显式指定 `--preset map-ont` 或 `--preset map-pb`。
近缘基因组可用 `asm5`， diverged 基因组可用 `asm10` / `asm20`。

### 3.2 样本名

输出中的列名来自输入文件名，去掉常见后缀（`.fastq.gz`、`.fq.gz`、`.fa`、
`.fna`、`.bam` 等）。例如 `/data/A.fastq.gz` → `A`。

> 注意：若两个输入去掉后缀后同名，后一个会覆盖前一个的统计结果。请预先改名。

### 3.3 计数口径

`shared-snp`、`snp-status`、`extract` 共用同一套 `samtools mpileup` 规则：

- `samtools mpileup -Q <min_bq>`：Phred 质量 `< min_bq` 的碱基被丢弃；
- 异常配对（orphan）被丢弃；
- `UNMAP / SECONDARY / QCFAIL / DUP` 的 read 被排除；
- 重叠配对的 reads 会去重。

**基因组装配**没有碱基质量，工具会强制 `min_bq = 0`；此时深度约为 1。
因此装配数据用默认 `--min-depth 1`，而原始 reads 建议 `--min-depth 10` 或更高。

### 3.4 中间文件

BAM 默认写到输出目录旁的 `_bams/`。可用 `--workdir DIR` 改变位置；若同名 BAM
已存在、带 `.bai` 索引且不早于输入和参考文件的修改时间，会直接复用
（输入或参考更新后会自动重新比对）。BAM 输入也会自动补 `.bai` 索引。
参考基因组若没有 `.fai`，会自动运行 `samtools faidx`。

---

## 4. 子命令详解

### 4.1 `shared-snp`：全体菌株共有的 SNP

```bash
snpkit shared-snp -r ref.fa -i s1.fa s2.fa s3.fq.gz -o shared.tsv \
    --min-bq 13 --min-depth 5 --min-frac 0.8 --min-support 3 --with-counts
```

| 参数 | 默认值 | 说明 |
| --- | --- | --- |
| `-o, --out` | 必需 | 输出 TSV |
| `--min-bq` | 13 | 最低碱基质量（装配自动置 0） |
| `--min-depth` | 1 | 判定等位基因所需最小深度 |
| `--min-frac` | 0.8 | 主要等位基因占比下限 |
| `--min-support` | 1 | 支持 reads 数下限 |
| `--with-counts` | 关闭 | 在碱基后追加 `(depth)` |

**判定逻辑**：对每个位点，取每个菌株中非参考碱基里计数最高的等位基因；
若它满足 `depth >= min-depth`、支持数 `>= min-support`、占比 `>= min-frac`，
则记为一次调用。最后取所有菌株调用位点的**交集**。

**输出列**：

| 列 | 含义 |
| --- | --- |
| `CHROM` `POS` `REF` | 参考基因组坐标（1-based）与参考碱基 |
| `<sample>` | 该菌株调用到的碱基；`--with-counts` 时为 `G(30)` |
| `CONSENSUS_ALT` | 所有菌株一致时为同一碱基，否则为 `*` |

> 装配数据请使用默认 `--min-depth 1`；reads 数据请调高 `--min-depth`，否则
> 低深度噪声会造成大量假阳性。

---

### 4.2 `depth`：覆盖度/深度图与窗口表

```bash
snpkit depth -r ref.fa -i A.fq.gz B.fq.gz -o depth_dir \
    --format png --window 500 --ymax 200 --log
```

| 参数 | 默认值 | 说明 |
| --- | --- | --- |
| `-o, --out-dir` | 必需 | 输出目录 |
| `--log` | 关闭 | y 轴使用对数刻度 |
| `--ymax` | 无 | 截断 y 轴（必须为正数；对数轴下下界为 0.1） |
| `--window` | 100 | 窗口深度表的窗口大小（bp） |
| `--max-points` | 3000 | 每个 contig 最多绘制点数，超出则分箱平均 |
| `--format` | `svg` | `svg` / `png` / `pdf` |

**输出**：

- `depth_dir/depth_<contig>.<format>`：每个 contig 一张图，所有菌株叠加。
- `depth_dir/depth_<contig>_<sample>.tsv`：窗口深度表，列为
  `WIN_START`、`WIN_END`、`DEPTH`（窗口内平均深度）。

当某 contig 的最大深度 / 中位深度 > 200 且未指定 `--log/--ymax` 时，会自动
切换到对数 y 轴并在终端提示。若未安装 `matplotlib`，工具仍会生成 TSV 表，
但跳过图片并给出安装提示。

---

### 4.3 `snp-status`：批量 SNP 分型

```bash
snpkit snp-status -r ref.fa -s snps.tsv -i A.fq.gz strainA.fa -o status.tsv \
    --stats status.stats.tsv --min-bq 13
```

**SNP 列表格式**：制表符分隔（也接受空格分隔），首行可有表头。
必需列 `CHROM`、`POS`、`REF`，可选 `ALT`；其余列原样保留。

```text
CHROM        POS     REF  ALT  NOTE
NC_007322.2  77518   A    G    pagA
NC_007530.2  100000  T    C    panel2
```

无表头时前 3 列按 `CHROM/POS/REF` 解释，第 4 列（若存在）为 `ALT`。
`POS` 为 1-based；`REF` 应与参考基因组一致。

| 参数 | 默认值 | 说明 |
| --- | --- | --- |
| `-s, --snp` | 必需 | SNP 列表 |
| `-o, --out` | 必需 | 分型结果 TSV |
| `--stats` | `<out>.stats.tsv` | 统计表路径 |
| `--min-bq` | 13 | reads 的最低碱基质量 |

**结果表**：原始 `CHROM/POS/REF/[ALT]` 与附加列 + 每个菌株一列。

- reads 菌株：`A0:G130` 表示 0 条 A、130 条 G；
- 装配菌株：单个碱基字母，如 `G`；
- 无覆盖：`.`。

**统计表**列：

| 列 | 含义 |
| --- | --- |
| `Strain` / `Type` | 样本名 / `reads` 或 `genome` |
| `Total_SNPs` | 输入 SNP 总数 |
| `Covered` | 有覆盖的位点数 |
| `Match_ALT` / `Match_REF` | 主要等位基因匹配 ALT / REF 的位点数 |
| `Other` | 既非 ALT 也非 REF |
| `NoCoverage` | 无覆盖位点数 |
| `Match_ALT_pct` | `Match_ALT / Total_SNPs × 100` |

若 SNP 列表没有 `ALT` 列，则“任何非参考等位基因”都算 `Match_ALT`。

---

### 4.4 `extract`：按位置提取 reads

```bash
snpkit extract -r ref.fa -i A.fq.gz \
    --pos NC_007322.2:77518 --pos NC_007530.2:100000 -o extract_dir

# 从文件读入位置（每行 chr:pos，# 注释）
snpkit extract -r ref.fa -i A.bam --pos-file positions.txt -o extract_dir
```

| 参数 | 默认值 | 说明 |
| --- | --- | --- |
| `-p, --pos` | — | `chr:pos`，可重复 |
| `--pos-file` | — | 每行一个 `chr:pos` |
| `-o, --out-dir` | 必需 | 输出目录 |
| `--min-bq` | 13 | 目标位点碱基质量过滤 |
| `--all-reads` | 关闭 | 忽略质量过滤，提取所有重叠 reads |

**输出**：

- `extract_dir/<sample>/<CHROM>_<POS>.fasta`：覆盖该位点的 reads 序列，
  read 名来自 `samtools mpileup --output-QNAME`，因此数量与 `snp-status` 一致。
- `extract_dir/extract_stats.tsv`：每个输入、每个位点的统计，列如下：

| 列 | 含义 |
| --- | --- |
| `Input` `CHROM` `POS` | 样本名与 1-based 坐标 |
| `TotalReads` | mpileup 总深度 |
| `A` `C` `G` `T` `N` `Del` | 各类碱基/缺失计数 |
| `PassingQB` | 通过 `-Q` 过滤的 reads 数（≤ `TotalReads`） |
| `MeanQual` | 目标碱基平均 Phred 质量 |

> 限制：只支持**单碱基** `chr:pos`。若写 `chr:start-end`，工具会在起始碱基
> 提取并给出警告。配对 reads 若两条 mate 同名，FASTA 中只保留一条序列。

---

## 5. 推荐工作流

### 5.1 比较多个基因组装配

```bash
snpkit shared-snp -r ref.fa -i iso1.fa iso2.fa iso3.fa -o shared.tsv --with-counts
snpkit depth -r ref.fa -i iso1.fa iso2.fa iso3.fa -o plots --format svg
```

### 5.2 用 reads 验证一批 SNP

```bash
# 1) 分型
snpkit snp-status -r ref.fa -s snps.tsv -i A.fq.gz B.fq.gz -o status.tsv
# 2) 提取关键位点原始 reads 证据
awk 'NR>1 {print $1":"$2}' snps.tsv > positions.txt
snpkit extract -r ref.fa -i A.fq.gz B.fq.gz --pos-file positions.txt -o evidence
```

### 5.3 手工复核计数

任一 `snp-status` / `extract` 单元格都可以用下面命令复核：

```bash
samtools mpileup -f ref.fa -Q 13 -l positions.bed A.bam
```

其中 `positions.bed` 为 0-based 半开区间（`POS-1` 到 `POS`）。
`snpkit` 内部使用同一条 `mpileup` 命令，因此计数一致。

---

## 6. 常见问题

| 现象 | 原因与处理 |
| --- | --- |
| `required external tool 'samtools' not found in PATH` | 安装 minimap2/samtools，或用 `--samtools` / `SNPKIT_SAMTOOLS` 指定路径 |
| `matplotlib unavailable`，没有图片 | `pip install "snpkit[plot]"`；TSV 表仍会生成 |
| `shared-snp` 输出 0 个位点 | reads 数据先降低 `--min-depth` / `--min-frac` 并检查 `--min-support`；装配数据保持默认 `--min-depth 1`，并确认菌株确实与参考不同 |
| `snp-status` 全是 `.` | SNP 列表的 `CHROM` 与参考/BAM 的 contig 名不一致（例如 `chr1` vs `NC_...`），或坐标不是 1-based |
| 样本名列重复 | 两个输入文件名去后缀后相同，请改名 |
| `minimap2 failed` / 空 BAM | preset 选错；长读长用 `--preset map-ont`，diverged 装配用 `asm10/asm20` |
| `--ymax must be a positive number` | `--ymax` 必须 > 0；对数轴下自动使用 0.1 作为下界 |

---

## 7. 已知限制

- 只调用**SNP**，不调用 indel；indel 仅在 mpileup 计数里记为 `DEL`，不会进入输出位点。
- `extract` 仅支持单碱基位置，不做区间提取。
- `shared-snp` 的 `CONSENSUS_ALT = *` 表示菌株间等位基因不一致，不代表无结果。
- 不构建系统树、不做联合基因型推断；这些步骤请用下游工具。
- `depth` 的表在内存中按 contig 长度建数组，超大基因组请留意内存。

---

## 8. 开发与测试

```text
snpkit/
  pyproject.toml
  README.md
  LICENSE
  src/snpkit/
    cli.py          # 参数解析与子命令分发
    utils.py        # 工具查找、输入展开、公共小工具
    align.py        # minimap2 + samtools 比对/排序/索引
    core.py         # 统一 mpileup 引擎
    shared_snp.py   # shared-snp 实现
    depth.py        # depth 实现
    snp_status.py   # snp-status 实现
    extract.py      # extract 实现
  tests/test_snpkit.py
```

离线单元测试（不需要 minimap2/samtools/pysam）：

```bash
python -m unittest discover -s tests -v
```

## 9. 许可

MIT — 见 [LICENSE](LICENSE)。
