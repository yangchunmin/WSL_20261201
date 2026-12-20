# VirusDetect V10 · WSL 运行说明（中文）

> 代码目录：`G:\virusdetect\WSL_20261128`（WSL 内为 `/mnt/g/virusdetect/WSL_20261128`）
> 当前版本：原始代码 + 三项加速（P1a/P2/P3）+ `--clean` 删缓存 + 以 Input.xlsx 指定库为准
> **新增（2026-11-28）**：① `Evidence_Detail.csv` 增加 `Self_Mean_Depth` / `Self_Breadth` 两列（reads 回贴 contig 自身的深度与广度，原先只用于画图未落盘）；② 每个样本自动输出按判定分类的 contig 明细表 `{sample}_Table_All_Contigs.csv` 与 `{sample}_Table_{判定}.csv`（18 列，可直接用于论文补充材料）
> 文件数：13 个 Python + 2 份说明文档

---

## 一、流程概览

输入：拼接好的 **contig** + 原始 **reads**；输出：每条 contig 是否为病毒、属于哪一类。

```
contigs.fasta ──► STEP 1  Diamond blastx   （contig × 病毒蛋白库 Virus_AA）
                    └─ 每条 contig 最佳命中，按 evalue 分 Tier1–4

              ──► STEP 2  NCBI blastn      （四路核酸比对）
                    N  = 全部 contig        × Virus_NT
                    D  = Diamond 命中 contig × Virus_NT   （由 N 派生）
                    R  = 全部 contig        × Virus_Rf
                    DR = Diamond 命中 contig × Virus_Rf   （由 R 派生）

              ──► STEP 2b CrossValidation  （四路证据汇总成"每 contig 一行"）

reads.fq.gz   ──► STEP 3  Coverage         （bowtie2 比对 + 深度重建 + 规则分类）
                    └─ FASTA 库 + CSV 表 + 覆盖度图
```

判定结果编号 `R01–R11`：`R01 = Confirmed_Virus`（确定病毒）… `R11 = Candidate_EVE_or_Recombination`，`R10 = No_Hit`。

---

## 二、目录结构

```
WSL_20261128/
├── run_virusdetect.py          # 唯一主入口：读 Input.xlsx，串联四步
├── README.zh.md                # 本文档
├── README.en.md                # 英文版
├── common/
│   ├── vd_utils.py             # 工具探测/线程/FASTA-CSV 读写/子进程/BLAST 库缓存/缓存清理
│   └── EVE_Check.py            # EVE 风险判定 + Tier 分级
├── alignment/
│   ├── Diamond_BlastX.py       # STEP 1
│   ├── NCBI_BlastN.py          # STEP 2（N/D/R/DR）
│   └── CrossValidation.py      # STEP 2b
├── coverage/
│   ├── Coverage_Check.py       # STEP 3 编排器（入口）
│   ├── Coverage_Mapping.py     # bowtie2 比对 + SAM 深度重建【本次加速所在】
│   ├── Coverage_Stats.py       # 纯计算（覆盖区间/统计）
│   ├── Coverage_Rules.py       # 规则分类 R01–R11
│   ├── Coverage_Plots.py       # 覆盖度图（matplotlib Agg）
│   ├── Extract_Confirmed.py    # 小工具：从已有结果提取 Confirmed_Virus 序列
│   └── _check_large_seg.py     # 旧规则复核脚本（只读，不参与主流程）
└── mapping/
    └── Bowtie_Mapping.py       # 独立工具：只建索引 + 出 SAM，不做统计
```

---

## 三、安装

### 3.1 WSL + Ubuntu

Windows 管理员 PowerShell：

```powershell
wsl --install -d Ubuntu-26.04
wsl --update
wsl --set-default-version 2
wsl -l -v                 # 必须 VERSION = 2
```

进入 Ubuntu 后：

```bash
sudo apt update && sudo apt upgrade -y
sudo apt install -y build-essential wget curl unzip git
```

### 3.2 访问 Windows 盘

```bash
ls /mnt/g/virusdetect     # 应看到 Database、Input.xlsx、WSL_20261128
```

### 3.3 安装 Miniconda

```bash
cd ~
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh -b -p ~/miniconda3
~/miniconda3/bin/conda init bash
source ~/.bashrc
```

### 3.4 建环境装包

```bash
conda config --add channels bioconda
conda config --add channels conda-forge
conda config --set channel_priority strict

conda create -n virusdetect python=3.11 -y
conda activate virusdetect
conda install -c conda-forge openpyxl numpy matplotlib -y
conda install -c bioconda diamond blast bowtie2 -y
```

| 包 | 必需性 | 用途 |
|---|---|---|
| `openpyxl` | **必需** | 读 `Input.xlsx` |
| `numpy` | 可选 | 覆盖度出图 + 深度组装加速（缺失自动回退，结果相同但慢） |
| `matplotlib` | 可选 | 覆盖度图（缺失则不生成 PNG） |
| `diamond` / `blast` / `bowtie2` | **必需** | 三个比对程序 |

不需要 samtools（SAM 由 Python 流式解析）。

### 3.5 自检

```bash
conda activate virusdetect
cd /mnt/g/virusdetect/WSL_20261128
python3 run_virusdetect.py --help          # 能打印参数即环境可用
which diamond makeblastdb blastn bowtie2   # 四个都应有输出
```

---

## 四、病毒库下载（**只要高等植物**）

### 4.1 为什么从 33090 换成 3193

| NCBI 类群 | taxid | 含义 | 是否含藻类 |
|---|---|---:|---|
| Viridiplantae（绿色植物） | **33090** | 含绿藻 + 陆生植物 | **含**（之前的库就有藻类病毒） |
| Streptophyta | 35493 | 陆生植物 + 轮藻 | 含少量藻类 |
| **Embryophyta（高等植物/陆生植物）** | **3193** | 苔藓以上陆生植物 | **不含** |
| Tracheophyta（维管植物） | 58023 | 蕨类以上 | 不含 |

要"高等植物、排除藻类"，用 **Embryophyta, taxid:3193**。

### 4.2 VSSI 网页导出（推荐）

核酸库：

```
https://www.ncbi.nlm.nih.gov/labs/virus/vssi/#/virus?SeqType_s=Nucleotide&HostLineage_ss=Embryophyta%20(land%20plants),%20taxid:3193
```

蛋白库（Virus_AA 用）：

```
https://www.ncbi.nlm.nih.gov/labs/virus/vssi/#/virus?SeqType_s=Protein&HostLineage_ss=Embryophyta%20(land%20plants),%20taxid:3193
```

步骤：

1. 打开上面链接，确认左侧 **Sequence type** 与 **Host** 过滤器已生效；
2. 需要更小的库时，把 **Source database** 从 GenBank 改成 RefSeq（只取参考基因组，去掉成千上万个分离株）；
3. 点 **Download** → **FASTA**（或 Data package）；
4. 存到 `/mnt/g/virusdetect/Database/`，命名见 4.4。

> 只要某一类作物时，把 URL 里的 `HostLineage_ss` 换成对应宿主即可（如番茄 `taxid:4081`）。

### 4.3 命令行方式（按宿主 taxid，逐种下载）

```bash
conda install -c conda-forge ncbi-datasets-cli -y

# 例：番茄（taxid 4081）的全部病毒基因组
datasets download virus genome taxon 10239 --host 4081 --filename tomato_virus.zip
unzip tomato_virus.zip -d tomato_virus
cat tomato_virus/ncbi_dataset/data/*/genomic.fna > /mnt/g/virusdetect/Database/Virus_NT_tomato.fasta
cat tomato_virus/ncbi_dataset/data/*/protein.faa > /mnt/g/virusdetect/Database/Virus_AA_tomato.fasta
```

⚠️ `--host` 只做**单个宿主 taxid 精确匹配**，不能写 3193/33090 这种"谱系"（实测 `--host 33090` 只命中 2 条）。
"所有高等植物"必须用 4.2 的 VSSI 网页导出。

### 4.4 命名规则

主驱动在 Input 没指定库时会按前缀自动挑**文件名排序最后一个**：

| 键 | 匹配前缀 | 排除 |
|---|---|---|
| `virus_aa` | `Virus_AA_*.fasta` / `Virus_AA.fasta` | — |
| `virus_nt` | `Virus_NT_*.fasta` / `Virus_NT.fasta` | 含 `_rf_` 的 |
| `virus_rf` | `Virus_Rf_*`，其次 `Virus_NT_Rf_*` | — |

用日期命名最省心：

```
Database/
├── Virus_AA_20261025.fasta        # 蛋白库（高等植物病毒）
├── Virus_NT_20261025.fasta        # 核酸库（高等植物病毒）
└── Virus_NT_Rf_20261126.fasta     # 人工审核/参考库
```

FASTA 头只要求 `>登录号 描述`，不需要 txid。

---

## 五、配置 `Input.xlsx`

### 5.1 全局键

| 键 | 示例 |
|---|---|
| `Contig_Dir` | `/mnt/g/virusdetect/Input` |
| `RawData_Dir` | `/mnt/g/virusdetect/RawData` |
| `Database_Dir` | `/mnt/g/virusdetect/Database` |
| `Output_Dir` | `/mnt/g/virusdetect/Output` |

### 5.2 样本表（**样本级库优先**）

| 列 | 说明 |
|---|---|
| `Group` / `Contig` | 分组号 / contig 文件名（不含 `.fasta`） |
| `RawData_1` / `RawData_2` | 双端 reads 名（无后缀按 `{name}_{1|2}.fq.gz` 补齐） |
| `Virus_AA` / `Virus_NT` / `Virus_Rf` | **该 contig 实际使用的库**，写库名即可（如 `Virus_AA_20261025`），会在 `Database_Dir` 下补 `.fasta/.fa` 查找；也可写完整路径 |

规则：

- 样本表里写了 → **以它为准**（每个 contig 开跑前日志会打印实际用的三套库）；
- 没写 → 回退到全局键 → 再回退到"自动挑最新"；
- 写了库名但 `Database_Dir` 下找不到 → 直接报错退出（不会悄悄换成别的库）；
- 同一 contig 的多行写了不同库 → 报错（blastx 每个 contig 只跑一次）。

示例：

```
Group | Contig     | RawData_1  | RawData_2  | Virus_AA           | Virus_NT           | Virus_Rf
1     | Mix_1_10g  | Mix_1_10g  | Mix_1_10g  | Virus_AA_20261025  | Virus_NT_20261025  | Virus_NT_Rf_20261126
```

---

## 六、运行

```bash
conda activate virusdetect
cd /mnt/g/virusdetect/WSL_20261128

python3 run_virusdetect.py \
    -i /mnt/g/virusdetect/Input.xlsx \
    -o /mnt/g/virusdetect/Output \
    --clean
```

### `--clean` 现在删什么

| 范围 | 内容 |
|---|---|
| 输出文件 | `{输出}/Group_*`、`{输出}/_tmp_reads_*` |
| 运行文件夹缓存 | `{输出}/_Databases`（Diamond 库；用 `--db-dir` 时删该目录） |
| 环境缓存 | `~/vd_cache/blast_db`（BLAST 库）、`~/vd_cache/bt2`（历史 bowtie2 索引） |

每次删除都打印路径与释放空间，例如：

```
[INFO] --clean: wiping built databases and indexes
[CLEAN] removed: /mnt/g/virusdetect/Output/_Databases (162.8 MB)
[CLEAN] removed: /home/user/vd_cache/blast_db (1.2 GB)
```

> 因此 `--clean` 之后一定会重建 BLAST/Diamond 库，首跑多花几分钟；这是"换库绝不复用旧库"的代价。

### 常用参数

| 参数 | 说明 |
|---|---|
| `--threads` | 总线程数（默认自动探测） |
| `--db-dir` | Diamond/BLAST 库缓存目录（默认 `{输出}/_Databases`） |
| `--output` / `-o` | 输出目录 |
| `--blastx-evalue` / `--blastn-evalue` | 比对阈值 |
| `--parallel-samples` | 多样本并行数 |
| `--coverage-map-mode {combined,single-ref}` | 覆盖度比对方式 |

---

## 七、输出

```
{输出}/Group_<gid>/<contig_stem>/
├── 2_BlastX_Results/
│   ├── <stem>.csv                    # Diamond 命中（含 Tier）
│   └── Candidate_virus_Tier1..4      # 各 Tier 的 contig 序列
├── 3_BlastN_Results/
│   ├── <stem>_N_NT_all.csv           # N
│   ├── <stem>_D_NT_diamond.csv       # D
│   ├── <stem>_R_Rf_all.csv           # R
│   ├── <stem>_DR_Rf_diamond.csv      # DR
│   ├── *.hits.fasta                  # 各路命中序列
│   └── <stem>_CrossValidation.csv    # 每 contig 一行证据
└── 4_Coverage/
    ├── <stem>_Confirmed_Virus.csv    # 确定病毒 + contig 全长序列
    ├── <stem>_Contig_Summary.csv     # 每 contig 判定
    ├── <stem>_Coverage_Summary.csv   # 每参考覆盖概况
    ├── <stem>_Decision_Summary.csv   # 决策路径
    ├── <stem>_Evidence_Detail.csv    # 证据明细（含 Self_Mean_Depth / Self_Breadth）
    ├── <stem>_Table_All_Contigs.csv  # 全部 contig 明细汇总（18 列，见下）
    ├── <stem>_Table_<判定>.csv        # 按判定分类的明细表（Confirmed_Virus / EVE_Candidate / Candidate_EVE_or_Recombination / ...）
    ├── EVE_Prefilter.csv / Rule_Catalog.csv
    ├── <stem>_Contig_Database*.fasta / <stem>_reference_Database*.fasta
    ├── _bt2_idx*                     # bowtie2 索引（随输出目录，--clean 会删）
    └── plots/ EVE/ Candidate/ Candidate_EVE_or_Recombination/  # 图按判定分流
```

### 分类明细表（`*_Table_*.csv`，2026-11-28 新增）

每个样本在 `4_Coverage/` 下自动生成：

- `<stem>_Table_All_Contigs.csv`：全部 contig 一行一条，按 NT 深度降序；
- `<stem>_Table_<判定>.csv`：同一内容按判定拆分成多张（`Confirmed_Virus`、`Probable_Virus`、`EVE_Candidate`、`Candidate_EVE_or_Recombination`、`Uncertain_Candidate` …），只在该判定有 contig 时生成。

列定义（18 列，可直接作为论文补充表）：

| 列 | 含义 |
|---|---|
| `Contig` | contig ID |
| `Virus` | 最佳 NT 参考的病毒描述（GenBank 标题，去掉登录号前缀） |
| `Classification` / `Confidence` | 判定类别 / 置信度 |
| `Contig_Length_bp` | contig 长度 |
| `Self_Mean_Depth_x` / `Self_Breadth_pct` | reads 回贴 contig 自身的平均深度 / 覆盖广度 |
| `NT_GenBank` | NT 参考登录号 |
| `NT_Contig_Mean_x` / `NT_Contig_Breadth_pct` | 该 contig 在 NT 参考上的平均深度 / 广度 |
| `NT_Ref_Breadth_pct` | 整个 NT 参考被 reads 覆盖的广度 |
| `RF_GenBank` | RF 参考登录号 |
| `RF_Contig_Mean_x` / `RF_Contig_Breadth_pct` | 该 contig 在 RF 参考上的平均深度 / 广度 |
| `Pident_pct` | 与 NT 参考的一致度 |
| `Diamond_Tier` | Diamond 命中层级（1 = e=0 最优） |
| `EVE_Level` | EVE 评估等级 |
| `Rule_ID` | 命中的规则编号（R01–R11） |

> `Self_*` 两列原先只用于三联图标题、不落盘；2026-11-28 起写入 `cs` 并同时出现在 `Evidence_Detail.csv` 与上面两张表中。若运行时加 `--no-three-panel-plots`，则该两列为空（因为没有做 reads→contig 的映射）。

### 判定编号

| 编号 | 类别 | 含义 |
|---|---|---|
| R01 | `Confirmed_Virus` | 确定病毒（Diamond + DN + DR + 覆盖度全达标） |
| R02 | `Probable_Virus` | 很可能是病毒 |
| R03 | `Suspect_NT_Reference` | NT 命中但缺蛋白/Rf 支持 |
| R04 | `RF_Supported_Virus` | RF 全长支持 |
| R05 | `EVE_Candidate` | 内源病毒元件候选 |
| R06 | `Recombination_Candidate` | 重组候选（输出到 `Candidate_EVE_or_Recombination/`） |
| R07 | `Distant_Virus_Candidate` | 远缘病毒候选 |
| R08 | `Low_Abundance_Candidate` | 低丰度候选 |
| R09 | `Uncertain_Candidate` | 不确定 |
| R10 | `No_Hit` | 无命中 |
| R11 | `Candidate_EVE_or_Recombination` | **NT 单边支持**：reads 把 NT 参考铺满（≥90%）但 RF 明显跟不上（<70%×NT 广度）且 DR 有命中 → NT 条目疑似误标/宿主插入（EVE）或重组；区间重叠 <50% 时偏向重组（0.65），否则 0.70。输出到 `Candidate_EVE_or_Recombination/` |

阈值集中在 `coverage/Coverage_Rules.py`，改动只需动该文件。

---

## 八、本版做的三项加速（不改比对参数与阈值）

| 项 | 内容 | 位置 |
|---|---|---|
| **P1a** | 深度差分的「逐元素累加」用 numpy `int64`、前缀和用 `np.cumsum`；对外仍返回 Python list，无 numpy 自动回退纯 Python | `Coverage_Mapping.py` |
| **P2** | SAM 以 bytes 解析（不再逐行 decode、缓冲 1 MB）；CIGAR 用单次字节扫描替代正则+建列表 | `Coverage_Mapping.py` |
| **P3** | bowtie2 加 `--mm`（索引内存映射，结果不变） | `Coverage_Mapping.py` |

已验证等价：CIGAR 扫描 vs 原正则（2006 例全等）、numpy vs 纯 Python 深度数组（20 万位点全等）、
bytes SAM 解析结果逐点一致。**P0（把中间文件/索引挪出 /mnt/g）没有采用**，索引仍在 `4_Coverage/_bt2_idx*`。

---

## 九、常见问题

**换库后结果没变？**
本次已让 `--clean` 删除 DB root 与 `~/vd_cache`；且库的复用判断按参考内容 sha256（换库、甚至大小和 mtime 没变也会重建）。若仍怀疑，删 `~/vd_cache/blast_db` 再跑。

**`makeblastdb` / `diamond` 找不到？**
九成是没激活环境：`conda activate virusdetect`，再 `which diamond makeblastdb blastn bowtie2`。

**跑得慢？**
① 库只放高等植物病毒；② `--db-dir` 指向 ext4（如 `~/vd_db`）；③ 适当降低 `--parallel-samples` 减少抢占；④ 确认 numpy 已装（P1a 会用上）。

**磁盘占用？**
`~/vd_cache/blast_db`、`4_Coverage/_bt2_idx*`、`*_Database*.fasta`、`*.hits.fasta` 是大头；`--clean` 会清掉前两类与输出。

**结果里出现噬菌体/藻类病毒？**
说明当前 `Virus_AA`/`Virus_NT` 库里含有这些序列。用第四章的高等植物过滤（taxid 3193）重建库即可排除；也可以继续用现有库，但下游需人工甄别。

**HPC**：本目录未附 Slurm 模板，需要时将 `run_virusdetect.py` 包一层 `sbatch` 脚本即可（四步在同一作业内串行）。
