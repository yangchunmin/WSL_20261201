# VirusDetect V10 · WSL User Guide (English)

> Code directory: `G:\virusdetect\WSL_20261128` (inside WSL: `/mnt/g/virusdetect/WSL_20261128`)
> This build: original code + three speedups (P1a/P2/P3) + `--clean` purging caches + Input.xlsx DB precedence
> **Added 2026-11-28**: (i) `Evidence_Detail.csv` gains `Self_Mean_Depth` / `Self_Breadth` (reads mapped back to the contig itself, previously plot-only); (ii) every sample also writes per-verdict contig detail tables `{sample}_Table_All_Contigs.csv` and `{sample}_Table_{verdict}.csv` (18 columns, publication-ready)
> Contents: 13 Python files + 2 guides

---

## 1. Pipeline overview

Input: assembled **contigs** + raw **reads**. Output: a per-contig verdict (virus or not, and which class).

```
contigs.fasta --> STEP 1  Diamond blastx   (contigs x viral protein DB, Virus_AA)
                    +- best hit per contig, evalue tiers 1-4

              --> STEP 2  NCBI blastn      (four nucleotide routes)
                    N  = all contigs         x Virus_NT
                    D  = Diamond-hit contigs x Virus_NT   (derived from N)
                    R  = all contigs         x Virus_Rf
                    DR = Diamond-hit contigs x Virus_Rf   (derived from R)

              --> STEP 2b CrossValidation  (one row of evidence per contig)

reads.fq.gz   --> STEP 3  Coverage         (bowtie2 + depth reconstruction + rule-based calls)
                    +- FASTA libraries + CSV tables + coverage plots
```

Verdicts: `R01 = Confirmed_Virus` ... `R11 = Candidate_EVE_or_Recombination`, `R10 = No_Hit`.

---

## 2. Directory layout

```
WSL_20261128/
├── run_virusdetect.py          # single entry point (reads Input.xlsx, chains 4 stages)
├── README.zh.md                # Chinese guide
├── README.en.md                # this file
├── common/
│   ├── vd_utils.py             # tool discovery / threads / FASTA-CSV IO / subprocess / DB cache + purge
│   └── EVE_Check.py            # EVE risk + tier classification
├── alignment/
│   ├── Diamond_BlastX.py       # STEP 1
│   ├── NCBI_BlastN.py          # STEP 2 (N/D/R/DR)
│   └── CrossValidation.py      # STEP 2b
├── coverage/
│   ├── Coverage_Check.py       # STEP 3 orchestrator (entry)
│   ├── Coverage_Mapping.py     # bowtie2 + SAM depth  [speedups live here]
│   ├── Coverage_Stats.py       # pure computation
│   ├── Coverage_Rules.py       # rule engine R01-R11
│   ├── Coverage_Plots.py       # plots (matplotlib Agg)
│   ├── Extract_Confirmed.py    # utility: extract Confirmed_Virus sequences
│   └── _check_large_seg.py     # legacy rule replay (read-only, not in the pipeline)
└── mapping/
    └── Bowtie_Mapping.py       # standalone: index + SAM only, no statistics
```

---

## 3. Installation

### 3.1 WSL + Ubuntu

Administrator PowerShell on Windows:

```powershell
wsl --install -d Ubuntu-26.04
wsl --update
wsl --set-default-version 2
wsl -l -v                 # VERSION must be 2
```

Inside Ubuntu:

```bash
sudo apt update && sudo apt upgrade -y
sudo apt install -y build-essential wget curl unzip git
```

### 3.2 Accessing the Windows drive

```bash
ls /mnt/g/virusdetect     # Database, Input.xlsx, WSL_20261128
```

### 3.3 Miniconda

```bash
cd ~
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh -b -p ~/miniconda3
~/miniconda3/bin/conda init bash
source ~/.bashrc
```

### 3.4 Environment

```bash
conda config --add channels bioconda
conda config --add channels conda-forge
conda config --set channel_priority strict

conda create -n virusdetect python=3.11 -y
conda activate virusdetect
conda install -c conda-forge openpyxl numpy matplotlib -y
conda install -c bioconda diamond blast bowtie2 -y
```

| Package | Needed | Purpose |
|---|---|---|
| `openpyxl` | **required** | read `Input.xlsx` |
| `numpy` | optional | plots + faster depth assembly (pure-Python fallback) |
| `matplotlib` | optional | coverage plots (no PNGs if missing) |
| `diamond` / `blast` / `bowtie2` | **required** | aligners |

samtools is not needed (SAM is parsed in Python).

### 3.5 Sanity check

```bash
conda activate virusdetect
cd /mnt/g/virusdetect/WSL_20261128
python3 run_virusdetect.py --help          # prints options if the env is OK
which diamond makeblastdb blastn bowtie2   # all four must resolve
```

---

## 4. Virus database download (**higher plants only**)

### 4.1 Why switch 33090 -> 3193

| NCBI group | taxid | Meaning | Contains algae? |
|---|---|---:|---|
| Viridiplantae (green plants) | **33090** | green algae + land plants | **yes** (the previous DB had algal viruses) |
| Streptophyta | 35493 | land plants + charophytes | a few algae |
| **Embryophyta (land plants / higher plants)** | **3193** | land plants from mosses up | **no** |
| Tracheophyta (vascular plants) | 58023 | ferns and up | no |

To get "higher plants, excluding algae", filter on **Embryophyta, taxid:3193**.

### 4.2 VSSI web export (recommended)

Nucleotide DB:

```
https://www.ncbi.nlm.nih.gov/labs/virus/vssi/#/virus?SeqType_s=Nucleotide&HostLineage_ss=Embryophyta%20(land%20plants),%20taxid:3193
```

Protein DB (for Virus_AA):

```
https://www.ncbi.nlm.nih.gov/labs/virus/vssi/#/virus?SeqType_s=Protein&HostLineage_ss=Embryophyta%20(land%20plants),%20taxid:3193
```

Steps:

1. Open the URL and confirm the **Sequence type** and **Host** filters are applied;
2. To keep the DB small, switch **Source database** from GenBank to RefSeq (reference genomes only);
3. Click **Download** -> **FASTA** (or a Data package);
4. Save under `/mnt/g/virusdetect/Database/` and name it per 4.4.

> For a single crop, replace `HostLineage_ss` with that host (e.g. tomato `taxid:4081`).

### 4.3 Command line (per host taxid)

```bash
conda install -c conda-forge ncbi-datasets-cli -y

# tomato (taxid 4081)
datasets download virus genome taxon 10239 --host 4081 --filename tomato_virus.zip
unzip tomato_virus.zip -d tomato_virus
cat tomato_virus/ncbi_dataset/data/*/genomic.fna > /mnt/g/virusdetect/Database/Virus_NT_tomato.fasta
cat tomato_virus/ncbi_dataset/data/*/protein.faa > /mnt/g/virusdetect/Database/Virus_AA_tomato.fasta
```

Note: `--host` matches a **single host taxid exactly**; it cannot express a lineage
(`--host 33090` returns only 2 records). "All higher plants" must use the VSSI export in 4.2.

### 4.4 Naming (auto-discovery)

When `Input.xlsx` does not pin a DB, the driver picks the **last file in name order** with the prefix:

| Key | Matched prefixes | Excluded |
|---|---|---|
| `virus_aa` | `Virus_AA_*.fasta` / `Virus_AA.fasta` | - |
| `virus_nt` | `Virus_NT_*.fasta` / `Virus_NT.fasta` | names containing `_rf_` |
| `virus_rf` | `Virus_Rf_*`, else `Virus_NT_Rf_*` | - |

Date-stamped names are safest:

```
Database/
├── Virus_AA_20261025.fasta        # protein DB (higher-plant viruses)
├── Virus_NT_20261025.fasta        # nucleotide DB (higher-plant viruses)
└── Virus_NT_Rf_20261126.fasta     # curated reference DB
```

FASTA headers only need `>ACCESSION description`; no taxid required.

---

## 5. Configuring `Input.xlsx`

### 5.1 Global keys

| Key | Example |
|---|---|
| `Contig_Dir` | `/mnt/g/virusdetect/Input` |
| `RawData_Dir` | `/mnt/g/virusdetect/RawData` |
| `Database_Dir` | `/mnt/g/virusdetect/Database` |
| `Output_Dir` | `/mnt/g/virusdetect/Output` |

### 5.2 Sample table (**per-sample DBs win**)

| Column | Meaning |
|---|---|
| `Group` / `Contig` | group id / contig basename (no `.fasta`) |
| `RawData_1` / `RawData_2` | paired reads (suffix omitted -> `{name}_{1\|2}.fq.gz`) |
| `Virus_AA` / `Virus_NT` / `Virus_Rf` | **the DB actually used for this contig**; a bare name (e.g. `Virus_AA_20261025`) is resolved under `Database_Dir` with `.fasta/.fa`; full paths also accepted |

Rules:

- specified in the sample table -> **it wins** (the log prints the three DBs before each contig);
- empty -> falls back to the global key -> then to "auto-pick latest";
- named but missing under `Database_Dir` -> hard error (never silently swaps to another DB);
- different DBs across rows of the same contig -> hard error (blastx runs once per contig).

Example:

```
Group | Contig     | RawData_1  | RawData_2  | Virus_AA           | Virus_NT           | Virus_Rf
1     | Mix_1_10g  | Mix_1_10g  | Mix_1_10g  | Virus_AA_20261025  | Virus_NT_20261025  | Virus_NT_Rf_20261126
```

---

## 6. Running

```bash
conda activate virusdetect
cd /mnt/g/virusdetect/WSL_20261128

python3 run_virusdetect.py \
    -i /mnt/g/virusdetect/Input.xlsx \
    -o /mnt/g/virusdetect/Output \
    --clean
```

### What `--clean` removes now

| Scope | Items |
|---|---|
| Output files | `{out}/Group_*`, `{out}/_tmp_reads_*` |
| Run-folder cache | `{out}/_Databases` (Diamond DB; or the `--db-dir` directory) |
| Environment cache | `~/vd_cache/blast_db` (BLAST DBs), `~/vd_cache/bt2` (legacy bowtie2 index) |

Each removal is logged with its freed size:

```
[INFO] --clean: wiping built databases and indexes
[CLEAN] removed: /mnt/g/virusdetect/Output/_Databases (162.8 MB)
[CLEAN] removed: /home/user/vd_cache/blast_db (1.2 GB)
```

> Consequence: `--clean` always rebuilds the BLAST/Diamond DBs, costing extra minutes.
> That is the price of "never reuse a stale DB after swapping references".

### Common options

| Option | Meaning |
|---|---|
| `--threads` | total threads (auto) |
| `--db-dir` | DB cache dir (default `{out}/_Databases`) |
| `-o/--output` | output dir |
| `--blastx-evalue` / `--blastn-evalue` | thresholds |
| `--parallel-samples` | samples mapped in parallel |
| `--coverage-map-mode {combined,single-ref}` | coverage mapping mode |

---

## 7. Outputs

```
{out}/Group_<gid>/<contig_stem>/
├── 2_BlastX_Results/
│   ├── <stem>.csv                    # Diamond hits (with tier)
│   └── Candidate_virus_Tier1..4      # contig sequences per tier
├── 3_BlastN_Results/
│   ├── <stem>_N_NT_all.csv           # N
│   ├── <stem>_D_NT_diamond.csv       # D
│   ├── <stem>_R_Rf_all.csv           # R
│   ├── <stem>_DR_Rf_diamond.csv      # DR
│   ├── *.hits.fasta                  # hit sequences per route
│   └── <stem>_CrossValidation.csv    # evidence per contig
└── 4_Coverage/
    ├── <stem>_Confirmed_Virus.csv    # confirmed viruses + full contig sequence
    ├── <stem>_Contig_Summary.csv     # per-contig verdict
    ├── <stem>_Coverage_Summary.csv   # per-reference coverage
    ├── <stem>_Decision_Summary.csv   # decision path
    ├── <stem>_Evidence_Detail.csv    # evidence detail (+ Self_Mean_Depth / Self_Breadth)
    ├── <stem>_Table_All_Contigs.csv  # all-contig summary table (18 columns, see below)
    ├── <stem>_Table_<verdict>.csv    # per-verdict detail tables (Confirmed_Virus / EVE_Candidate / Candidate_EVE_or_Recombination / ...)
    ├── EVE_Prefilter.csv / Rule_Catalog.csv
    ├── <stem>_Contig_Database*.fasta / <stem>_reference_Database*.fasta
    ├── _bt2_idx*                     # bowtie2 index (in output dir; removed by --clean)
    └── plots/ EVE/ Candidate/ Candidate_EVE_or_Recombination/  # plots by verdict
```

### Per-verdict contig detail tables (`*_Table_*.csv`, added 2026-11-28)

Each sample writes, inside `4_Coverage/`:

- `<stem>_Table_All_Contigs.csv` — one row per contig, sorted by NT depth (descending);
- `<stem>_Table_<verdict>.csv` — the same rows split by verdict (`Confirmed_Virus`, `Probable_Virus`, `EVE_Candidate`, `Candidate_EVE_or_Recombination`, `Uncertain_Candidate`, …), written only when that verdict has contigs.

Columns (18, ready for a supplementary table):

| Column | Meaning |
|---|---|
| `Contig` | contig ID |
| `Virus` | description of the best NT reference (GenBank title, accession prefix removed) |
| `Classification` / `Confidence` | verdict / confidence |
| `Contig_Length_bp` | contig length |
| `Self_Mean_Depth_x` / `Self_Breadth_pct` | reads mapped back to the contig itself: mean depth / breadth |
| `NT_GenBank` | NT reference accession |
| `NT_Contig_Mean_x` / `NT_Contig_Breadth_pct` | mean depth / breadth of this contig on the NT reference |
| `NT_Ref_Breadth_pct` | breadth of the whole NT reference covered by reads |
| `RF_GenBank` | RF reference accession |
| `RF_Contig_Mean_x` / `RF_Contig_Breadth_pct` | mean depth / breadth of this contig on the RF reference |
| `Pident_pct` | identity to the NT reference |
| `Diamond_Tier` | Diamond hit tier (1 = best, e = 0) |
| `EVE_Level` | EVE assessment level |
| `Rule_ID` | rule that fired (R01–R11) |

> The two `Self_*` columns were previously only used in the three-panel plot title and never written out. Since 2026-11-28 they are stored in `cs` and reported both in `Evidence_Detail.csv` and in these tables. With `--no-three-panel-plots` the two columns stay empty, because the reads→contig mapping is skipped.

### Verdict codes

| Code | Class | Meaning |
|---|---|---|
| R01 | `Confirmed_Virus` | confirmed (Diamond + DN + DR + full coverage) |
| R02 | `Probable_Virus` | likely virus |
| R03 | `Suspect_NT_Reference` | NT hit without protein/Rf support |
| R04 | `RF_Supported_Virus` | supported by a full-length RF hit |
| R05 | `EVE_Candidate` | endogenous viral element candidate |
| R06 | `Recombination_Candidate` | recombination candidate (output goes to `Candidate_EVE_or_Recombination/`) |
| R07 | `Distant_Virus_Candidate` | distant relative |
| R08 | `Low_Abundance_Candidate` | low abundance |
| R09 | `Uncertain_Candidate` | uncertain |
| R10 | `No_Hit` | no hit |
| R11 | `Candidate_EVE_or_Recombination` | **NT-only support**: reads cover the NT reference (>=90%) but the RF reference much less (<70% of NT breadth) while DR hits exist -> NT entry likely mislabeled (host insertion / EVE) or recombination; overlap<50% favours recombination (0.65), else 0.70. Output goes to `Candidate_EVE_or_Recombination/` |

Thresholds live in `coverage/Coverage_Rules.py`.

---

## 8. The three speedups in this build (no parameter/threshold change)

| Item | What | File |
|---|---|---|
| **P1a** | Depth-difference accumulation via numpy `int64` and `np.cumsum`; still returns a Python list; pure-Python fallback without numpy | `Coverage_Mapping.py` |
| **P2** | SAM parsed as bytes (no per-line decode, 1 MB buffer); CIGAR via a single byte scan instead of regex + tuple list | `Coverage_Mapping.py` |
| **P3** | bowtie2 gets `--mm` (memory-mapped index, same alignments) | `Coverage_Mapping.py` |

Equivalence verified: CIGAR scan vs the original regex (2006 cases identical), numpy vs pure-Python depth
(200k positions identical), bytes SAM parsing (per-position depth identical).
**P0 (relocating intermediates/indexes off `/mnt/g`) is intentionally not applied**; indexes stay in `4_Coverage/_bt2_idx*`.

---

## 9. FAQ

**Results did not change after swapping a DB?**
`--clean` now deletes the DB root and `~/vd_cache`; and cache validation uses the reference sha256 (a replaced file is detected even if size/mtime are preserved). If in doubt, delete `~/vd_cache/blast_db` and rerun.

**`makeblastdb` / `diamond` not found?**
Inactive environment: `conda activate virusdetect`, then `which diamond makeblastdb blastn bowtie2`.

**Too slow?**
1) keep only higher-plant virus DBs; 2) point `--db-dir` at ext4 (e.g. `~/vd_db`); 3) lower `--parallel-samples`; 4) make sure numpy is installed (P1a uses it).

**Disk usage?**
`~/vd_cache/blast_db`, `4_Coverage/_bt2_idx*`, `*_Database*.fasta`, `*.hits.fasta`. `--clean` removes the first two plus the output tree.

**Phage/algal hits appear in results?**
The current `Virus_AA`/`Virus_NT` DBs contain those sequences. Rebuild with the higher-plant filter (taxid 3193, section 4) to exclude them.

**HPC**: no Slurm template ships with this directory; wrap `run_virusdetect.py` in your own `sbatch` script (all four stages run serially inside one job).
