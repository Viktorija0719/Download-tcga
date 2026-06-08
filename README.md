# TCGA Multi-Omics GDC Download Workflow

This workflow downloads matched TCGA multi-omics data from the Genomic Data Commons (GDC), builds a matched sample cohort, downloads associated clinical/sample metadata, and converts downloaded files into analysis-ready CSV/TSV tables.

The workflow was developed for use on the RTU HPC/PBS cluster, where `gdc-client` is executed inside a Singularity Ubuntu 20.04 container.

---

## What this workflow does

For a selected TCGA project (e.g. `TCGA-BRCA`), it downloads and processes selected modalities:

- RNA expression
- miRNA expression
- SNV / somatic mutation data
- DNA methylation

General workflow:

```text
Query GDC file metadata
        ↓
Select Primary Tumor samples
        ↓
Normalize barcodes to 16-character TCGA sample IDs
        ↓
Find samples shared across selected modalities
        ↓
Download clinical/sample metadata for matched cases
        ↓
Create GDC manifests
        ↓
Download files using gdc-client
        ↓
Convert downloaded files to TSV/CSV tables
```

Matching is done at the **16-character TCGA sample barcode** level, e.g.:

```text
TCGA-3C-AAAU-01A
```

---

## Everyday use

### 1. Edit run_download.pbs

For each new project, update three places in `run_download.pbs`:

**PBS header** (lines 2 and 8):
```bash
#PBS -N tcga_brca_gdc
#PBS -o /path/to/Download_tcga/tcga_brca_gdc.pbs.log
```

**User settings** section:
```bash
PROJECT_DIR="/path/to/Download_tcga"
OUTDIR="${PROJECT_DIR}/tcga_brca"
SIF="/path/to/containers/ubuntu20.04.sif"
GDC_BIN="/path/to/tools/gdc-client/gdc-client"
```

**Project argument** (near end of file):
```bash
python3 "${SCRIPT}" \
  --outdir "${OUTDIR}" \
  --project TCGA-BRCA \
  --modalities rna mirna snv methylation \
  --n-processes 8
```

### 2. Submit PBS job

```bash
cd /path/to/Download_tcga
qsub run_download.pbs
```

---

## One-time setup

### 1. Clone repository

```bash
git clone https://github.com/Viktorija0719/Download_tcga.git
cd Download_tcga
```

### 2. Create conda environment

Load conda module:

```bash
module load anaconda/conda-24.9.2
```

Create environment:

```bash
conda create -n tcga_gdc python=3.11 pandas requests -c conda-forge -y
```

Activate:

```bash
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate tcga_gdc
```

Test:

```bash
python3 -c "import pandas, requests; print('Python dependencies OK')"
```


### 3. Download GDC Data Transfer Tool

Download from the GDC (https://gdc.cancer.gov/access-data/gdc-data-transfer-tool). 

Recommended location:

```bash
mkdir -p /path/to/tools/gdc-client
cd /path/to/tools/gdc-client
wget https://gdc.cancer.gov/system/files/public/file/gdc-client_2.3_Ubuntu_x64-py3.8-ubuntu-20.04.zip
```

Unzip:

```bash
unzip gdc-client_2.3_Ubuntu_x64-py3.8-ubuntu-20.04.zip
unzip gdc-client_2.3_Ubuntu_x64.zip
```

Make executable:

```bash
chmod +x /path/to/tools/gdc-client/gdc-client
```

#### Important HPC issue

Running the binary directly may fail with:

```text
GLIBC_2.29 not found
```

This means the HPC system libraries are too old for the downloaded `gdc-client`. The solution is to run it inside a Singularity Ubuntu 20.04 container.

### 4. Create Singularity container

Load Singularity:

```bash
module load singularity/3.11.4
```

Create container directory:

```bash
mkdir -p /path/to/containers
```

Pull Ubuntu 20.04:

```bash
singularity pull /path/to/containers/ubuntu20.04.sif docker://ubuntu:20.04
```

Test:

```bash
singularity exec /path/to/containers/ubuntu20.04.sif cat /etc/os-release
```

Test `gdc-client` inside the container:

```bash
singularity exec \
  -B /path/to:/path/to \
  -B /tmp:/tmp \
  /path/to/containers/ubuntu20.04.sif \
  /path/to/tools/gdc-client/gdc-client --help
```


### 5. Create gdc-client wrapper

Create a wrapper script so `gdc-client` can be called like a normal executable:

```bash
mkdir -p ~/bin

cat > ~/bin/gdc-client-singularity << 'EOF'
#!/usr/bin/env bash

SIF="$HOME/containers/ubuntu20.04.sif"
GDC_BIN="/path/to/tools/gdc-client/gdc-client"

singularity exec \
  -B /path/to:/path/to \
  -B /tmp:/tmp \
  "$SIF" "$GDC_BIN" "$@"
EOF

chmod +x ~/bin/gdc-client-singularity
export PATH="$HOME/bin:$PATH"
```

Test the wrapper:

```bash
gdc-client-singularity --help
```

### 6. Configure run_download.pbs

Edit the paths at the top of `run_download.pbs` to match your environment:

```bash
PROJECT_DIR="/path/to/Download_tcga"
SIF="/path/to/containers/ubuntu20.04.sif"
GDC_BIN="/path/to/tools/gdc-client/gdc-client"
```

---

## Directory layout

### Working directory

```text
Download_tcga/
├── run_tcga_download.py
├── tcga_gdc/
│   ├── cli.py
│   ├── workflow.py
│   └── ...
├── run_download.pbs
├── bin/
│   └── gdc-client-singularity      ← auto-created by PBS script
├── tmp/                             ← TMPDIR for PyInstaller extractions
├── singularity_cache/
└── tcga_[project name]
```

Global tools stored outside the project directory:

```text
/path/to/
├── containers/
│   └── ubuntu20.04.sif
└── tools/
    └── gdc-client/
        └── gdc-client
```

---

## Testing

Before submitting a large PBS job, verify the metadata query and manifest generation without downloading:

```bash
cd /path/to/Download_tcga

module load anaconda/conda-24.9.2
module load singularity/3.11.4

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate tcga_gdc

python3 run_tcga_download.py \
  --outdir tcga_acc \
  --project TCGA-ACC \
  --modalities rna mirna snv methylation \
  --gdc-client gdc-client-singularity \
  --n-processes 8 \
  --no-download
```

This creates `metadata/` and `manifests/` but does not download data.

---

## Extra resources

- [GDC Data Portal](https://portal.gdc.cancer.gov/)
- [Introduction to TCGA (YouTube playlist)](https://www.youtube.com/watch?v=A22GGEQWagc&list=PLjrAghuQ9RiRNqpPDYwY8xqUgzg-Wc6XL&index=1)
- [TCGA data download tutorial (BTEP Coding Club 2024)](https://bioinformatics.ccr.cancer.gov/docs/btep-coding-club/CC2024/TCGA/TCGA_download/)
- [Downloading gene expression data from TCGA using R](https://ngs101.com/how-to-download-gene-expression-data-from-tcga-and-gtex-using-r-a-complete-guide-for-cancer-genomics-research/)
- [GDC API Python examples](https://docs.gdc.cancer.gov/API/Users_Guide/Python_Examples/)

