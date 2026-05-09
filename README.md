# AD Immunometabolic Subtypes — Analysis Code & Data

[![R Version](https://img.shields.io/badge/R-%E2%89%A5%204.5.0-blue)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

This repository accompanies the manuscript:

> **"Machine Learning-Driven Discovery of Immunometabolic Subtypes and Diagnostic Biomarkers in Alzheimer's Disease"**
>
> *Submitted to Brain Sciences (MDPI)*

---

## Overview

This repository provides the complete R analysis pipeline that:

1. Preprocesses three GEO microarray datasets (GSE33000, GSE44770, GSE106241)
2. Performs differential expression analysis (limma) and WGCNA
3. Identifies core diagnostic genes via three machine learning algorithms (Random Forest, LASSO, SVM-RFE)
4. Constructs and externally validates a 6-gene diagnostic nomogram (AUC > 0.95)
5. Classifies AD patients into two immunometabolic subtypes via consensus clustering
6. Characterizes subtype-specific immune infiltration (CIBERSORT), signaling pathways (GSVA), and candidate drugs (CMap)
7. Builds a TF-Gene-miRNA regulatory network

---

## Repository Structure

```
GitHub_Release/
├── AD_Analysis_Public.R    # Main analysis script (21 sections)
├── README.md               # This file
└── data/                   # Raw input data files
    ├── AD-GSE33000/
    │   ├── GSE33000_raw_data.txt              # Raw expression matrix (GPL4372)
    │   ├── GSE33000_表达矩阵.csv              # Formatted expression matrix for ML
    │   ├── DEG/
    │   │   └── GSE33000-AD.txt.gz             # GEO series matrix (for DEG analysis)
    │   ├── WGCNA/
    │   │   └── GSE33000_group-WGCNA.csv       # Trait data for WGCNA
    │   ├── 韦恩图/
    │   │   ├── 输入数据DEG_WGCNA.csv           # DEG & WGCNA gene lists for Venn
    │   │   └── 输入数据SVM_LASSO_RF.csv        # SVM/LASSO/RF gene lists for Venn
    │   ├── 机器学习/
    │   │   ├── 核心基因集.csv                  # Core gene set (shared)
    │   │   ├── RF算法/
    │   │   │   ├── GSE33000_表达矩阵.csv       # RF input matrix
    │   │   │   ├── 核心基因集.csv              # RF gene list
    │   │   │   └── 分类信息.csv                # RF class labels
    │   │   ├── LASSO算法/
    │   │   │   ├── 表达矩阵.csv                # LASSO input matrix
    │   │   │   └── 分类文件.csv                # LASSO class labels
    │   │   └── SVM算法/
    │   │       ├── msvmRFE.R                   # SVM-RFE helper functions
    │   │       └── 处理后数据.csv              # SVM input data
    │   ├── ROC曲线及相关性分析/
    │   │   └── 输入文件（多基因）.csv          # Multi-gene ROC input
    │   ├── 模型构建及验证/
    │   │   └── 输入文件.csv                    # Nomogram model input
    │   ├── 小提琴图/
    │   │   ├── 输入文件.csv                    # Violin plot data (training)
    │   │   └── 核心基因表达矩阵.csv            # Subtype violin expression
    │   ├── 免疫浸润分析/
    │   │   ├── CIBERSORT.R                     # CIBERSORT source code
    │   │   ├── LM22.txt                        # LM22 signature matrix
    │   │   ├── 表达矩阵.csv                    # Immune infiltration input
    │   │   └── 分组.csv                        # Group labels
    │   ├── 蝴蝶图/
    │   │   └── 核心基因.csv                    # Core gene expression (butterfly)
    │   ├── CC聚类分型/
    │   │   └── 输入文件.csv                    # Consensus clustering input
    │   ├── GSVA分析/
    │   │   ├── h.all.v2026.1.Hs.symbols.gmt   # MSigDB Hallmark gene sets
    │   │   └── 表达矩阵.csv                    # GSVA input matrix
    │   └── cmap药物靶点预测/
    │       ├── 表达矩阵.csv                    # CMap input expression
    │       ├── 亚型分类.csv                    # Subtype labels
    │       ├── cluster1.gct                    # CMap result — Cluster 1
    │       └── cluster2.gct                    # CMap result — Cluster 2
    ├── AD-GSE44770/
    │   ├── GSE44770_originalDataFile_PFC.txt   # Raw expression matrix (GPL4372)
    │   ├── ROC曲线/
    │   │   └── 输入文件（多基因）.csv          # Validation ROC input
    │   ├── 模型验证/
    │   │   ├── 训练集.csv                      # Training set (for validation model)
    │   │   └── 验证集.csv                      # Validation set
    │   └── 小提琴图/
    │       └── 输入文件.csv                    # Validation violin data
    ├── AD-GSE106241/
    │   └── GSE106241_series_matrix.txt         # Raw series matrix (GPL24170)
    └── TF-Gene-miRNA网络/
        ├── networkanalyst_0.json               # TF-Gene interactions (ChEA3)
        └── networkanalyst_1.json               # miRNA-Gene interactions (TarBase v9.0)
```

---

## Data Sources

| Dataset   | Platform | Samples          | Source |
|-----------|----------|------------------|--------|
| GSE33000  | GPL4372  | 310 AD + 157 ND  | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE33000) |
| GSE44770  | GPL4372  | 129 AD + 101 ND  | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE44770) |
| GSE106241 | GPL24170 | 55 AD            | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106241) |

**Reference files:**
- `LM22.txt` — CIBERSORT LM22 immune cell signature matrix (Newman et al., 2015)
- `h.all.v2026.1.Hs.symbols.gmt` — MSigDB Hallmark gene sets (v2026.1)
- `CIBERSORT.R` — CIBERSORT R implementation (https://cibersort.stanford.edu/)
- `msvmRFE.R` — SVM-RFE helper functions for feature selection

---

## Required R Packages

Run the following to install all required packages:

```r
# CRAN packages
install.packages(c(
  "tidyverse", "dplyr", "stringr", "ggplot2", "ggpubr", "ggrepel",
  "pheatmap", "corrplot", "randomForest", "glmnet", "e1071", "caret",
  "rms", "pROC", "RColorBrewer", "ggsci", "car", "cowplot",
  "jsonlite", "pbapply", "parallel", "data.table", "tibble", "tidyr",
  "ggvenn", "eulerr", "scales", "broom", "VennDiagram", "grid",
  "linkET", "WGCNA", "pcutils", "ggstatsplot", "PMCMRplus"
))

# Bioconductor packages
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c(
  "GEOquery", "limma", "impute", "clusterProfiler", "org.Hs.eg.db",
  "enrichplot", "ConsensusClusterPlus", "GSVA", "GSEABase", "sigFeature"
))
```

---

## How to Run

1. **Open** `AD_Analysis_Public.R` in RStudio (recommended) or any R environment.

2. **Set the working directory** to the `GitHub_Release/` folder:
   ```r
   setwd("path/to/GitHub_Release")
   ```

3. **Run sections sequentially.** Each section begins with a clearly marked header:
   - Sections 1–3: Data preprocessing (GSE33000, GSE44770, GSE106241)
   - Sections 4–7: DEG → WGCNA → Venn → GO/KEGG enrichment
   - Sections 8–9: Machine learning (RF, LASSO, SVM-RFE) → Intersection
   - Sections 10–13: ROC → VIF → Nomogram → External Validation
   - Sections 14–16: Violin plots → CIBERSORT → Butterfly plot
   - Sections 17–19: Consensus clustering → GSVA → Pathology correlation
   - Sections 20–21: CMap drug prediction → TF-miRNA network
   - Section 22: R package version report

4. **Intermediate files** generated by earlier sections are written to the subdirectories under `./data/` and are automatically available to downstream sections.

---

## Key Results

| Metric | Training (GSE33000) | Validation (GSE44770) |
|--------|---------------------|------------------------|
| AUC    | > 0.95              | > 0.95                 |
| C-index| Model-based         | Model-based            |

**6 Core Diagnostic Genes:** RPS27P4, DUX4, NPC2, PPM1H, RELA, VIP

**Molecular Subtypes:**
- **Subtype 1** — "Immune suppression-metabolic exhaustion" (204 patients)
- **Subtype 2** — "Immune activation-pro-inflammatory compensation" (106 patients)

**Candidate Drugs:**
- Subtype 1: Dinaciclib (CDK inhibitor)
- Subtype 2: Clebopride (Dopamine D2 receptor antagonist)

---

## Data Availability Statement

The raw microarray data analyzed in this study are publicly available at the NCBI Gene Expression Omnibus (GEO):
- GSE33000: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE33000
- GSE44770: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE44770
- GSE106241: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106241

All analysis code and processed input files required to reproduce the results are provided in this repository.

---

## License

This project is licensed under the MIT License. See the paper for terms regarding data reuse and citation requirements.

---

## Contact

For questions regarding the code or data, please contact the corresponding author of the manuscript.
