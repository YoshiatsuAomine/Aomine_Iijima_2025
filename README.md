
## Repository Overview

This repository contains the bioinformatics analysis code used in the manuscript:

> ** Paper title **  
> Yoshiatsu Aomine, Koki Sakurai, Masaya Yamaguchi, Miwa Sasai, Yoshinobu Oyama, Takaaki Ozawa, Fan-Yan Wei, Takatoshi Hikida, Yoshihiro Yoneda, Noah S. Butler, Tomohiro Kurosaki, Bojan Polić, Marc Schmidt-Supprian, Masahiro Oka, Toyomasa Katagiri, Norifumi Iijima*  
> *(Manuscript submitted / under revision)*

All scripts and Jupyter notebooks included here were used for preprocessing, differential expression analysis, repertoire profiling, and visualization of **single-cell RNA-seq (scRNA-seq)**, **single-cell TCR-seq (scTCR-seq)**, **bulk TCR-seq**, and **bulk RNA-seq** datasets derived from human and mouse samples.

---

## Data Availability

Raw sequencing data generated in this study have been deposited in the DDBJ Sequence Read Archive (DRA) under BioProject accession **`PRJDB37919`**:

* **Bulk TCRαβ sequencing:** `DRR791764`–`DRR791779`
* **scRNA sequencing of T cells:** `DRR791780`, `DRR791781`
* **scTCRαβ sequencing of T cells:** `DRR791782`, `DRR791783`
* **scRNA sequencing of whole cell populations in the trigeminal ganglion (TG):** `DRR791784`
* **Bulk RNA sequencing:** `DRR1301667`–`DRR1301678`

---

## File Descriptions

### Environment Configuration
* `scRNA-seq_full_env.yml`  
  Conda environment specification file containing all Python packages and dependencies used for scRNA-seq and scTCR-seq analyses.
* `R_sessionInfo.txt`  
  Complete R session information detailing the R version and exact package versions used for R-based downstream analyses.

### scRNA-seq & scTCR-seq Analysis (Python & R)
* `human_scRNAseq_Conversion_to_h5ad.R`  
  R script for converting human scRNA-seq Seurat objects into `.h5ad` format for downstream analysis in Python.
* `human_scRNAseq_analysis.ipynb`  
  Jupyter notebook for downstream analysis and visualization of human scRNA-seq datasets.
* `scRNAseq_scTCRseq_preanalysis.ipynb`  
  Jupyter notebook for quality control, filtering, normalization, and preprocessing of mouse scRNA-seq and scTCR-seq datasets.
* `scRNAseq_scTCRseq_analysis1.ipynb`  
  Jupyter notebook for primary clustering, cell-type annotation, and gene expression analysis of mouse scRNA-seq/scTCR-seq data.
* `scRNAseq_scTCRseq_analysis2.ipynb`  
  Jupyter notebook for secondary sub-clustering, clonal expansion analysis, and transcriptional profiling of mouse scRNA-seq/scTCR-seq data.
* `scRNAseq_scTCRseq_analysis3.ipynb`  
  Jupyter notebook for additional comparative analyses and figure generation from mouse scRNA-seq/scTCR-seq datasets.

### Bulk TCR-seq Analysis (Shell & R)
* `TCRseq_mixcr_STAR.sh`  
  Shell script for raw bulk TCR-seq read alignment and clonotype extraction using MiXCR and STAR.
* `TCRseq_preanalysis.R`  
  R script for filtering, formatting, and preprocessing MiXCR clonotype outputs prior to downstream visualization.
* `TCRseq_Donut.R`  
  R script for analyzing TCR clonal distribution and generating clonal composition donut plots.
* `TCRseq_Table.R`  
  R script for summarizing shared and unique TCR clonotypes and generating summary tables across samples.

### Bulk RNA-seq Analysis (Shell & R)
* `bulk_RNAseq_nf-core.sh`  
  Shell script for processing raw bulk RNA-seq FASTQ files via the `nf-core/rnaseq` pipeline.
* `bulk_RNAseq_DEG_analysis.R`  
  R script for differential expression analysis (edgeR), PCA, volcano plot visualization, and gene set enrichment analysis (fgsea).

---

### System Requirements
* **OS:** Linux — Ubuntu 24.04.4 LTS (Noble Numbat) via WSL2 on Windows (`6.6.87.2-microsoft-standard-WSL2`)
* **Note:** Shell scripts (`.sh`) for raw data processing and the Conda environment (`scRNA-seq_full_env.yml`) were exported and tested on Ubuntu 24.04.4 LTS (WSL2). Users on native Linux should generally be able to run them directly, while users on macOS or Windows may need to use WSL2, Docker, or Singularity.
```[span_3](start_span)[span_3](end_span)



