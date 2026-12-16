#!/usr/bin/env Rscript
# Convert GSE197289 human trigeminal ganglion snRNA-seq data (RDS/CSV) to h5ad format

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratDisk)
  library(R.utils)
})

# Input and output file paths
meta_file   <- "GSE197289_snRNA-seq_human_barcode_meta.csv.gz"
counts_file <- "GSE197289_snRNA-seq_human_raw_counts.RDS.gz"
out_prefix  <- "Neuron2022_Human_TG"

# Load metadata and raw count matrix
meta_data <- read.csv(gzfile(meta_file), stringsAsFactors = FALSE)
rownames(meta_data) <- meta_data$V1

tmp_file <- tempfile(fileext = ".rds")
gunzip(counts_file, destname = tmp_file, overwrite = TRUE, remove = FALSE)
counts_matrix <- readRDS(tmp_file)

if (!all(meta_data$V1 %in% colnames(counts_matrix))) {
  stop("meta_data$V1 does not match the cell names in counts_matrix.")
}
meta_data <- meta_data[colnames(counts_matrix), , drop = FALSE]

# Create Seurat object and convert Assay5 to legacy Assay for SeuratDisk compatibility
seurat_obj <- CreateSeuratObject(counts = counts_matrix, meta.data = meta_data)

convert_to_legacy_assay <- function(obj) {
  assay_data <- GetAssayData(obj, layer = "counts")
  
  if ("data" %in% Layers(obj[["RNA"]])) {
    norm_data <- GetAssayData(obj, layer = "data")
    if (all(norm_data == 0)) {
      legacy_assay <- CreateAssayObject(counts = assay_data)
    } else {
      legacy_assay <- CreateAssayObject(counts = assay_data, data = norm_data)
    }
  } else {
    legacy_assay <- CreateAssayObject(counts = assay_data)
  }
  
  obj[["RNA"]] <- legacy_assay
  return(obj)
}

seurat_obj <- convert_to_legacy_assay(seurat_obj)
seurat_obj <- NormalizeData(seurat_obj)
seurat_obj <- FindVariableFeatures(seurat_obj)
DefaultAssay(seurat_obj) <- "RNA"

# Save as h5Seurat and convert to h5ad
h5seurat_file <- paste0(out_prefix, ".h5Seurat")
SaveH5Seurat(seurat_obj, filename = h5seurat_file, overwrite = TRUE)
Convert(h5seurat_file, dest = "h5ad", overwrite = TRUE)

message("Conversion to h5ad complete: ", out_prefix, ".h5ad")
