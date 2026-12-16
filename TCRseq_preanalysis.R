#!/usr/bin/env Rscript
# Merge MiXCR clonotype tables across samples and aggregate read counts by V_J_CDR3aa

suppressPackageStartupMessages({
  library(tidyverse)
  library(readr)
})

sample_lists <- list(
  CD4 = c("CD4_Br_S6", "CD4_SK_S8", "CD4_SP_S1", "CD4_Stem_S7", "CD4_TG_S10", "Na_SP_CD4_S32", "Na_TG_CD4_S30", "CD4_Br_TG_S6_L001"),
  CD8 = c("CD8_Br_S1", "CD8_SK_S4", "CD8_SP_S5", "CD8_Stem_S3", "CD8_TG_S2", "Na_SP_CD8_S33", "Na_TG_CD8_S31", "Tet_TG+Br_CD8_S1_L001")
)

for (cd_subset in names(sample_lists)) {
  namelist <- sample_lists[[cd_subset]]
  
  for (tcr_chain in c("A", "B")) {
    data_list <- list()
    
    # Load MiXCR clone tables for each sample
    for (name in namelist) {
      file_path <- paste0(name, "_output.clones_TR", tcr_chain, ".tsv")
      if (file.exists(file_path)) {
        data_list[[name]] <- read_tsv(file_path, col_types = cols(.default = "c"), show_col_types = FALSE) %>%
          mutate(Sample = name)
      } else {
        warning("File not found: ", file_path)
      }
    }
    
    if (length(data_list) == 0) next
    
    # Standardize V/J gene names and construct V_J_CDR3aa clonotype identifier
    data_list <- map(data_list, function(df) {
      df %>%
        select(allVHitsWithScore, allJHitsWithScore, aaSeqCDR3, nSeqCDR3, readCount) %>%
        mutate(
          allVHitsWithScore = str_remove(allVHitsWithScore, "\\*.*$"),
          allJHitsWithScore = str_remove(allJHitsWithScore, "\\*.*$"),
          V_J_CDR3aa = paste(allVHitsWithScore, allJHitsWithScore, aaSeqCDR3, sep = "_"),
          readCount = as.numeric(readCount)
        ) %>%
        select(V_J_CDR3aa, allVHitsWithScore, allJHitsWithScore, aaSeqCDR3, nSeqCDR3, readCount)
    })
    
    # Extract unique clonotype metadata
    unique_vj_cdr3 <- bind_rows(data_list) %>%
      select(V_J_CDR3aa, allVHitsWithScore, allJHitsWithScore, aaSeqCDR3, nSeqCDR3) %>%
      distinct(V_J_CDR3aa, .keep_all = TRUE)
    
    # Sum read counts per clonotype within each sample and join to summary table
    for (sample in names(data_list)) {
      temp_df <- data_list[[sample]] %>%
        group_by(V_J_CDR3aa) %>%
        summarise(!!sample := sum(readCount, na.rm = TRUE), .groups = "drop")
      
      unique_vj_cdr3 <- unique_vj_cdr3 %>%
        left_join(temp_df, by = "V_J_CDR3aa")
    }
    
    write_csv(unique_vj_cdr3, paste0("output_", cd_subset, "_TCR-", tcr_chain, ".csv"))
  }
}
