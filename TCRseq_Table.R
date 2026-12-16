#!/usr/bin/env Rscript
# Calculate pairwise shared and unique TCR clonotype read counts and ratios across samples

suppressPackageStartupMessages({
  library(dplyr)
  library(scales)
})

tcr_options <- c("A", "B")
namelists <- list(
  CD4 = c("CD4_Br_S6", "CD4_SK_S8", "CD4_SP_S1", "CD4_Stem_S7", "CD4_TG_S10", "Na_SP_CD4_S32", "Na_TG_CD4_S30", "CD4_Br_TG_S6_L001"),
  CD8 = c("CD8_Br_S1", "CD8_SK_S4", "CD8_SP_S5", "CD8_Stem_S3", "CD8_TG_S2", "Na_SP_CD8_S33", "Na_TG_CD8_S31", "Tet_TGandBr_CD8_S1_L001")
)

excluded_patterns <- list(
  CD4 = list(
    character(0),
    c("Na_SP_CD4_S32"),
    c("Na_TG_CD4_S30"),
    c("Na_SP_CD4_S32", "Na_TG_CD4_S30")
  ),
  CD8 = list(
    character(0),
    c("Na_SP_CD8_S33"),
    c("Na_TG_CD8_S31"),
    c("Na_SP_CD8_S33", "Na_TG_CD8_S31")
  )
)

metadata_cols <- c("V_J_CDR3aa", "allVHitsWithScore", "allJHitsWithScore", "aaSeqCDR3", "nSeqCDR3")

for (tcr in tcr_options) {
  for (cd in names(namelists)) {
    input_file <- paste0("output_", cd, "_TCR-", tcr, ".csv")
    if (!file.exists(input_file)) next
    df <- read.csv(input_file, stringsAsFactors = FALSE)
    
    for (excluded_sample in excluded_patterns[[cd]]) {
      df_filtered <- df[rowSums(df[excluded_sample], na.rm = TRUE) == 0, ]
      sample_cols <- setdiff(colnames(df_filtered), c(metadata_cols, excluded_sample))
      
      pair_list <- list()
      for (i in sample_cols) {
        for (j in sample_cols) {
          if (i != j) {
            is_pos_i <- !is.na(df_filtered[[i]]) & df_filtered[[i]] > 0
            is_pos_j <- !is.na(df_filtered[[j]]) & df_filtered[[j]] > 0
            
            common_sum <- sum(df_filtered[[i]][is_pos_i & is_pos_j], na.rm = TRUE)
            unique_sum <- sum(df_filtered[[i]][is_pos_i & !is_pos_j], na.rm = TRUE)
            
            pair_list[[length(pair_list) + 1]] <- data.frame(
              Sample1 = i,
              Sample2 = j,
              Sum_of_Sample1_Counts_Common_to_Sample2 = common_sum,
              Sum_of_Sample1_Counts_Unique = unique_sum,
              stringsAsFactors = FALSE
            )
          }
        }
      }
      
      results <- bind_rows(pair_list) %>%
        mutate(
          total_counts = Sum_of_Sample1_Counts_Common_to_Sample2 + Sum_of_Sample1_Counts_Unique,
          Common_ratio = percent(Sum_of_Sample1_Counts_Common_to_Sample2 / total_counts, accuracy = 0.1),
          Unique_ratio = percent(Sum_of_Sample1_Counts_Unique / total_counts, accuracy = 0.1)
        ) %>%
        select(-total_counts)
      
      excluded_str <- paste(excluded_sample, collapse = "_")
      if (nzchar(excluded_str)) {
        excluded_str <- paste0("_", excluded_str)
      }
      
      output_filename <- paste0("Common_Unique_Table_", cd, "_TCR-", tcr, excluded_str, ".csv")
      write.csv(results, file = output_filename, row.names = FALSE)
    }
  }
}
