#!/usr/bin/env Rscript
# Generate pairwise TCR clonotype overlap tables and donut plots

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(gridExtra)
})

base_dir <- getwd()

# ==============================================================================
# Part 1: Export Shared (df1) and Unique (df2) TCR Clonotype Counts
# ==============================================================================
export_pair_counts <- function(df, namelist, tcr_chain, output_folder, exclude_samples = character(0)) {
  dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
  
  df_sub <- df
  for (ex_col in exclude_samples) {
    df_sub <- df_sub %>% filter(is.na(.data[[ex_col]]) | .data[[ex_col]] == 0)
  }
  
  for (sample1 in namelist) {
    for (sample2 in namelist) {
      df1 <- df_sub %>%
        filter(!is.na(.data[[sample1]]) & .data[[sample1]] > 0,
               !is.na(.data[[sample2]]) & .data[[sample2]] > 0) %>%
        select(V_J_CDR3aa, all_of(sample2))
      
      df2 <- df_sub %>%
        filter((is.na(.data[[sample1]]) | .data[[sample1]] == 0),
               !is.na(.data[[sample2]]) & .data[[sample2]] > 0) %>%
        select(V_J_CDR3aa, all_of(sample2))
      
      write.csv(
        df1,
        file.path(output_folder, paste0("df1_", sample1, "_exp_--", sample2, "_exp_", tcr_chain, ".csv")),
        row.names = FALSE
      )
      write.csv(
        df2,
        file.path(output_folder, paste0("df2_", sample1, "_non_--", sample2, "_exp_", tcr_chain, ".csv")),
        row.names = FALSE
      )
    }
  }
}

sample_configs <- list(
  CD4 = list(
    namelist = c("CD4_Br_S6", "CD4_SK_S8", "CD4_SP_S1", "CD4_Stem_S7", "CD4_TG_S10", "Na_SP_CD4_S32", "Na_TG_CD4_S30", "CD4_Br_TG_S6_L001"),
    sample3  = "Na_SP_CD4_S32",
    sample4  = "Na_TG_CD4_S30"
  ),
  CD8 = list(
    namelist = c("CD8_Br_S1", "CD8_SK_S4", "CD8_SP_S5", "CD8_Stem_S3", "CD8_TG_S2", "Na_SP_CD8_S33", "Na_TG_CD8_S31", "Tet_TGandBr_CD8_S1_L001"),
    sample3  = "Na_SP_CD8_S33",
    sample4  = "Na_TG_CD8_S31"
  )
)

for (cd in names(sample_configs)) {
  cfg <- sample_configs[[cd]]
  for (tcr in c("A", "B")) {
    input_csv <- file.path(base_dir, paste0("output_", cd, "_TCR-", tcr, ".csv"))
    if (!file.exists(input_csv)) next
    
    df <- read.csv(input_csv, stringsAsFactors = FALSE)
    prefix <- paste0(cd, "_TCR-", tcr)
    
    export_pair_counts(df, cfg$namelist, tcr, file.path(base_dir, prefix))
    export_pair_counts(df, cfg$namelist, tcr, file.path(base_dir, paste0(prefix, "_-", cfg$sample3)), c(cfg$sample3))
    export_pair_counts(df, cfg$namelist, tcr, file.path(base_dir, paste0(prefix, "_-", cfg$sample4)), c(cfg$sample4))
    export_pair_counts(df, cfg$namelist, tcr, file.path(base_dir, paste0(prefix, "_-", cfg$sample3, "_-", cfg$sample4)), c(cfg$sample3, cfg$sample4))
  }
}

# ==============================================================================
# Part 2: Generate Donut Charts
# ==============================================================================
tissue_map <- list(
  "Br"        = list(Sample1_list = c("CD4_Br_S6", "CD8_Br_S1"),                        color_palette = "red"),
  "TG"        = list(Sample1_list = c("CD4_TG_S10", "CD8_TG_S2"),                       color_palette = "orange"),
  "Stem"      = list(Sample1_list = c("CD4_Stem_S7", "CD8_Stem_S3"),                    color_palette = "gold"),
  "SK"        = list(Sample1_list = c("CD4_SK_S8", "CD8_SK_S4"),                        color_palette = "green"),
  "SP"        = list(Sample1_list = c("CD4_SP_S1", "CD8_SP_S5"),                        color_palette = "blue"),
  "Na_TG"     = list(Sample1_list = c("Na_TG_CD4_S30", "Na_TG_CD8_S31"),                color_palette = "salmon"),
  "Na_SP"     = list(Sample1_list = c("Na_SP_CD4_S32", "Na_SP_CD8_S33"),                color_palette = "slateblue"),
  "Tet_TG_Br" = list(Sample1_list = c("CD4_Br_TG_S6_L001", "Tet_TGandBr_CD8_S1_L001"),  color_palette = "deepskyblue")
)

color_palettes <- list(
  "red"         = c("red4", "red3", "red"),
  "orange"      = c("orange3", "orange2", "orange"),
  "gold"        = c("gold3", "gold2", "gold1"),
  "green"       = c("green4", "green3", "green2"),
  "blue"        = c("blue4", "blue3", "blue2"),
  "salmon"      = c("salmon3", "salmon2", "salmon"),
  "slateblue"   = c("slateblue4", "slateblue", "slateblue1"),
  "deepskyblue" = c("deepskyblue", "deepskyblue3", "deepskyblue4")
)
grey_palette <- c("grey51", "grey77", "grey88")

sample2_list <- c(
  "CD4_Br_S6", "CD4_Stem_S7", "CD4_SK_S8", "CD4_TG_S10", "CD4_SP_S1", "Na_TG_CD4_S30",
  "Na_SP_CD4_S32", "CD4_Br_TG_S6_L001", "CD8_Br_S1", "CD8_Stem_S3", "CD8_SK_S4", "CD8_TG_S2",
  "CD8_SP_S5", "Na_TG_CD8_S31", "Na_SP_CD8_S33", "Tet_TGandBr_CD8_S1_L001"
)

selection_list <- c("Original", "Original-Na_SP", "Original-Na_TG", "Original-Na_SP-Na_TG")

for (tissue in names(tissue_map)) {
  sample1_list  <- tissue_map[[tissue]]$Sample1_list
  color_palette <- tissue_map[[tissue]]$color_palette
  active_colors <- color_palettes[[color_palette]]
  fill_values   <- setNames(c(active_colors, grey_palette), c(active_colors, grey_palette))
  
  for (selection in selection_list) {
    work_dir <- file.path(base_dir, selection, paste0("same_with_", tissue))
    if (!dir.exists(work_dir)) next
    
    plot_list <- list()
    
    for (sample1 in sample1_list) {
      for (tcr in c("A", "B")) {
        for (sample2 in sample2_list) {
          file1 <- file.path(work_dir, paste0("df1_", sample1, "_exp_--", sample2, "_exp_", tcr, ".csv"))
          file2 <- file.path(work_dir, paste0("df2_", sample1, "_non_--", sample2, "_exp_", tcr, ".csv"))
          
          if (!(file.exists(file1) && file.exists(file2))) next
          
          sample1_clean <- sub("CD[48]_", "", sample1)
          sample2_clean <- sub("_[^_]*$", "", sample2)
          file_title    <- paste0("c=", sample1_clean, "_", sample2_clean, "_TCR", tcr)
          labs_title    <- paste0(sample2_clean, "_TCR", tcr)
          
          df1 <- read.csv(file1, header = TRUE)
          df2 <- read.csv(file2, header = TRUE)
          
          if (nrow(df1) == 0 && nrow(df2) == 0) {
            next
          } else if (nrow(df1) == 0) {
            colnames(df2)[2] <- "percentage"
            df_combined <- df2 %>%
              mutate(color = rep(grey_palette, length.out = n()))
          } else if (nrow(df2) == 0) {
            colnames(df1)[2] <- "percentage"
            df_combined <- df1 %>%
              mutate(color = rep(active_colors, length.out = n()))
          } else {
            colnames(df1)[2] <- "percentage"
            colnames(df2)[2] <- "percentage"
            
            df1 <- df1 %>%
              arrange(desc(percentage)) %>%
              mutate(df = "df1", V_J_CDR3aa = as.character(V_J_CDR3aa), color = rep(active_colors, length.out = n()))
            
            df2 <- df2 %>%
              arrange(desc(percentage)) %>%
              mutate(df = "df2", V_J_CDR3aa = as.character(V_J_CDR3aa), color = rep(grey_palette, length.out = n()))
            
            df_combined <- bind_rows(df1, df2)
          }
          
          df_combined <- df_combined %>%
            arrange(desc(percentage)) %>%
            mutate(percentage = percentage / sum(percentage, na.rm = TRUE) * 100)
          
          donut <- ggplot(df_combined, aes(x = 2, y = percentage, fill = color, group = percentage)) +
            geom_bar(stat = "identity", color = NA, linewidth = 0.1, width = 1) +
            coord_polar("y", start = 0) +
            theme_void() +
            xlim(0.5, 2.5) +
            theme(legend.position = "none") +
            labs(title = labs_title) +
            scale_fill_manual(values = fill_values)
          
          ggsave(file.path(work_dir, paste0(file_title, ".pdf")), plot = donut, width = 8, height = 8)
          plot_list <- append(plot_list, list(donut))
        }
      }
    }
    
    if (length(plot_list) > 0) {
      pdf(file.path(work_dir, paste0("same_with_", tissue, "_", selection, ".pdf")), width = 20, height = 10)
      do.call(grid.arrange, c(plot_list, nrow = 4))
      dev.off()
    }
  }
}
