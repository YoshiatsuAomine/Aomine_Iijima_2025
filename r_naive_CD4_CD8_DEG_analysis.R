#!/usr/bin/env Rscript
# ==============================================================================
# Differential Expression (edgeR) and GSEA (fgsea) for Bulk RNA-seq
# Usage: Rscript 02_edgeR_DEG_and_GSEA.R [input_counts_tsv] [output_dir]
# ==============================================================================

suppressPackageStartupMessages({
  library(edgeR)
  library(fgsea)
  library(msigdbr)
  library(AnnotationDbi)
  library(org.Mm.eg.db)
  library(dplyr)
  library(rlang)
  library(ggplot2)
  library(ggrepel)
})

# --- 1. Arguments & Output Directories ----------------------------------------
args <- commandArgs(trailingOnly = TRUE)
input_file <- if (length(args) >= 1) args[1] else file.path("data", "salmon.merged.gene_counts.tsv")
out_dir    <- if (length(args) >= 2) args[2] else "output"

if (!file.exists(input_file)) {
  stop("Input count file not found: ", input_file)
}

dir_tables <- file.path(out_dir, "tables")
dir_plots  <- file.path(out_dir, "plots")
dir.create(dir_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_plots,  recursive = TRUE, showWarnings = FALSE)

# --- 2. Gene Sets & Comparisons -----------------------------------------------
gene_sets_volcano <- list(
  ISG = c(
    "Jak1", "Jak2", "Jak3", "Isg15", "Isg20", "Irf1", "Irf9", "Tiparp",
    "Ddx50", "Rtp4", "Gbp6", "Ifi27l2a", "Bst2", "Zbp1", "Zc3hav1",
    "Rnf125", "Lgals3bp", "Irf7"
  ),
  CD4_CD8_Markers = c(
    "Cd4", "Cd8a", "Cd8b1"
  )
)

comparisons <- list(
  TG_CD4_vs_SP_CD4 = list(
    num = "TG_CD4", den = "SP_CD4",
    up_lab = "Up in TG", down_lab = "Down in TG",
    x_lab = expression(log[2]("Fold Change (TG_CD4 / SP_CD4)"))
  ),
  TG_CD8_vs_SP_CD8 = list(
    num = "TG_CD8", den = "SP_CD8",
    up_lab = "Up in TG", down_lab = "Down in TG",
    x_lab = expression(log[2]("Fold Change (TG_CD8 / SP_CD8)"))
  ),
  TG_CD4_vs_TG_CD8 = list(
    num = "TG_CD4", den = "TG_CD8",
    up_lab = "Up in CD4", down_lab = "Up in CD8",
    x_lab = expression(log[2]("Fold Change (TG_CD4 / TG_CD8)"))
  ),
  SP_CD4_vs_SP_CD8 = list(
    num = "SP_CD4", den = "SP_CD8",
    up_lab = "Up in CD4", down_lab = "Up in CD8",
    x_lab = expression(log[2]("Fold Change (SP_CD4 / SP_CD8)"))
  )
)

# --- 3. Plotting Functions ----------------------------------------------------
plot_volcano_universal <- function(res_df, title_text, output_pdf,
                                   up_label, down_label, x_label,
                                   target_genes = NULL,
                                   lfc_cut = 1, padj_cut = 0.05, top_n = 15) {
  plot_df <- res_df |>
    filter(!is.na(.data$padj) & !is.na(.data$log2FoldChange)) |>
    mutate(
      padj_safe = ifelse(.data$padj == 0, 1e-300, .data$padj),
      neg_log10_padj = -log10(.data$padj_safe),
      status = case_when(
        .data$padj < padj_cut & .data$log2FoldChange >= lfc_cut ~ up_label,
        .data$padj < padj_cut & .data$log2FoldChange <= -lfc_cut ~ down_label,
        TRUE ~ "NS"
      ),
      status = factor(.data$status, levels = c(up_label, down_label, "NS"))
    )
  
  if (!is.null(target_genes)) {
    label_df <- plot_df |> filter(.data$gene_name %in% target_genes)
  } else {
    top_up <- plot_df |>
      filter(.data$status == up_label) |>
      arrange(.data$padj) |>
      head(top_n)
    top_down <- plot_df |>
      filter(.data$status == down_label) |>
      arrange(.data$padj) |>
      head(top_n)
    label_df <- bind_rows(top_up, top_down)
  }
  
  n_up <- sum(plot_df$status == up_label)
  n_down <- sum(plot_df$status == down_label)
  
  col_values <- setNames(
    c("#D62728", "#1F77B4", "grey75"),
    c(up_label, down_label, "NS")
  )
  
  p <- ggplot(plot_df, aes(x = log2FoldChange, y = neg_log10_padj, color = status)) +
    geom_point(alpha = 0.65, size = 1.5) +
    scale_color_manual(
      values = col_values,
      labels = c(
        paste0(up_label, " (", n_up, ")"),
        paste0(down_label, " (", n_down, ")"),
        "NS"
      )
    ) +
    geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(padj_cut), linetype = "dashed", color = "grey40") +
    geom_text_repel(
      data = label_df,
      aes(label = gene_name),
      color = "black",
      size = 3.5,
      max.overlaps = Inf,
      box.padding = 0.5,
      min.segment.length = 0,
      show.legend = FALSE
    ) +
    theme_bw(base_size = 12) +
    labs(
      title = title_text,
      x = x_label,
      y = expression(-log[10]("adjusted p-value")),
      color = NULL
    ) +
    theme(
      legend.position = "top",
      panel.grid.minor = element_blank()
    )
  
  ggsave(output_pdf, plot = p, width = 7, height = 6)
}

generate_all_volcanoes <- function(res_list, method_name) {
  for (comp_name in names(comparisons)) {
    comp <- comparisons[[comp_name]]
    df <- res_list[[comp_name]]
    
    for (set_name in names(gene_sets_volcano)) {
      pdf_name <- sprintf("Volcano_%s_%s_%s.pdf", method_name, comp_name, set_name)
      plot_volcano_universal(
        res_df = df,
        title_text = sprintf("%s (%s - %s)", gsub("_", " ", comp_name), method_name, set_name),
        output_pdf = file.path(dir_plots, pdf_name),
        up_label = comp$up_lab,
        down_label = comp$down_lab,
        x_label = comp$x_lab,
        target_genes = gene_sets_volcano[[set_name]]
      )
    }
    
    pdf_top <- sprintf("Volcano_%s_%s_TopDEGs.pdf", method_name, comp_name)
    plot_volcano_universal(
      res_df = df,
      title_text = sprintf("%s (%s - Top DEGs)", gsub("_", " ", comp_name), method_name),
      output_pdf = file.path(dir_plots, pdf_top),
      up_label = comp$up_lab,
      down_label = comp$down_lab,
      x_label = comp$x_lab,
      target_genes = NULL
    )
  }
}

# --- 4. Data Loading & Protein-Coding Filtering -------------------------------
raw_df <- read.delim(input_file, header = TRUE, sep = "\t", check.names = FALSE)

ensembl_ids <- sub("\\..*$", "", raw_df$gene_id)
gene_types <- mapIds(
  org.Mm.eg.db,
  keys = ensembl_ids,
  column = "GENETYPE",
  keytype = "ENSEMBL",
  multiVals = "first"
)

is_pc <- !is.na(gene_types) & gene_types == "protein-coding"
pc_df <- raw_df[is_pc, ]
gene_info <- pc_df[, c("gene_id", "gene_name")]

count_mat <- pc_df[, -(1:2)]
rownames(count_mat) <- pc_df$gene_id
count_mat <- round(as.matrix(count_mat))

sample_names <- colnames(count_mat)
group_names <- gsub("-", "_", sub("-[0-9]+$", "", sample_names))
col_data <- data.frame(
  row.names = sample_names,
  group = factor(group_names, levels = c("SP_CD4", "TG_CD4", "SP_CD8", "TG_CD8"))
)

keep_genes <- rowSums(count_mat >= 10) >= 3
count_mat_filtered <- count_mat[keep_genes, ]

# --- 5. TMM Normalization, CPM Export & PCA -----------------------------------
dge <- DGEList(counts = count_mat_filtered, group = col_data$group)
dge <- calcNormFactors(dge, method = "TMM")

design <- model.matrix(~ 0 + group, data = col_data)
colnames(design) <- levels(col_data$group)

contrasts_mat <- limma::makeContrasts(
  TG_CD4_vs_SP_CD4 = TG_CD4 - SP_CD4,
  TG_CD8_vs_SP_CD8 = TG_CD8 - SP_CD8,
  TG_CD4_vs_TG_CD8 = TG_CD4 - TG_CD8,
  SP_CD4_vs_SP_CD8 = SP_CD4 - SP_CD8,
  levels = design
)

edger_cpm <- as.data.frame(cpm(dge, normalized.lib.sizes = TRUE))
edger_cpm$gene_id <- rownames(edger_cpm)
edger_cpm_df <- left_join(edger_cpm, gene_info, by = "gene_id") |>
  dplyr::select("gene_id", "gene_name", everything())
write.csv(
  edger_cpm_df,
  file.path(dir_tables, "edgeR_TMM_CPM.csv"),
  row.names = FALSE
)

logcpm_mat <- cpm(dge, log = TRUE, prior.count = 1)
edger_logcpm <- as.data.frame(logcpm_mat)
edger_logcpm$gene_id <- rownames(edger_logcpm)
edger_logcpm_df <- left_join(edger_logcpm, gene_info, by = "gene_id") |>
  dplyr::select("gene_id", "gene_name", everything())
write.csv(
  edger_logcpm_df,
  file.path(dir_tables, "edgeR_TMM_log2CPM.csv"),
  row.names = FALSE
)

pca_res <- prcomp(t(logcpm_mat), scale. = FALSE)
pca_var <- round(100 * (pca_res$sdev^2 / sum(pca_res$sdev^2)), 1)
pca_df <- data.frame(
  PC1 = pca_res$x[, 1],
  PC2 = pca_res$x[, 2],
  group = col_data$group,
  sample = rownames(col_data)
)
pca_plot <- ggplot(pca_df, aes(x = PC1, y = PC2, color = group)) +
  geom_point(size = 3) +
  geom_text_repel(aes(label = sample), size = 3, show.legend = FALSE) +
  theme_bw(base_size = 12) +
  labs(
    title = "PCA Plot (Protein-coding, edgeR log2-CPM)",
    x = paste0("PC1: ", pca_var[1], "% variance"),
    y = paste0("PC2: ", pca_var[2], "% variance"),
    color = "group"
  )
ggsave(file.path(dir_plots, "PCA_edgeR_log2CPM.pdf"), plot = pca_plot, width = 6, height = 5)

# --- 6. Differential Expression Analysis (edgeR QL F-test) --------------------
dge_disp <- estimateDisp(dge, design, robust = TRUE)
fit_ql <- glmQLFit(dge_disp, design, robust = TRUE)

res_edger <- list()
for (comp_name in names(comparisons)) {
  comp <- comparisons[[comp_name]]
  target_samples <- c(
    rownames(col_data)[col_data$group == comp$num],
    rownames(col_data)[col_data$group == comp$den]
  )
  
  qlf <- glmQLFTest(fit_ql, contrast = contrasts_mat[, comp_name])
  res <- topTags(qlf, n = Inf)$table
  res$gene_id <- rownames(res)
  res_df <- left_join(res, gene_info, by = "gene_id") |>
    left_join(
      edger_cpm[, c("gene_id", target_samples)],
      by = "gene_id"
    ) |>
    dplyr::rename(
      log2FoldChange = "logFC",
      pvalue = "PValue",
      padj = "FDR"
    ) |>
    dplyr::select(
      "gene_id", "gene_name", "logCPM", "log2FoldChange",
      "F", "pvalue", "padj", all_of(target_samples)
    ) |>
    arrange(.data$padj)
  
  write.csv(
    res_df,
    file.path(dir_tables, sprintf("edgeR_%s.csv", comp_name)),
    row.names = FALSE
  )
  res_edger[[comp_name]] <- res_df
}
generate_all_volcanoes(res_edger, "edgeR")

# --- 7. GSEA (MSigDB Hallmark + Custom Gene Sets) -----------------------------
msig_h <- msigdbr(species = "Mus musculus", category = "H")
pathways_hallmark <- split(x = msig_h$gene_symbol, f = msig_h$gs_name)

pathways_custom <- list(
  CUSTOM_ISG = gene_sets_volcano$ISG,
  CD4_TRM_gene_set = c(
    "Cd69", "Cxcr6", "Itga1", "Cd44", "Prdm1", "Bhlhe40", "Rgs1", "Nr4a1",
    "Cxcr3", "Ccr5", "Icos", "Pdcd1", "Il7r", "Il2rb", "Bcl2", "Runx3"
  ),
  CD8_TRM_gene_set = c(
    "Cd69", "Itgae", "Itga1", "Cxcr6", "Cd44", "Prdm1", "Zfp683",
    "Runx3", "Bhlhe40", "Nr4a1", "Rgs1", "Gzmb", "Xcl1", "Inpp4b", "Pdcd1"
  ),
  Naive_T_cell_gene_set = c(
    "Sell", "Ccr7", "S1pr1", "Klf2", "Tcf7", "Lef1", "Il7r", "Fam65b"
  )
)

custom_names <- names(pathways_custom)
all_pathways <- c(pathways_hallmark, pathways_custom)

run_gsea_for_method <- function(res_list, method_name) {
  for (comp_name in names(comparisons)) {
    comp <- comparisons[[comp_name]]
    res_df <- res_list[[comp_name]]
    
    ranks_df <- res_df |>
      filter(!is.na(.data$gene_name) & .data$gene_name != "" & !is.na(.data$pvalue)) |>
      mutate(
        pval_safe = ifelse(.data$pvalue == 0, 1e-300, .data$pvalue),
        rank_metric = sign(.data$log2FoldChange) * (-log10(.data$pval_safe))
      ) |>
      group_by(.data$gene_name) |>
      slice_max(order_by = abs(.data$rank_metric), n = 1, with_ties = FALSE) |>
      ungroup() |>
      arrange(desc(.data$rank_metric))
    
    ranks <- setNames(ranks_df$rank_metric, ranks_df$gene_name)
    
    set.seed(42)
    fgsea_res <- fgsea(
      pathways = all_pathways,
      stats = ranks,
      minSize = 5,
      maxSize = 500,
      nPermSimple = 10000
    ) |>
      arrange(.data$padj)
    
    fgsea_csv <- fgsea_res |>
      mutate(leadingEdge = sapply(.data$leadingEdge, paste, collapse = ","))
    write.csv(
      fgsea_csv,
      file.path(dir_tables, sprintf("GSEA_%s_%s.csv", method_name, comp_name)),
      row.names = FALSE
    )
    
    dot_data <- fgsea_res |>
      filter(.data$pathway %in% custom_names) |>
      mutate(
        leading_count = lengths(.data$leadingEdge),
        gene_ratio = .data$leading_count / .data$size,
        padj_safe = ifelse(is.na(.data$padj) | .data$padj == 0, 1e-300, .data$padj),
        neg_log10_padj = -log10(.data$padj_safe),
        padj_label = sprintf("padj=%.3g", .data$padj),
        pathway = factor(.data$pathway, levels = rev(custom_names))
      )
    
    if (nrow(dot_data) > 0) {
      x_span <- max(abs(dot_data$NES), 1.5, na.rm = TRUE) * 1.35
      
      p_dot <- ggplot(
        dot_data,
        aes(x = .data$NES, y = .data$pathway)
      ) +
        geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
        geom_point(
          aes(size = .data$gene_ratio, color = .data$neg_log10_padj)
        ) +
        geom_text(
          aes(label = .data$padj_label),
          vjust = -1.2,
          size = 3.2,
          color = "grey20"
        ) +
        scale_color_gradient(
          low = "#3B82F6",
          high = "#EF4444",
          name = expression(-log[10](padj))
        ) +
        scale_size_continuous(
          range = c(4, 10),
          limits = c(0, 1),
          name = "GeneRatio\n(LeadingEdge / Size)"
        ) +
        scale_x_continuous(limits = c(-x_span, x_span)) +
        theme_bw(base_size = 12) +
        labs(
          title = sprintf("Custom Gene Sets GSEA (%s: %s vs %s)", method_name, comp$num, comp$den),
          subtitle = sprintf("NES > 0: Enriched in %s  |  NES < 0: Enriched in %s", comp$num, comp$den),
          x = "Normalized Enrichment Score (NES)",
          y = NULL
        ) +
        theme(
          panel.grid.minor = element_blank(),
          axis.text.y = element_text(face = "bold", size = 11)
        )
      
      ggsave(
        file.path(dir_plots, sprintf("GSEA_Dotplot_Custom_%s_%s.pdf", method_name, comp_name)),
        plot = p_dot,
        width = 8.5,
        height = max(3.5, nrow(dot_data) * 0.9 + 1.8)
      )
    }
    
    target_pw_enrichment <- c(
      custom_names,
      "HALLMARK_INTERFERON_ALPHA_RESPONSE",
      "HALLMARK_INTERFERON_GAMMA_RESPONSE"
    )
    pdf(
      file.path(dir_plots, sprintf("GSEA_EnrichmentPlots_%s_%s.pdf", method_name, comp_name)),
      width = 7, height = 5
    )
    for (pw in target_pw_enrichment) {
      if (pw %in% fgsea_res$pathway) {
        row_info <- fgsea_res[fgsea_res$pathway == pw, ]
        sub_txt <- sprintf("NES = %.2f, padj = %.3g", row_info$NES, row_info$padj)
        print(
          plotEnrichment(all_pathways[[pw]], ranks) +
            labs(title = sprintf("%s (%s - %s)", pw, method_name, comp_name), subtitle = sub_txt)
        )
      }
    }
    dev.off()
  }
}

run_gsea_for_method(res_edger, "edgeR")

# --- 8. Save Session Info -----------------------------------------------------
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
