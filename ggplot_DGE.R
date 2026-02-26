#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
})

classify_significance <- function(results, logfc_threshold = 2, pvalue_threshold = 0.05) {
  required_cols <- c("logFC", "PValue")
  missing_cols <- setdiff(required_cols, colnames(results))
  if (length(missing_cols) > 0) {
    stop(sprintf("Input file is missing required columns: %s", paste(missing_cols, collapse = ", ")))
  }

  results$Significant <- ifelse(
    results$logFC <= -logfc_threshold & results$PValue <= pvalue_threshold,
    "Down",
    ifelse(results$logFC >= logfc_threshold & results$PValue <= pvalue_threshold, "Up", "Normal")
  )
  results
}

plot_volcano <- function(results, title, logfc_threshold = 2, pvalue_threshold = 0.05) {
  ggplot(results, aes(x = logFC, y = -log10(PValue), color = Significant)) +
    geom_point(size = 1.5, alpha = 0.8) +
    scale_color_manual(values = c("Down" = "blue", "Up" = "red", "Normal" = "grey")) +
    labs(x = "Log2 Fold Change", y = "-Log10 P-value", title = title) +
    geom_hline(yintercept = -log10(pvalue_threshold), linetype = "dashed", color = "black") +
    geom_vline(xintercept = c(-logfc_threshold, logfc_threshold), linetype = "dashed", color = "black") +
    theme_minimal()
}

save_volcano_plot <- function(file_path, output_path = NULL, logfc_threshold = 2, pvalue_threshold = 0.05) {
  results <- read.csv(file_path, check.names = FALSE)
  results <- classify_significance(results, logfc_threshold, pvalue_threshold)

  title <- paste("Volcano Plot for", basename(file_path))
  p <- plot_volcano(results, title, logfc_threshold, pvalue_threshold)

  if (is.null(output_path)) {
    output_path <- paste0(tools::file_path_sans_ext(file_path), "_volcano.png")
  }

  ggsave(output_path, p, width = 8, height = 6, dpi = 300)
  message(sprintf("Saved volcano plot to: %s", output_path))
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  input_csv <- ifelse(length(args) >= 1, args[[1]], "DGE_results_genotypeda1tt8fae1.csv")
  output_png <- ifelse(length(args) >= 2, args[[2]], NA_character_)

  if (!file.exists(input_csv)) {
    stop(sprintf("Input file not found: %s", input_csv))
  }

  save_volcano_plot(
    file_path = input_csv,
    output_path = if (is.na(output_png)) NULL else output_png
  )
}

if (sys.nframe() == 0) {
  main()
}
