#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(edgeR)
})

read_inputs <- function(counts_path, metadata_path) {
  counts <- as.matrix(read.csv(counts_path, row.names = 1, check.names = FALSE))
  metadata <- read.csv(metadata_path, row.names = 1, check.names = FALSE)

  if (!all(colnames(counts) %in% rownames(metadata))) {
    stop("All count matrix columns must exist as row names in metadata.")
  }

  metadata <- metadata[colnames(counts), , drop = FALSE]
  list(counts = counts, metadata = metadata)
}

remove_sample <- function(metadata, sample_id = NULL) {
  if (is.null(sample_id) || sample_id == "") {
    return(metadata)
  }

  if (!(sample_id %in% rownames(metadata))) {
    message(sprintf("Sample '%s' not found in metadata. Nothing removed.", sample_id))
    return(metadata)
  }

  metadata[rownames(metadata) != sample_id, , drop = FALSE]
}

build_design <- function(metadata, genotype_column = "genotype", genotype_levels = NULL) {
  if (!(genotype_column %in% colnames(metadata))) {
    stop(sprintf("Metadata is missing required column '%s'.", genotype_column))
  }

  if (!is.null(genotype_levels)) {
    metadata[[genotype_column]] <- factor(metadata[[genotype_column]], levels = genotype_levels)
  } else {
    metadata[[genotype_column]] <- factor(metadata[[genotype_column]])
  }

  if (any(is.na(metadata[[genotype_column]]))) {
    stop("Some genotype labels are not included in genotype_levels.")
  }

  model.matrix(reformulate(genotype_column), data = metadata)
}

run_edger <- function(counts, metadata, design) {
  dge <- DGEList(counts = counts, group = metadata$genotype, samples = metadata)
  keep <- filterByExpr(dge, design = design)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge)

  dge <- estimateDisp(dge, design)
  fit <- glmQLFit(dge, design)
  list(dge = dge, fit = fit)
}

run_all_contrasts <- function(fit, design, prefix = "DGE_results") {
  n_coefficients <- ncol(design)
  if (n_coefficients < 2) {
    stop("Need at least one non-intercept coefficient to run contrasts.")
  }

  qlf_list <- lapply(2:n_coefficients, function(idx) glmQLFTest(fit, coef = idx))
  names(qlf_list) <- colnames(design)[2:n_coefficients]

  for (nm in names(qlf_list)) {
    results <- topTags(qlf_list[[nm]], n = Inf)$table
    out_file <- sprintf("%s_%s.csv", prefix, gsub("[^A-Za-z0-9_]+", "_", nm))
    write.csv(results, out_file)
  }

  qlf_list
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)

  counts_path <- ifelse(length(args) >= 1, args[[1]], "test_dga_counts.csv")
  metadata_path <- ifelse(length(args) >= 2, args[[2]], "dge_metadata_test.csv")
  sample_to_remove <- ifelse(length(args) >= 3, args[[3]], "")

  genotype_levels <- c("tt8fae1", "da1tt8fae1", "dar1tt8fae1", "da1dar1tt8fae1", "upl3tt8fae1")

  input_data <- read_inputs(counts_path, metadata_path)
  metadata <- remove_sample(input_data$metadata, sample_to_remove)
  counts <- input_data$counts[, rownames(metadata), drop = FALSE]

  design <- build_design(metadata, genotype_levels = genotype_levels)
  edger_results <- run_edger(counts, metadata, design)
  qlf_list <- run_all_contrasts(edger_results$fit, design)

  save(edger_results$fit, file = "edgeR_fit_object.RData")
  save(qlf_list, file = "edgeR_qlf_list.RData")

  message("edgeR workflow completed successfully.")
}

if (sys.nframe() == 0) {
  main()
}
