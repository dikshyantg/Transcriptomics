# Transcriptomics Analysis Utilities

This repository contains lightweight, modular R scripts for:

- Differential gene expression analysis with **edgeR**.
- Volcano plot generation from edgeR results.
- Single-cell annotation using **SingleR** with a Seurat object.

## Files

- `edge.R`: end-to-end edgeR workflow (filtering, normalization, model fitting, contrasts, CSV exports).
- `ggplot_DGE.R`: volcano plot creation from a differential-expression result CSV.
- `singlecel_from_intergratedset`: SingleR-based annotation pipeline for Seurat objects.

## Requirements

Install the needed packages in R:

```r
install.packages(c("ggplot2"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("edgeR", "Seurat", "SingleCellExperiment", "SingleR", "celldex"))
```

## Usage

### 1) Differential expression with edgeR

```bash
Rscript edge.R [counts_csv] [metadata_csv] [optional_sample_to_remove]
```

Defaults:
- `counts_csv`: `test_dga_counts.csv`
- `metadata_csv`: `dge_metadata_test.csv`
- `optional_sample_to_remove`: none

Outputs:
- `edgeR_fit_object.RData`
- `edgeR_qlf_list.RData`
- `DGE_results_<coefficient>.csv`

### 2) Volcano plot generation

```bash
Rscript ggplot_DGE.R [input_results_csv] [output_png]
```

If `output_png` is not provided, the script saves `<input_basename>_volcano.png`.

### 3) Single-cell annotation with SingleR

```bash
Rscript singlecel_from_intergratedset <input_seurat_rds> [output_seurat_rds]
```

Default output file:
- `annotated_seurat_object.rds`

## What was improved

- Removed hard-coded working directory and hard-coded input file assumptions.
- Added argument-based execution for reproducibility.
- Split logic into small, reusable functions.
- Added input validation and clearer error messages.
- Fixed output serialization bug in edgeR workflow (`qlf` object mismatch).
