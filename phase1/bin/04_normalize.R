#!/usr/bin/env Rscript
# =============================================================================
# Phase 1 / Step 04: NORMALIZE_DATA
# -----------------------------------------------------------------------------
# Log-normalizes the filtered object from step 03, producing the analysis-ready
# Phase-1 output that later phases (dim-reduction/clustering, RCTD integration)
# consume.
#
# One concern: normalization.
#
# WHY LogNormalize (not SCTransform): the planned Phase-3 single-cell
# integration uses RCTD (spacexr), which expects raw/log-normalized counts and
# its own internal handling -- SCTransform Pearson residuals are not the
# expected input. LogNormalize also keeps this pipeline consistent with the
# sibling spatial-cardiopharyngeal pipeline. FindVariableFeatures is included
# because Phase 2 (PCA/clustering) needs it; scaling/PCA themselves are Phase 2.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(optparse)
  library(tidyverse)
  library(fs)
  library(glue)
})

option_list <- list(
  make_option("--in_rds",    type = "character"),
  make_option("--sample_id", type = "character"),
  make_option("--nfeatures", type = "integer", default = 2000L),
  make_option("--seed",      type = "integer", default = 42L),
  make_option("--out_rds",   type = "character")
)
opt <- parse_args(OptionParser(option_list = option_list))

set.seed(opt$seed)

# ---- 1. Load ----------------------------------------------------------------
message(glue("[04] Loading filtered object for {opt$sample_id}..."))
obj <- readRDS(opt$in_rds)

# ---- 2. Normalize + variable features --------------------------------------
message("[04] LogNormalize + FindVariableFeatures...")
obj <- NormalizeData(obj, normalization.method = "LogNormalize", verbose = FALSE)
obj <- FindVariableFeatures(obj, selection.method = "vst",
                            nfeatures = opt$nfeatures, verbose = FALSE)

# ---- 3. Save ----------------------------------------------------------------
saveRDS(obj, opt$out_rds)
message(glue(
  "\n[04] Normalized '{opt$sample_id}':\n",
  "       beads             : {ncol(obj)}\n",
  "       variable features : {length(VariableFeatures(obj))}\n",
  "       Wrote {opt$out_rds}  (analysis-ready for Phase 2)\n"
))
