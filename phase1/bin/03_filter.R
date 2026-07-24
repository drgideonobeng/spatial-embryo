#!/usr/bin/env Rscript
# =============================================================================
# Phase 1 / Step 03: FILTER_CELLS
# -----------------------------------------------------------------------------
# Filters beads on QC thresholds supplied from config (nextflow.config
# defaults{} with optional per-slice samples{} overrides, resolved in main.nf).
# Writes the filtered object and a before/after summary documenting what was
# removed.
#
# One concern: apply thresholds. Thresholds are NEVER hardcoded here -- every
# cutoff arrives as a required argument, so a missing value fails loudly rather
# than silently applying a hidden default.
#
# NOTE: doublet detection is deliberately omitted from this pipeline. Slide-seq
# beads are not droplet-encapsulated cells, so cell-doublet models (e.g.
# scDblFinder) don't cleanly apply to bead-array data -- a considered departure
# from the scRNA-seq house style.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(optparse)
  library(tidyverse)
  library(fs)
  library(glue)
})

set.seed(42)

option_list <- list(
  make_option("--in_rds",         type = "character"),
  make_option("--sample_id",      type = "character"),
  make_option("--min_features",   type = "double"),
  make_option("--max_features",   type = "double"),
  make_option("--min_counts",     type = "double"),
  make_option("--max_counts",     type = "double"),
  make_option("--max_percent_mt", type = "double"),
  make_option("--out_rds",        type = "character"),
  make_option("--out_csv",        type = "character")
)
opt <- parse_args(OptionParser(option_list = option_list))

# Fail loudly if any threshold is missing -- no hidden defaults.
req <- c("min_features", "max_features", "min_counts", "max_counts", "max_percent_mt")
missing_args <- req[vapply(req, function(a) is.null(opt[[a]]), logical(1))]
if (length(missing_args)) {
  stop("[03] Missing required QC threshold(s): ", paste(missing_args, collapse = ", "),
       ". Set them in nextflow.config (defaults{} or samples{}).")
}

# ---- 1. Load ----------------------------------------------------------------
message(glue("[03] Loading QC'd object for {opt$sample_id}..."))
obj <- readRDS(opt$in_rds)
n_before <- ncol(obj)

# ---- 2. Apply thresholds ----------------------------------------------------
message(glue(
  "[03] Filtering: {opt$min_counts} <= nCount <= {opt$max_counts}, ",
  "{opt$min_features} <= nFeature <= {opt$max_features}, ",
  "percent.mt <= {opt$max_percent_mt}"
))
keep <-
  obj$nCount_RNA   >= opt$min_counts    &
  obj$nCount_RNA   <= opt$max_counts    &
  obj$nFeature_RNA >= opt$min_features  &
  obj$nFeature_RNA <= opt$max_features  &
  obj$percent.mt   <= opt$max_percent_mt

obj_filt <- obj[, keep]
n_after <- ncol(obj_filt)

# ---- 3. Before/after summary -----------------------------------------------
summary_tbl <- tibble(
  sample_id      = opt$sample_id,
  beads_before   = n_before,
  beads_after    = n_after,
  beads_removed  = n_before - n_after,
  pct_removed    = round(100 * (n_before - n_after) / n_before, 2),
  min_features   = opt$min_features,
  max_features   = opt$max_features,
  min_counts     = opt$min_counts,
  max_counts     = opt$max_counts,
  max_percent_mt = opt$max_percent_mt
)
readr::write_csv(summary_tbl, opt$out_csv)

# ---- 4. Save ----------------------------------------------------------------
saveRDS(obj_filt, opt$out_rds)
message(glue(
  "\n[03] Filtered '{opt$sample_id}':\n",
  "       before : {n_before} beads\n",
  "       after  : {n_after} beads ({summary_tbl$pct_removed}% removed)\n",
  "       Wrote {opt$out_rds}\n"
))
