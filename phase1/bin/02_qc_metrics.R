#!/usr/bin/env Rscript
# =============================================================================
# Phase 1 / Step 02: VISUALIZE_QC
# -----------------------------------------------------------------------------
# Computes per-bead QC metrics (nCount, nFeature, percent.mt) on the raw object
# from step 01, draws QC plots with the candidate thresholds overlaid, and
# writes a numeric summary. This is the INSPECT step: run it, look at where the
# threshold lines fall relative to the distributions, then adjust thresholds in
# nextflow.config (defaults{} / samples{}) and re-run.
#
# One concern: measure and visualize quality. NO filtering happens here -- the
# thresholds are passed in only to DRAW them on the plots, not to apply them.
#
# Slide-seqV2 note: bead depth is low relative to droplet scRNA-seq, so these
# distributions sit lower than a typical single-cell QC plot -- read thresholds
# off THESE plots rather than importing scRNA-seq cutoffs.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(optparse)
  library(tidyverse)
  library(fs)
  library(glue)
  library(patchwork)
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
  make_option("--out_pdf",        type = "character"),
  make_option("--out_csv",        type = "character")
)
opt <- parse_args(OptionParser(option_list = option_list))

# ---- 1. Load ----------------------------------------------------------------
message(glue("[02] Loading raw object for {opt$sample_id}..."))
obj <- readRDS(opt$in_rds)

# ---- 2. QC metrics ----------------------------------------------------------
# Mouse mitochondrial genes are 'mt-...' (lowercase) after symbol rename.
message("[02] Computing percent.mt (mouse '^mt-')...")
obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^mt-")

# ---- 3. QC plots (pre-filter, thresholds overlaid) -------------------------
message(glue("[02] Writing QC plots -> {opt$out_pdf}..."))
vln <- VlnPlot(
  obj,
  features = c("nCount_RNA", "nFeature_RNA", "percent.mt"),
  ncol = 3, pt.size = 0
) & theme_bw()

# Overlay candidate thresholds as reference lines so their placement relative
# to each distribution is visible when deciding cutoffs.
sc1 <- FeatureScatter(obj, "nCount_RNA", "nFeature_RNA") +
  geom_hline(yintercept = c(opt$min_features, opt$max_features), linetype = "dashed") +
  geom_vline(xintercept = c(opt$min_counts, opt$max_counts),     linetype = "dashed") +
  theme_bw()
sc2 <- FeatureScatter(obj, "nCount_RNA", "percent.mt") +
  geom_hline(yintercept = opt$max_percent_mt, linetype = "dashed") +
  geom_vline(xintercept = c(opt$min_counts, opt$max_counts), linetype = "dashed") +
  theme_bw()

ggsave(opt$out_pdf, plot = vln / (sc1 | sc2), width = 12, height = 9)

# ---- 4. Numeric summary (helps pick thresholds) -----------------------------
message(glue("[02] Writing QC summary -> {opt$out_csv}..."))
qc <- obj[[c("nCount_RNA", "nFeature_RNA", "percent.mt")]]
summ <- qc |>
  as_tibble() |>
  summarise(across(everything(),
    list(
      min    = ~min(.x),
      q05    = ~quantile(.x, 0.05),
      median = ~median(.x),
      q95    = ~quantile(.x, 0.95),
      max    = ~max(.x)
    ),
    .names = "{.col}__{.fn}"
  )) |>
  mutate(sample_id = opt$sample_id, n_beads = ncol(obj), .before = 1)
readr::write_csv(summ, opt$out_csv)

# ---- 5. Save object with QC metrics ----------------------------------------
saveRDS(obj, opt$out_rds)
message(glue(
  "\n[02] QC metrics computed for '{opt$sample_id}':\n",
  "       beads         : {ncol(obj)}\n",
  "       median nCount : {round(median(qc$nCount_RNA))}\n",
  "       median nFeat  : {round(median(qc$nFeature_RNA))}\n",
  "       median MT%    : {round(median(qc$percent.mt), 2)}\n",
  "       Inspect {basename(opt$out_pdf)}, then set thresholds before re-running.\n"
))
