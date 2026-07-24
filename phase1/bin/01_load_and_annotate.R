#!/usr/bin/env Rscript
# =============================================================================
# Phase 1 / Step 01: LOAD_AND_ANNOTATE
# -----------------------------------------------------------------------------
# Reads one Slide-seqV2 slice (.h5ad) into a Seurat object, renames features
# from Ensembl IDs to gene symbols, injects slice metadata, and saves the raw
# (unfiltered, unnormalized) object for the QC step.
#
# One concern: get the data into a clean, symbol-labelled Seurat object.
# No QC, filtering, or normalization here -- those are steps 02/03/04.
#
# Notes carried from the sibling spatial-cardiopharyngeal pipeline:
#   - Use schard (not SeuratDisk) for h5ad->Seurat: SeuratDisk is defunct
#     against SeuratObject >=5.0.0.
#   - schard builds a legacy v3/v4 Assay; convert to Assay5 before renaming,
#     otherwise rownames<- silently no-ops.
#   - Feature symbols live in meta.features (feature_name / gene_symbols), not
#     the var index; disambiguate duplicates and fall back to Ensembl IDs.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(schard)
  library(optparse)
  library(tidyverse)
  library(fs)
  library(glue)
})

set.seed(42)

option_list <- list(
  make_option("--in_h5ad",    type = "character", help = "input slice .h5ad"),
  make_option("--sample_id",  type = "character"),
  make_option("--puck_id",    type = "character"),
  make_option("--donor_id",   type = "character"),
  make_option("--timepoint",  type = "character"),
  make_option("--replicate",  type = "character"),
  make_option("--genotype",   type = "character"),
  make_option("--out_rds",    type = "character", help = "raw Seurat object out")
)
opt <- parse_args(OptionParser(option_list = option_list))

# ---- 1. Load (RAW COUNTS) ---------------------------------------------------
# CRITICAL: use.raw = TRUE. In these CELLxGENE deposits, adata.X holds
# LOG-NORMALIZED values (non-integer, max ~7.3) and adata.raw.X holds the
# integer UMI counts (max ~1698). Loading X by default would (a) make all QC
# metrics meaningless -- nCount becomes a sum of log values, percent.mt a ratio
# of normalized values -- and (b) cause DOUBLE NORMALIZATION when step 04 runs
# NormalizeData() on already-normalized data. Downstream RCTD (Phase 3) also
# expects raw counts.
message(glue("[01] Reading {opt$in_h5ad} into Seurat via schard (use.raw=TRUE)..."))
obj <- schard::h5ad2seurat(opt$in_h5ad, use.raw = TRUE)

# Sanity check: counts must be integers. Fail loudly if we somehow got the
# normalized matrix, rather than silently propagating bad QC downstream.
.chk <- as.matrix(SeuratObject::LayerData(obj, layer = "counts")[1:min(50, nrow(obj)),
                                                                 1:min(50, ncol(obj))])
if (!isTRUE(all.equal(.chk, round(.chk)))) {
  stop("[01] Loaded matrix is not integer counts -- check that adata.raw exists ",
       "and that use.raw=TRUE pulled it.")
}
rm(.chk)

# ---- 2. Rename Ensembl IDs -> gene symbols ----------------------------------
gene_symbols <- obj[["RNA"]]@meta.features$gene_symbols
if (is.null(gene_symbols)) {
  gene_symbols <- obj[["RNA"]]@meta.features$feature_name  # fallback column name
}
if (is.null(gene_symbols)) {
  warning("[01] No gene_symbols/feature_name column; keeping Ensembl IDs.")
} else {
  missing_symbol <- is.na(gene_symbols) | gene_symbols == ""
  gene_symbols[missing_symbol] <- rownames(obj)[missing_symbol]
  unique_symbols <- make.unique(gene_symbols)
  n_deduped <- sum(unique_symbols != gene_symbols)
  if (n_deduped > 0) {
    message(glue("[01] Note: {n_deduped} duplicate symbols disambiguated (e.g. 'Gene.1')."))
  }
  # schard builds a legacy v3/v4 Assay; rownames<- no-ops on it silently.
  obj[["RNA"]] <- as(object = obj[["RNA"]], Class = "Assay5")
  rownames(obj) <- unique_symbols
  if (any(grepl("^ENSMUSG", head(rownames(obj), 20)))) {
    stop("[01] Gene rename did not take effect -- rownames still look like Ensembl IDs.")
  }
}

# ---- 3. Inject slice metadata ----------------------------------------------
obj$sample_id        <- opt$sample_id
obj$puck_id          <- opt$puck_id
obj$donor_id         <- opt$donor_id
obj$timepoint        <- opt$timepoint
obj$replicate        <- opt$replicate
obj$genotype         <- opt$genotype
obj$pipeline_version <- "spatial-embryo/phase1"

# ---- 4. Save ----------------------------------------------------------------
saveRDS(obj, opt$out_rds)
message(glue(
  "\n[01] Loaded '{opt$sample_id}' (donor {opt$donor_id}):\n",
  "       beads : {ncol(obj)}\n",
  "       genes : {nrow(obj)}\n",
  "       Wrote {opt$out_rds}\n"
))