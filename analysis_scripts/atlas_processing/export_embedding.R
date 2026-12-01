#!/usr/bin/env Rscript
# Extract the saved reduction and its original stratified display sample.
library(data.table)
library(SeuratObject)
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2) stop("Usage: Rscript export_embedding.R <atlas.rds> <sampled_points.tsv>")
SEED <- 20260824L
UMAP_CAP_PER_MODALITY_MAJOR <- 1500L
obj <- readRDS(args[1])
if (ncol(obj) != 985486L) {
  stop("Frozen object cell count differs from 985,486")
}
if (nrow(obj) != 31414L) {
  stop("Frozen object gene count differs from 31,414")
}

reduction_names <- names(obj@reductions)
umap_candidates <- reduction_names[grepl("umap", reduction_names, ignore.case = TRUE)]
if (!length(umap_candidates)) {
  stop("Saved UMAP coordinates are unavailable; Figure 1D stopped without recomputation")
}
umap_name <- if ("umap" %in% umap_candidates) "umap" else umap_candidates[[1L]]
emb <- SeuratObject::Embeddings(obj, reduction = umap_name)
if (ncol(emb) < 2L) stop("Saved UMAP reduction has fewer than two dimensions")

md <- obj[[]]
find_existing_col <- function(candidates, available, role) {
  hit <- candidates[candidates %in% available]
  if (!length(hit)) stop("No frozen metadata field found for ", role)
  hit[[1L]]
}
major_col <- find_existing_col(
  c("celltype_major_v1_2_1", "new_major", "celltype_major"), names(md), "major cell class"
)
modality_col <- find_existing_col(
  c("assay_modality", "modality", "technology"), names(md), "assay modality"
)

cell_ids <- intersect(rownames(emb), rownames(md))
if (length(cell_ids) != ncol(obj)) {
  stop("Saved UMAP and frozen metadata do not cover the same 985,486 barcodes")
}
emb <- emb[cell_ids, 1:2, drop = FALSE]
md <- md[cell_ids, , drop = FALSE]

umap_dt <- data.table(
  cell_barcode = cell_ids,
  UMAP_1 = emb[, 1],
  UMAP_2 = emb[, 2],
  assay_modality = as.character(md[[modality_col]]),
  celltype_major_v1_2_1 = as.character(md[[major_col]])
)
if (umap_dt[, anyNA(assay_modality)] || umap_dt[, anyNA(celltype_major_v1_2_1)]) {
  stop("Missing frozen modality or major-class values in the UMAP metadata")
}
set.seed(SEED)
setorder(umap_dt, assay_modality, celltype_major_v1_2_1, cell_barcode)
umap_plot_dt <- umap_dt[, {
  if (.N <= UMAP_CAP_PER_MODALITY_MAJOR) .SD else .SD[sample.int(.N, UMAP_CAP_PER_MODALITY_MAJOR)]
}, by = .(assay_modality, celltype_major_v1_2_1)]
set.seed(SEED + 1L)
umap_plot_dt <- umap_plot_dt[sample.int(.N)]
umap_plot_dt[, modality_display := factor(
  assay_modality,
  levels = c("scRNA", "snRNA"),
  labels = c("scRNA-seq · multi-tissue", "snRNA-seq · brain")
)]

major_order_D <- names(sort(table(umap_dt$celltype_major_v1_2_1), decreasing = TRUE))
umap_plot_dt[, celltype_major_v1_2_1 := factor(celltype_major_v1_2_1, levels = major_order_D)]
fwrite(umap_plot_dt, args[2], sep="\t")
