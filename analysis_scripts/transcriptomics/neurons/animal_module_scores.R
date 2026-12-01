#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(Matrix)
})

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
bundle <- readRDS(args[[1L]])
modules <- fread(args[[2L]])

score_one <- function(row) {
  sample_i <- which(bundle$samples$mast_unit_id == row$mast_unit_id)
  genes <- intersect(strsplit(row$leadingEdge, ";", fixed = TRUE)[[1L]], rownames(bundle$counts))
  stopifnot(length(sample_i) == 6L, length(genes) >= 5L)
  y <- DGEList(bundle$counts[, sample_i, drop = FALSE])
  y <- calcNormFactors(y, method = "TMM")
  log_cpm <- cpm(y, log = TRUE, prior.count = 2)[genes, , drop = FALSE]
  keep <- apply(log_cpm, 1L, sd) > 0
  z <- t(scale(t(log_cpm[keep, , drop = FALSE])))
  out <- copy(bundle$samples[sample_i])
  out[, `:=`(
    module_id = row$module_id,
    publication_abbreviation = row$publication_abbreviation,
    display_name = row$display_name,
    pathway_theme = row$pathway_theme,
    pathway = row$pathway,
    GSEA_FDR = row$GSEA_FDR,
    NES_SPF_minus_GF = row$NES_SPF_minus_GF,
    leading_edge_genes_requested = length(genes),
    leading_edge_genes_scored = sum(keep),
    module_score = colMeans(z)
  )]
  out
}

scores <- rbindlist(lapply(seq_len(nrow(modules)), function(i) score_one(modules[i])))
stopifnot(nrow(scores) == 18L, uniqueN(scores$module_id) == 3L)
fwrite(scores, args[[3L]], sep = "\t")
