#!/usr/bin/env Rscript
# Input: protein-coding pseudobulk counts from the six mice in the Fig. 3h hippocampal pool.
# source() also accepts existing mat (counts) and sm (sample metadata) and leaves de in scope.
suppressPackageStartupMessages({library(data.table); library(DESeq2)})
from_cli <- sys.nframe() == 0L
if (from_cli) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) stop("Usage: Rscript hippocampal_DESeq2.R INPUT.rds OUTPUT.tsv")
  if (identical(normalizePath(args[1]), normalizePath(args[2], mustWork = FALSE))) {
    stop("Choose a separate output file.")
  }
  bundle <- readRDS(args[1])
  mat <- bundle$counts
  sm <- bundle$samples
}
stopifnot(is.matrix(mat), is.numeric(mat), ncol(mat) == 6L, !is.null(rownames(mat)),
          !anyNA(rownames(mat)), all(nzchar(rownames(mat))), !anyDuplicated(rownames(mat)),
          all(is.finite(mat)), all(mat >= 0), all(colSums(mat) > 0),
          is.data.frame(sm), nrow(sm) == 6L, all(c("pb_sample_id", "condition") %in% names(sm)),
          identical(colnames(mat), sm$pb_sample_id), !anyNA(sm$pb_sample_id),
          all(nzchar(sm$pb_sample_id)), !anyDuplicated(sm$pb_sample_id),
          !anyNA(sm$condition), sum(sm$condition == "GF") == 3L, sum(sm$condition == "SPF") == 3L)

# The model below is the study's fit_broad_lineage.R, lines 97–115.
    stopifnot(all(mat <= .Machine$integer.max), all(mat == round(mat)))
    storage.mode(mat) <- "integer"
    mat <- mat[rowSums(mat) >= 10L, , drop = FALSE]
    stopifnot(nrow(mat) >= 1000L)
    cd <- data.frame(condition = factor(sm$condition, levels = c("GF", "SPF")), row.names = sm$pb_sample_id)
    dds <- DESeqDataSetFromMatrix(mat, cd, ~condition)
    sf_type <- "ratio"
    dds <- tryCatch(DESeq(dds, quiet = TRUE), error = function(e) {
      if (!grepl("every gene contains at least one zero|geometric means", conditionMessage(e), ignore.case = TRUE)) stop(e)
      sf_type <<- "poscounts_fallback"
      DESeq(dds, quiet = TRUE, sfType = "poscounts")
    })
    de <- as.data.table(as.data.frame(results(dds, contrast = c("condition", "SPF", "GF"),
                                            independentFiltering = FALSE, cooksCutoff = TRUE, alpha = 0.05)),
                        keep.rownames = "gene")
    de[, FDR := p.adjust(pvalue, "BH")]
    de[, trade_keep := is.finite(log2FoldChange) & is.finite(lfcSE) & lfcSE > 0 &
                         abs(log2FoldChange) <= 10 & is.finite(pvalue)]
    de[, primary_DE := is.finite(FDR) & FDR < 0.05 & abs(log2FoldChange) > 0.5]

# Approximate 95% Wald intervals used in Fig. 3h.
de[, `:=`(CI_low = log2FoldChange - qnorm(.975)*lfcSE,
          CI_high = log2FoldChange + qnorm(.975)*lfcSE)]
if (from_cli) {
  display_genes <- c("Hmgcs1", "Fasn", "Dhcr24", "Cldn11")
  stopifnot(all(display_genes %in% de$gene))
  if (!dir.exists(dirname(args[2]))) dir.create(dirname(args[2]), recursive = TRUE)
  fwrite(de, args[2], sep = "\t", na = "NA")
  print(de[match(display_genes, gene), .(gene, log2FoldChange, CI_low, CI_high, pvalue, FDR)])
}
