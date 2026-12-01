#!/usr/bin/env Rscript
# Bounded replay of the archived v1.2.1 MAST implementation, then the same
# implementation after excluding the 84 Cga+ nuclei. Run from this directory.
options(stringsAsFactors = FALSE, warn = 1, mc.cores = 1L)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({library(data.table); library(Matrix); library(MAST)})
setDTthreads(1L)

zscore_safe <- function(x) {
  s <- sd(x, na.rm = TRUE)
  if (!is.finite(s) || s <= 0) return(rep(0, length(x)))
  as.numeric((x - mean(x, na.rm = TRUE)) / s)
}

# The coefficient is component='logFC', the combined hurdle marginal contrast.
# The old script called it 'continuous'; it is not component='C'.
fit_original_M239 <- function(counts, metadata, sampled_barcodes, label, outdir) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  sampled <- copy(metadata[match(sampled_barcodes, barcode)])
  stopifnot(!anyNA(sampled$barcode), !anyDuplicated(sampled$barcode),
            identical(sampled$barcode, sampled_barcodes), all(sampled_barcodes %in% colnames(counts)))
  counts <- counts[, match(sampled_barcodes, colnames(counts)), drop = FALSE]
  gf <- sampled$condition == "GF"
  detected <- counts > 0
  pct_GF <- Matrix::rowMeans(detected[, gf, drop = FALSE])
  pct_SPF <- Matrix::rowMeans(detected[, !gf, drop = FALSE])
  n_detected_total <- Matrix::rowSums(detected)
  keep <- n_detected_total >= 20L & pmax(pct_GF, pct_SPF) >= 0.05
  genes <- rownames(counts)[keep]
  filter_audit <- data.table(gene = rownames(counts), n_detected_total,
                            pct_expressing_GF = pct_GF, pct_expressing_SPF = pct_SPF,
                            passed_original_filter = keep)
  fwrite(filter_audit, file.path(outdir, paste0(label, "_all_gene_filter_audit.tsv.gz")), sep = "\t")
  stopifnot(length(genes) >= 100L)
  counts <- counts[genes, , drop = FALSE]
  expr_sparse <- counts %*% Diagonal(x = 10000 / pmax(sampled$nCount_RNA, 1))
  dimnames(expr_sparse) <- dimnames(counts)
  expr_sparse@x <- log1p(expr_sparse@x)
  avg_GF_log2 <- Matrix::rowMeans(expr_sparse[, gf, drop = FALSE]) / log(2)
  avg_SPF_log2 <- Matrix::rowMeans(expr_sparse[, !gf, drop = FALSE]) / log(2)
  cdata <- data.frame(condition = factor(sampled$condition, levels = c("SPF", "GF")),
                      cngeneson_z = zscore_safe(sampled$nFeature_RNA),
                      log_umi_z = zscore_safe(log1p(sampled$nCount_RNA)),
                      percent_mito_z = zscore_safe(sampled$percent.mito),
                      row.names = sampled$barcode, check.names = FALSE)
  formula_used <- ~ condition + cngeneson_z + log_umi_z + percent_mito_z
  mm <- model.matrix(formula_used, cdata)
  stopifnot(qr(mm)$rank == ncol(mm), all(is.finite(mm)))
  fdata <- data.frame(primerid = genes, row.names = genes, check.names = FALSE)
  sca <- FromMatrix(exprsArray = as.matrix(expr_sparse), cData = cdata, fData = fdata, check_sanity = TRUE)
  warnings_seen <- character()
  t0 <- Sys.time()
  message(label, " start: ", length(genes), " genes / ", nrow(sampled), " profiles")
  fit <- withCallingHandlers(
    zlm(formula_used, sca = sca, method = "bayesglm", silent = TRUE,
        ebayes = FALSE, parallel = FALSE, force = TRUE),
    warning = function(w) { warnings_seen <<- unique(c(warnings_seen, conditionMessage(w))); invokeRestart("muffleWarning") })
  sm <- as.data.table(summary(fit, doLRT = "conditionGF")$datatable)
  p_col <- grep("Pr\\(>Chisq\\)", names(sm), value = TRUE)
  stopifnot(length(p_col) == 1L)
  h <- sm[contrast == "conditionGF" & component == "H", .(primerid, p_value = get(p_col))]
  ef <- sm[contrast == "conditionGF" & component == "logFC", .(primerid, coef, ci.lo, ci.hi)]
  stopifnot(!anyDuplicated(h$primerid), !anyDuplicated(ef$primerid))
  all <- merge(data.table(primerid = genes), h, by = "primerid", all.x = TRUE)
  all <- merge(all, ef, by = "primerid", all.x = TRUE)
  all[, model_estimable := is.finite(p_value) & is.finite(coef)]
  stats <- data.table(primerid = genes, pct_expressing_GF = pct_GF[genes],
                      pct_expressing_SPF = pct_SPF[genes], n_detected_total = n_detected_total[genes],
                      avg_log2_normalized_GF = avg_GF_log2[genes], avg_log2_normalized_SPF = avg_SPF_log2[genes])
  all <- stats[all, on = "primerid"]
  all[, `:=`(mast_effect_log2_GF_vs_SPF = coef / log(2),
             mast_effect_log2_SPF_vs_GF = -coef / log(2),
             mast_effect_log2_ci_low = ci.lo / log(2), mast_effect_log2_ci_high = ci.hi / log(2),
             p_adj_BH_within_unit = NA_real_, primary_microbiota_DE = NA)]
  all[model_estimable == TRUE, p_adj_BH_within_unit := p.adjust(p_value, "BH")]
  all[model_estimable == TRUE, primary_microbiota_DE := abs(mast_effect_log2_GF_vs_SPF) > 0.5 & p_adj_BH_within_unit < 0.05]
  all[, `:=`(mast_unit_id = "M239", analysis_revision = label,
             direction = fifelse(mast_effect_log2_GF_vs_SPF > 0, "GF_up", "SPF_up"))]
  setnames(all, "primerid", "gene")
  setorder(all, p_adj_BH_within_unit, gene)
  fwrite(all, file.path(outdir, paste0(label, "_all_screened_gene_results.tsv.gz")), sep = "\t", na = "NA")
  fwrite(all[model_estimable == FALSE], file.path(outdir, paste0(label, "_nonestimable_genes.tsv")), sep = "\t")
  fwrite(sampled[, .(barcode, canonical_animal_id, condition, sample_id)],
         file.path(outdir, paste0(label, "_sampled_cells.tsv")), sep = "\t")
  audit <- data.table(analysis_revision = label, seed = 20271607L, animals = uniqueN(sampled$canonical_animal_id),
                      sampled_cells = nrow(sampled), GF_cells = sum(gf), SPF_cells = sum(!gf),
                      genes_screened = length(genes), genes_estimable = sum(all$model_estimable),
                      genes_nonestimable = sum(!all$model_estimable),
                      primary_DE_genes = sum(all$primary_microbiota_DE, na.rm = TRUE),
                      GF_up = sum(all$primary_microbiota_DE & all$direction == "GF_up", na.rm = TRUE),
                      SPF_up = sum(all$primary_microbiota_DE & all$direction == "SPF_up", na.rm = TRUE),
                      formula = paste(deparse(formula_used), collapse = " "), animal_term = FALSE, sex_term = FALSE,
                      model_matrix_rank = qr(mm)$rank, model_matrix_columns = ncol(mm),
                      MAST_version = as.character(packageVersion("MAST")),
                      elapsed_seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")),
                      warnings = paste(warnings_seen, collapse = " | "))
  fwrite(audit, file.path(outdir, paste0(label, "_model_audit.tsv")), sep = "\t")
  message(label, " complete: ", audit$primary_DE_genes, " calls")
  list(results = all, audit = audit)
}

run_M239_sync <- function(counts, metadata, removed, checkpoint, outdir = "results") {
  metadata <- as.data.table(metadata)
  stopifnot(ncol(counts) == 17682L, nrow(metadata) == 17682L, nrow(counts) == 31414L,
            length(removed) == 84L, !anyDuplicated(removed),
            setequal(metadata$barcode, colnames(counts)), all(removed %in% metadata$barcode),
            checkpoint$audit$seed == 20271607L, nrow(checkpoint$sampled_cells) == 3000L,
            identical(checkpoint$audit$formula, "~condition + cngeneson_z + log_umi_z + percent_mito_z"))
  required <- c("barcode", "canonical_animal_id", "condition", "sample_id", "nCount_RNA", "nFeature_RNA", "percent.mito")
  stopifnot(all(required %in% names(metadata)), all(is.finite(metadata$nCount_RNA)),
            all(is.finite(metadata$nFeature_RNA)), all(is.finite(metadata$percent.mito)))
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  choose <- function(md) {
    z <- copy(md); setorder(z, canonical_animal_id, barcode)
    target <- min(500L, z[, .N, by = canonical_animal_id]$N)
    stopifnot(target >= 50L, uniqueN(z$canonical_animal_id) == 6L)
    set.seed(20271607L)
    z[, .SD[sample.int(.N, target, replace = FALSE)], by = canonical_animal_id]
  }
  old <- copy(checkpoint$sampled_cells)
  reconstructed <- choose(metadata)
  stopifnot(setequal(old$barcode, reconstructed$barcode))
  revised <- metadata[!barcode %in% removed]
  new <- choose(revised)
  overlap <- metadata[, .(old_population = .N, new_population = sum(!barcode %in% removed),
                          removed_Cga = sum(barcode %in% removed),
                          old_sampled = sum(barcode %in% old$barcode),
                          new_sampled = sum(barcode %in% new$barcode),
                          removed_Cga_in_old_sample = sum(barcode %in% intersect(removed, old$barcode)),
                          sampled_overlap = sum(barcode %in% intersect(old$barcode, new$barcode))),
                      by = .(canonical_animal_id, condition)]
  fwrite(overlap, file.path(outdir, "sample_overlap_and_population_change.tsv"), sep = "\t")
  fwrite(checkpoint$results, file.path(outdir, "archived_M239_all_gene_results.tsv.gz"), sep = "\t")
  a <- fit_original_M239(counts, metadata, old$barcode, "original_membership_replay", outdir)
  b <- fit_original_M239(counts, metadata, sort(new$barcode), "revised_exclude_Cga84", outdir)
  writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo_annotation_sync.txt"))
  invisible(list(original = a, revised = b))
}

# The study's revised neuronal context excludes Cga-positive nuclei.
if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  if (length(args) != 5L) stop("Usage: COUNTS_RDS CELL_METADATA_TSV EXCLUDED_BARCODES_TSV CHECKPOINT_RDS OUTPUT_DIR")
  counts <- readRDS(args[1]); if (is.list(counts) && !is.null(counts$counts)) counts <- counts$counts
  run_M239_sync(counts, fread(args[2]), fread(args[3])$barcode, readRDS(args[4]), args[5])
}
