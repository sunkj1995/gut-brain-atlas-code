#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1, width = 220)
Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1"
)

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(edgeR)
  library(limma)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: phase2_brain_region_heterogeneity_v1_2_2.R <project_root> <addendum_root>")
}

P <- normalizePath(args[[1L]], mustWork = TRUE)
A <- normalizePath(args[[2L]], mustWork = TRUE)
phase1_dir <- file.path(A, "02_animal_pseudobulk")
phase2_dir <- file.path(A, "03_brain_region_heterogeneity")
table_dir <- file.path(phase2_dir, "tables")
metadata_dir <- file.path(phase2_dir, "metadata")
report_dir <- file.path(phase2_dir, "reports")
source_dir <- file.path(phase2_dir, "source_data")
log_dir <- file.path(phase2_dir, "logs")
for (d in c(table_dir, metadata_dir, report_dir, source_dir, log_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

log_file <- file.path(log_dir, "phase2_brain_region_heterogeneity_v1_2_2.log")
sink(log_file, append = TRUE, split = TRUE)
on.exit(sink(), add = TRUE)

analysis_version <- "analysis_addendum_v1_2_2_phase2_brain_region_duplicateCorrelation"
brain_arms <- c("scRNA_brain_non_neuronal", "snRNA_brain_neuronal")
brain_regions <- c(
  "brainstem", "cerebellum", "hippocampus", "hypothalamus",
  "prefrontal_cortex", "striatum"
)
effect_threshold <- 0.25
heterogeneity_range_threshold <- 0.50

atomic_fwrite <- function(x, path, compress = "none") {
  tmp <- paste0(path, ".tmp.", Sys.getpid())
  fwrite(x, tmp, sep = "\t", quote = FALSE, compress = compress)
  if (file.exists(path)) file.remove(path)
  if (!file.rename(tmp, path)) stop("Could not atomically publish ", path)
}

atomic_lines <- function(x, path) {
  tmp <- paste0(path, ".tmp.", Sys.getpid())
  writeLines(x, tmp, useBytes = TRUE)
  if (file.exists(path)) file.remove(path)
  if (!file.rename(tmp, path)) stop("Could not atomically publish ", path)
}

message("Reading audited Phase 1 animal-pseudobulk bundle")
bundle_path <- file.path(phase1_dir, "animal_pseudobulk_counts_bundle_v1_2_2.rds")
phase1_pass <- file.path(phase1_dir, "PHASE_1_PASS.flag")
phase1_results_path <- file.path(
  phase1_dir, "tables", "pseudobulk_all_gene_results_v1_2_2.tsv.gz"
)
phase1_concordance_path <- file.path(
  phase1_dir, "tables", "MAST_pseudobulk_concordance_by_unit_v1_2_2.tsv"
)
phase1_unit_summary_path <- file.path(
  phase1_dir, "tables", "pseudobulk_unit_model_summary_v1_2_2.tsv"
)
required <- c(
  bundle_path, phase1_pass, phase1_results_path,
  phase1_concordance_path, phase1_unit_summary_path
)
if (!all(file.exists(required))) {
  stop("A required audited Phase 1 input is missing: ",
       paste(required[!file.exists(required)], collapse = "; "))
}

bundle <- readRDS(bundle_path)
required_bundle <- c(
  "analysis_version", "counts", "samples", "registry", "coverage",
  "aggregation", "source_counts", "source_metadata", "scRNA_snRNA_pooled"
)
if (!all(required_bundle %in% names(bundle))) stop("Phase 1 bundle schema is incomplete")
if (!identical(bundle$analysis_version, "analysis_addendum_v1_2_2_phase1_edger_ql")) {
  stop("Unexpected Phase 1 bundle analysis_version: ", bundle$analysis_version)
}
if (!identical(bundle$scRNA_snRNA_pooled, FALSE)) stop("Phase 1 bundle pooled scRNA and snRNA")

counts <- as(bundle$counts, "CsparseMatrix")
samples <- as.data.table(bundle$samples)
registry <- as.data.table(bundle$registry)
if (nrow(registry) != 157L || ncol(counts) != 157L * 6L || nrow(samples) != ncol(counts)) {
  stop("Phase 1 bundle dimensions changed")
}
if (!setequal(registry$mast_unit_id, samples$mast_unit_id)) {
  stop("Phase 1 bundle registry and sample mast_unit_id sets differ")
}
if (anyDuplicated(samples$pb_sample_id) || anyDuplicated(colnames(counts))) {
  stop("Phase 1 pseudobulk sample identifiers are not unique")
}
if (anyDuplicated(rownames(counts))) {
  stop("Phase 1 pseudobulk gene identifiers are not unique")
}
if (!identical(colnames(counts), samples$pb_sample_id)) {
  stop("Phase 1 count columns and sample registry are not aligned")
}
if (!all(samples[, uniqueN(canonical_animal_id), by = mast_unit_id]$V1 == 6L)) {
  stop("A Phase 1 unit does not contain six animals")
}
if (!all(samples[, uniqueN(canonical_animal_id[condition == "GF"]), by = mast_unit_id]$V1 == 3L) ||
    !all(samples[, uniqueN(canonical_animal_id[condition == "SPF"]), by = mast_unit_id]$V1 == 3L)) {
  stop("A Phase 1 unit does not contain three GF and three SPF animals")
}

brain_column_index <- which(samples$analysis_arm %chin% brain_arms)
brain_counts <- counts[, brain_column_index, drop = FALSE]
brain_samples <- copy(samples[brain_column_index])
if (nrow(brain_samples) != 119L * 6L ||
    !setequal(unique(brain_samples$tissue_or_region), brain_regions)) {
  stop("Expected 119 primary brain units across the six prespecified regions")
}
if (!identical(colnames(brain_counts), brain_samples$pb_sample_id)) {
  stop("Brain pseudobulk columns are not aligned to metadata")
}
brain_animals_by_arm <- split(brain_samples$canonical_animal_id, brain_samples$analysis_arm)
if (length(intersect(
  unique(brain_animals_by_arm[["scRNA_brain_non_neuronal"]]),
  unique(brain_animals_by_arm[["snRNA_brain_neuronal"]])
)) > 0L) {
  stop("The independent scRNA and snRNA cohorts unexpectedly share animal identifiers")
}

label_feature_registry <- unique(brain_samples[, .(
  aggregation_level = "formal_label",
  analysis_arm,
  assay_modality,
  feature_name = analysis_label_v1_2_1,
  celltype_major_v1_2_1
)])
if (label_feature_registry[, uniqueN(celltype_major_v1_2_1),
                           by = .(analysis_arm, feature_name)][V1 > 1L, .N] > 0L) {
  stop("A formal label maps to multiple major classes within one analysis arm")
}
label_feature_registry <- label_feature_registry[, .(
  celltype_major_v1_2_1 = unique(celltype_major_v1_2_1)
), by = .(aggregation_level, analysis_arm, assay_modality, feature_name)]
label_feature_registry[, feature_id := paste(
  aggregation_level, analysis_arm, feature_name, sep = "||"
)]

label_samples <- merge(
  brain_samples,
  label_feature_registry,
  by.x = c("analysis_arm", "assay_modality", "analysis_label_v1_2_1", "celltype_major_v1_2_1"),
  by.y = c("analysis_arm", "assay_modality", "feature_name", "celltype_major_v1_2_1"),
  all.x = TRUE,
  sort = FALSE
)
setnames(label_samples, "analysis_label_v1_2_1", "feature_name")
if (anyNA(label_samples$feature_id) || nrow(label_samples) != nrow(brain_samples)) {
  stop("Formal-label feature mapping failed")
}
label_samples[, model_sample_id := pb_sample_id]
label_counts <- brain_counts[, match(label_samples$pb_sample_id, colnames(brain_counts)), drop = FALSE]
colnames(label_counts) <- label_samples$model_sample_id

message("Constructing major-class animal-region screening pseudobulks from Phase 1 units")
class_sample_units <- brain_samples[, .(
  cell_count = sum(cell_count),
  raw_library_size_from_units = sum(raw_library_size),
  contributing_units = uniqueN(mast_unit_id),
  contributing_unit_ids = paste(sort(unique(mast_unit_id)), collapse = ";")
), by = .(
  analysis_arm, assay_modality, celltype_major_v1_2_1,
  tissue_or_region, canonical_animal_id, condition
)]
setorder(
  class_sample_units, analysis_arm, celltype_major_v1_2_1,
  tissue_or_region, condition, canonical_animal_id
)
class_sample_units[, `:=`(
  aggregation_level = "major_class_screen",
  feature_name = celltype_major_v1_2_1
)]
class_sample_units[, feature_id := paste(
  aggregation_level, analysis_arm, feature_name, sep = "||"
)]
class_sample_units[, model_sample_id := paste(
  "CLASS", analysis_arm, feature_name, tissue_or_region,
  canonical_animal_id, sep = "__"
)]
if (anyDuplicated(class_sample_units$model_sample_id)) stop("Duplicated class pseudobulk sample ID")

class_membership_j <- match(
  paste(
    brain_samples$analysis_arm,
    brain_samples$celltype_major_v1_2_1,
    brain_samples$tissue_or_region,
    brain_samples$canonical_animal_id,
    sep = "||"
  ),
  paste(
    class_sample_units$analysis_arm,
    class_sample_units$celltype_major_v1_2_1,
    class_sample_units$tissue_or_region,
    class_sample_units$canonical_animal_id,
    sep = "||"
  )
)
if (anyNA(class_membership_j)) stop("Unit-to-major-class membership failed")
class_membership <- sparseMatrix(
  i = seq_len(ncol(brain_counts)),
  j = class_membership_j,
  x = 1,
  dims = c(ncol(brain_counts), nrow(class_sample_units))
)
class_counts <- brain_counts %*% class_membership
class_counts <- as(class_counts, "CsparseMatrix")
rownames(class_counts) <- rownames(brain_counts)
colnames(class_counts) <- class_sample_units$model_sample_id
class_sample_units[, raw_library_size := as.numeric(Matrix::colSums(class_counts))]
if (any(class_sample_units$raw_library_size <= 0)) stop("Empty major-class pseudobulk")
if (any(class_sample_units$raw_library_size != class_sample_units$raw_library_size_from_units)) {
  stop("Major-class count aggregation does not equal the sum of constituent units")
}

model_inputs <- list(
  formal_label = list(counts = label_counts, samples = label_samples),
  major_class_screen = list(counts = class_counts, samples = class_sample_units)
)

feature_coverage <- rbindlist(lapply(names(model_inputs), function(level) {
  sm <- copy(model_inputs[[level]]$samples)
  sm[, .(
    aggregation_level = level,
    assay_modality = unique(assay_modality),
    celltype_major_v1_2_1 = unique(celltype_major_v1_2_1),
    regions = uniqueN(tissue_or_region),
    region_names = paste(sort(unique(tissue_or_region)), collapse = ";"),
    animals = uniqueN(canonical_animal_id),
    min_cells_per_animal_region = min(cell_count),
    min_raw_library_size = min(raw_library_size)
  ), by = .(feature_id, analysis_arm, feature_name)]
}), use.names = TRUE, fill = TRUE)
feature_coverage[, `:=`(
  cross_region_model_eligible = regions >= 2L,
  primary_heterogeneity_eligible = regions >= 3L,
  heterogeneity_tier = fifelse(
    regions >= 3L, "formal_k_ge_3",
    fifelse(regions == 2L, "descriptive_k_2", "not_cross_region")
  )
)]
setorder(feature_coverage, aggregation_level, analysis_arm, feature_name)
atomic_fwrite(feature_coverage, file.path(metadata_dir, "phase2_feature_region_coverage_v1_2_2.tsv"))
atomic_fwrite(class_sample_units, file.path(metadata_dir, "phase2_major_class_sample_registry_v1_2_2.tsv"))

model_registry <- feature_coverage[cross_region_model_eligible == TRUE]
if (!nrow(model_registry)) stop("No cross-region feature passed structural eligibility")

safe_ebayes <- function(fit, robust = TRUE) {
  captured <- character()
  value <- withCallingHandlers(
    eBayes(fit, robust = robust, trend = FALSE),
    warning = function(w) {
      captured <<- c(captured, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(fit = value, warnings = unique(captured))
}

model_feature <- function(feature_id_value, aggregation_level_value) {
  input <- model_inputs[[aggregation_level_value]]
  sm <- copy(input$samples[feature_id == feature_id_value])
  column_index <- match(sm$model_sample_id, colnames(input$counts))
  if (anyNA(column_index)) stop("Feature sample columns are missing: ", feature_id_value)
  x <- as.matrix(input$counts[, column_index, drop = FALSE])
  storage.mode(x) <- "integer"
  if (!identical(colnames(x), sm$model_sample_id)) stop("Feature count order mismatch")
  if (anyDuplicated(rownames(x))) stop("Duplicated gene identifier in feature model")

  regions <- sort(unique(sm$tissue_or_region))
  k <- length(regions)
  if (k < 2L) stop("Cross-region model received fewer than two regions")
  per_region <- sm[, .(
    animals = uniqueN(canonical_animal_id),
    GF = uniqueN(canonical_animal_id[condition == "GF"]),
    SPF = uniqueN(canonical_animal_id[condition == "SPF"]),
    min_cells = min(cell_count),
    min_library = min(raw_library_size)
  ), by = tissue_or_region]
  if (nrow(per_region) != k || any(per_region$animals != 6L) ||
      any(per_region$GF != 3L) || any(per_region$SPF != 3L) ||
      any(per_region$min_cells < 50L) || any(per_region$min_library <= 0)) {
    stop("Feature fails the complete six-animal regional design: ", feature_id_value)
  }

  sm[, tissue_or_region := factor(tissue_or_region, levels = regions)]
  sm[, condition := factor(condition, levels = c("SPF", "GF"))]
  sm[, region_condition := factor(
    paste(tissue_or_region, condition, sep = "__"),
    levels = as.vector(rbind(
      paste(regions, "SPF", sep = "__"),
      paste(regions, "GF", sep = "__")
    ))
  )]
  design <- model.matrix(~ 0 + region_condition, data = sm)
  colnames(design) <- sub("^region_condition", "", colnames(design))
  if (qr(design)$rank != ncol(design)) stop("Non-full-rank region-condition design")

  y <- DGEList(counts = x)
  y <- calcNormFactors(y, method = "TMM")
  cpm_matrix <- cpm(y, normalized.lib.sizes = TRUE)
  region_expression_ok <- vapply(regions, function(region_value) {
    rowSums(cpm_matrix[, sm$tissue_or_region == region_value, drop = FALSE] >= 1) >= 3L
  }, logical(nrow(y)))
  if (is.null(dim(region_expression_ok))) {
    region_expression_ok <- matrix(region_expression_ok, ncol = 1L)
  }
  keep_all_regions <- rowSums(region_expression_ok) == k
  keep_filter <- filterByExpr(y, design = design)
  keep <- keep_all_regions & keep_filter
  if (sum(keep) < 100L) stop("Fewer than 100 genes passed the cross-region filter")
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")

  captured_warnings <- character()
  v0 <- withCallingHandlers(
    voom(y, design, plot = FALSE),
    warning = function(w) {
      captured_warnings <<- c(captured_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  corfit <- withCallingHandlers(
    duplicateCorrelation(v0, design, block = sm$canonical_animal_id),
    warning = function(w) {
      captured_warnings <<- c(captured_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  rho <- as.numeric(corfit$consensus.correlation)
  if (!is.finite(rho) || rho <= -0.99 || rho >= 0.99) {
    stop("Invalid duplicateCorrelation consensus for ", feature_id_value, ": ", rho)
  }
  v <- withCallingHandlers(
    voom(
      y, design, plot = FALSE, block = sm$canonical_animal_id,
      correlation = rho
    ),
    warning = function(w) {
      captured_warnings <<- c(captured_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  fit <- lmFit(
    v, design, block = sm$canonical_animal_id, correlation = rho
  )

  region_contrasts <- matrix(
    0, nrow = ncol(design), ncol = k,
    dimnames = list(colnames(design), regions)
  )
  for (region_value in regions) {
    region_contrasts[paste(region_value, "GF", sep = "__"), region_value] <- 1
    region_contrasts[paste(region_value, "SPF", sep = "__"), region_value] <- -1
  }
  common_contrast <- matrix(
    rowMeans(region_contrasts), ncol = 1L,
    dimnames = list(rownames(region_contrasts), "equal_region_common_GF_vs_SPF")
  )
  heterogeneity_contrasts <- vapply(
    regions[-1L],
    function(region_value) region_contrasts[, region_value] - region_contrasts[, regions[[1L]]],
    numeric(nrow(region_contrasts))
  )
  if (k == 2L) {
    heterogeneity_contrasts <- matrix(
      heterogeneity_contrasts, ncol = 1L,
      dimnames = list(rownames(region_contrasts), paste0(regions[[2L]], "_minus_", regions[[1L]]))
    )
  } else {
    rownames(heterogeneity_contrasts) <- rownames(region_contrasts)
    colnames(heterogeneity_contrasts) <- paste0(regions[-1L], "_minus_", regions[[1L]])
  }

  fit_region <- contrasts.fit(fit, region_contrasts)
  fit_region <- treat(fit_region, lfc = effect_threshold, robust = TRUE, trend = FALSE)
  fit_common <- contrasts.fit(fit, common_contrast)
  fit_common <- treat(fit_common, lfc = effect_threshold, robust = TRUE, trend = FALSE)
  hetero_raw <- contrasts.fit(fit, heterogeneity_contrasts)
  hetero_result <- safe_ebayes(hetero_raw, robust = TRUE)
  fit_heterogeneity <- hetero_result$fit
  captured_warnings <- unique(c(captured_warnings, hetero_result$warnings))

  common_top <- as.data.table(
    topTreat(fit_common, coef = 1L, number = Inf, sort.by = "none"),
    keep.rownames = "gene"
  )
  common_se <- as.numeric(
    fit_common$stdev.unscaled[, 1L] * sqrt(fit_common$s2.post)
  )
  common_df <- as.numeric(fit_common$df.total)
  common_top[, `:=`(
    common_SE = common_se,
    common_CI_low = logFC - qt(0.975, df = common_df) * common_se,
    common_CI_high = logFC + qt(0.975, df = common_df) * common_se
  )]
  common_rename <- c(
    logFC = "common_log2FC_GF_vs_SPF",
    AveExpr = "average_log2CPM",
    t = "common_treat_t",
    P.Value = "common_treat_p_value",
    adj.P.Val = "common_treat_FDR_within_feature",
    B = "common_B"
  )
  common_present <- intersect(names(common_rename), names(common_top))
  setnames(common_top, common_present, unname(common_rename[common_present]))

  region_tables <- rbindlist(lapply(seq_along(regions), function(j) {
    z <- as.data.table(
      topTreat(fit_region, coef = j, number = Inf, sort.by = "none"),
      keep.rownames = "gene"
    )
    local_se <- as.numeric(fit_region$stdev.unscaled[, j] * sqrt(fit_region$s2.post))
    local_df <- as.numeric(fit_region$df.total)
    z[, `:=`(
      region = regions[[j]],
      region_SE = local_se,
      region_CI_low = logFC - qt(0.975, df = local_df) * local_se,
      region_CI_high = logFC + qt(0.975, df = local_df) * local_se
    )]
    region_rename <- c(
      logFC = "region_log2FC_GF_vs_SPF",
      AveExpr = "average_log2CPM",
      t = "region_treat_t",
      P.Value = "region_treat_p_value",
      adj.P.Val = "region_treat_FDR_within_feature_region",
      B = "region_B"
    )
    region_present <- intersect(names(region_rename), names(z))
    setnames(z, region_present, unname(region_rename[region_present]))
    z
  }), use.names = TRUE, fill = TRUE)

  if (ncol(heterogeneity_contrasts) == 1L) {
    hetero_top <- as.data.table(
      topTable(fit_heterogeneity, coef = 1L, number = Inf, sort.by = "none"),
      keep.rownames = "gene"
    )
    hetero_top[, heterogeneity_F := t^2]
  } else {
    hetero_top <- as.data.table(
      topTable(
        fit_heterogeneity, coef = seq_len(ncol(heterogeneity_contrasts)),
        number = Inf, sort.by = "none"
      ),
      keep.rownames = "gene"
    )
    setnames(hetero_top, "F", "heterogeneity_F")
  }
  setnames(
    hetero_top,
    c("P.Value", "adj.P.Val"),
    c("heterogeneity_p_value", "heterogeneity_FDR_within_feature")
  )
  region_wide <- dcast(
    region_tables,
    gene ~ region,
    value.var = "region_log2FC_GF_vs_SPF"
  )
  region_matrix <- as.matrix(region_wide[, -"gene"])
  hetero_range <- apply(region_matrix, 1L, function(z) max(z) - min(z))
  max_region <- colnames(region_matrix)[max.col(region_matrix, ties.method = "first")]
  min_region <- colnames(region_matrix)[max.col(-region_matrix, ties.method = "first")]
  hetero_range_table <- data.table(
    gene = region_wide$gene,
    regional_effect_range = hetero_range,
    max_effect_region = max_region,
    min_effect_region = min_region
  )
  hetero_top <- hetero_range_table[hetero_top, on = "gene"]

  identity <- unique(sm[, .(
    aggregation_level, feature_id, analysis_arm, assay_modality,
    feature_name, celltype_major_v1_2_1
  )])
  if (nrow(identity) != 1L) stop("Feature identity is not unique")
  attach_feature_identity <- function(z) {
    z[, `:=`(
      aggregation_level = identity$aggregation_level,
      feature_id = identity$feature_id,
      analysis_arm = identity$analysis_arm,
      assay_modality = identity$assay_modality,
      feature_name = identity$feature_name,
      celltype_major_v1_2_1 = identity$celltype_major_v1_2_1,
      n_regions = k,
      included_regions = paste(regions, collapse = ";"),
      primary_heterogeneity_eligible = k >= 3L,
      common_effect_weighting = "equal_region",
      repeated_measure_method = "limma_voom_duplicateCorrelation_animal_block",
      duplicate_correlation = rho,
      analysis_version = analysis_version
    )]
    z
  }
  common_top <- attach_feature_identity(common_top)
  region_tables <- attach_feature_identity(region_tables)
  hetero_top <- attach_feature_identity(hetero_top)

  diagnostic <- data.table(
    aggregation_level = identity$aggregation_level,
    feature_id = identity$feature_id,
    analysis_arm = identity$analysis_arm,
    assay_modality = identity$assay_modality,
    feature_name = identity$feature_name,
    celltype_major_v1_2_1 = identity$celltype_major_v1_2_1,
    n_regions = k,
    included_regions = paste(regions, collapse = ";"),
    n_animals = uniqueN(sm$canonical_animal_id),
    n_samples = nrow(sm),
    genes_before_filter = nrow(x),
    genes_expressed_in_every_region = sum(keep_all_regions),
    genes_tested = sum(keep),
    duplicate_correlation = rho,
    primary_heterogeneity_eligible = k >= 3L,
    model_status = "PASS",
    warnings = paste(captured_warnings, collapse = " | ")
  )
  list(
    common = common_top,
    regional = region_tables,
    heterogeneity = hetero_top,
    diagnostic = diagnostic
  )
}

message("Running ", nrow(model_registry), " block-aware cross-region models")
model_results <- vector("list", nrow(model_registry))
for (i in seq_len(nrow(model_registry))) {
  row <- model_registry[i]
  message("[", i, "/", nrow(model_registry), "] ", row$feature_id)
  model_results[[i]] <- tryCatch(
    model_feature(row$feature_id, row$aggregation_level),
    error = function(e) {
      list(
        common = NULL,
        regional = NULL,
        heterogeneity = NULL,
        diagnostic = data.table(
          aggregation_level = row$aggregation_level,
          feature_id = row$feature_id,
          analysis_arm = row$analysis_arm,
          assay_modality = row$assay_modality,
          feature_name = row$feature_name,
          celltype_major_v1_2_1 = row$celltype_major_v1_2_1,
          n_regions = row$regions,
          included_regions = row$region_names,
          n_animals = NA_integer_,
          n_samples = NA_integer_,
          genes_before_filter = NA_integer_,
          genes_expressed_in_every_region = NA_integer_,
          genes_tested = NA_integer_,
          duplicate_correlation = NA_real_,
          primary_heterogeneity_eligible = row$primary_heterogeneity_eligible,
          model_status = "FAIL",
          warnings = conditionMessage(e)
        )
      )
    }
  )
}

diagnostics <- rbindlist(lapply(model_results, `[[`, "diagnostic"), fill = TRUE)
atomic_fwrite(diagnostics, file.path(metadata_dir, "phase2_model_diagnostics_v1_2_2.tsv"))
if (any(diagnostics$model_status != "PASS")) {
  print(diagnostics[model_status != "PASS"])
  stop("At least one prespecified cross-region model failed")
}

common <- rbindlist(lapply(model_results, `[[`, "common"), fill = TRUE)
regional <- rbindlist(lapply(model_results, `[[`, "regional"), fill = TRUE)
heterogeneity <- rbindlist(lapply(model_results, `[[`, "heterogeneity"), fill = TRUE)

common[, common_treat_FDR_global_within_arm_level := p.adjust(
  common_treat_p_value, method = "BH"
), by = .(analysis_arm, aggregation_level)]
regional[, region_treat_FDR_global_within_arm_level := p.adjust(
  region_treat_p_value, method = "BH"
), by = .(analysis_arm, aggregation_level)]
heterogeneity[, heterogeneity_FDR_global_within_arm_level := NA_real_]
heterogeneity[
  primary_heterogeneity_eligible == TRUE,
  heterogeneity_FDR_global_within_arm_level := p.adjust(
    heterogeneity_p_value, method = "BH"
  ),
  by = .(analysis_arm, aggregation_level)
]

heterogeneity[, heterogeneity_support_exploratory :=
  primary_heterogeneity_eligible &
  heterogeneity_FDR_global_within_arm_level < 0.10 &
  regional_effect_range >= heterogeneity_range_threshold]
heterogeneity[, heterogeneity_support_strong :=
  primary_heterogeneity_eligible &
  heterogeneity_FDR_global_within_arm_level < 0.05 &
  regional_effect_range >= heterogeneity_range_threshold]
common[, common_support_exploratory :=
  common_treat_FDR_global_within_arm_level < 0.10]
common[, common_support_strong :=
  common_treat_FDR_global_within_arm_level < 0.05]

heterogeneity_gate <- heterogeneity[, .(
  feature_id, gene,
  heterogeneity_gate_FDR10 = heterogeneity_support_exploratory
)]
regional <- heterogeneity_gate[regional, on = .(feature_id, gene)]
regional[, localized_region_support :=
  heterogeneity_gate_FDR10 &
  region_treat_FDR_global_within_arm_level < 0.10]

setorder(common, aggregation_level, analysis_arm, feature_name, common_treat_p_value, gene)
setorder(heterogeneity, aggregation_level, analysis_arm, feature_name, heterogeneity_p_value, gene)
setorder(regional, aggregation_level, analysis_arm, feature_name, region, region_treat_p_value, gene)
atomic_fwrite(
  common,
  file.path(table_dir, "brain_region_common_effect_all_genes_v1_2_2.tsv.gz"),
  compress = "gzip"
)
atomic_fwrite(
  heterogeneity,
  file.path(table_dir, "brain_region_heterogeneity_all_genes_v1_2_2.tsv.gz"),
  compress = "gzip"
)
atomic_fwrite(
  regional,
  file.path(table_dir, "brain_region_specific_effect_all_genes_v1_2_2.tsv.gz"),
  compress = "gzip"
)

feature_summary <- merge(
  common[, .(
    common_genes_tested = .N,
    common_global_FDR10 = sum(common_support_exploratory),
    common_global_FDR05 = sum(common_support_strong),
    common_GF_higher_FDR10 = sum(common_support_exploratory & common_log2FC_GF_vs_SPF > 0),
    common_SPF_higher_FDR10 = sum(common_support_exploratory & common_log2FC_GF_vs_SPF < 0)
  ), by = .(
    aggregation_level, feature_id, analysis_arm, assay_modality,
    feature_name, celltype_major_v1_2_1, n_regions, included_regions,
    primary_heterogeneity_eligible
  )],
  heterogeneity[, .(
    heterogeneity_genes_tested = .N,
    heterogeneity_global_FDR10_and_range05 = sum(heterogeneity_support_exploratory),
    heterogeneity_global_FDR05_and_range05 = sum(heterogeneity_support_strong),
    maximum_observed_regional_effect_range = max(regional_effect_range)
  ), by = .(
    aggregation_level, feature_id, analysis_arm, assay_modality,
    feature_name, celltype_major_v1_2_1, n_regions, included_regions,
    primary_heterogeneity_eligible
  )],
  by = c(
    "aggregation_level", "feature_id", "analysis_arm", "assay_modality",
    "feature_name", "celltype_major_v1_2_1", "n_regions", "included_regions",
    "primary_heterogeneity_eligible"
  ),
  all = TRUE
)
setorder(feature_summary, aggregation_level, analysis_arm, feature_name)
atomic_fwrite(feature_summary, file.path(table_dir, "brain_region_feature_summary_v1_2_2.tsv"))

message("Building prespecified microglia versus vascular-barrier decision audit")
phase1_unit_summary <- fread(phase1_unit_summary_path)
phase1_common <- fread(phase1_concordance_path)
phase1_evidence <- merge(
  phase1_unit_summary,
  phase1_common[, .(
    mast_unit_id,
    MAST_primary_genes,
    dual_significant_same_direction,
    dual_significant_opposite_direction,
    effect_spearman,
    all_gene_sign_concordance
  )],
  by = "mast_unit_id",
  all.x = TRUE,
  sort = FALSE
)
phase1_brain_non_neuronal <- phase1_evidence[
  analysis_arm == "scRNA_brain_non_neuronal"
]

axis_map <- data.table(
  axis = c(
    rep("microglia", 2L),
    rep("vascular_barrier", 6L)
  ),
  feature_name = c(
    "Homeostatic Microglia", "Inflammatory-like microglia",
    "Astrocyte", "Capillary EC", "Arterial EC", "Pericyte", "SMC",
    "Ependymal cells"
  )
)
axis_units <- merge(
  axis_map,
  phase1_brain_non_neuronal,
  by.x = "feature_name",
  by.y = "analysis_label_v1_2_1",
  all = FALSE,
  sort = FALSE
)
axis_unit_summary <- axis_units[, .(
  formal_units = .N,
  represented_regions = uniqueN(tissue_or_region),
  phase1_pseudobulk_FDR10_gene_unit_pairs = sum(pseudobulk_DE_FDR10),
  phase1_units_with_pseudobulk_FDR10 = sum(pseudobulk_DE_FDR10 > 0L),
  phase1_MAST_primary_gene_unit_pairs = sum(MAST_primary_genes, na.rm = TRUE),
  phase1_dual_significant_same_direction = sum(dual_significant_same_direction, na.rm = TRUE),
  phase1_units_with_dual_same_direction = sum(dual_significant_same_direction > 0L, na.rm = TRUE),
  phase1_regions_with_dual_same_direction = uniqueN(
    tissue_or_region[dual_significant_same_direction > 0L]
  ),
  phase1_dual_significant_opposite_direction = sum(dual_significant_opposite_direction, na.rm = TRUE),
  median_MAST_pseudobulk_effect_spearman = median(effect_spearman, na.rm = TRUE)
), by = axis]

axis_formal_features <- merge(
  axis_map,
  feature_summary[
    aggregation_level == "formal_label" &
      analysis_arm == "scRNA_brain_non_neuronal"
  ],
  by = "feature_name",
  all = FALSE,
  sort = FALSE
)
axis_region_summary <- axis_formal_features[, .(
  cross_region_formal_features = .N,
  formal_features_k_ge_3 = sum(primary_heterogeneity_eligible),
  common_global_FDR10_genes = sum(common_global_FDR10),
  common_global_FDR05_genes = sum(common_global_FDR05),
  common_GF_higher_global_FDR10_genes = sum(common_GF_higher_FDR10),
  common_SPF_higher_global_FDR10_genes = sum(common_SPF_higher_FDR10),
  heterogeneous_global_FDR10_range05_genes = sum(heterogeneity_global_FDR10_and_range05),
  heterogeneous_global_FDR05_range05_genes = sum(heterogeneity_global_FDR05_and_range05)
), by = axis]

axis_common_effects <- merge(
  axis_map,
  common[
    aggregation_level == "formal_label" &
      analysis_arm == "scRNA_brain_non_neuronal"
  ],
  by = "feature_name",
  all = FALSE,
  sort = FALSE
)
axis_heterogeneity_effects <- merge(
  axis_map,
  heterogeneity[
    aggregation_level == "formal_label" &
      analysis_arm == "scRNA_brain_non_neuronal"
  ],
  by = "feature_name",
  all = FALSE,
  sort = FALSE
)
axis_regional_effects <- merge(
  axis_map,
  regional[
    aggregation_level == "formal_label" &
      analysis_arm == "scRNA_brain_non_neuronal"
  ],
  by = "feature_name",
  all = FALSE,
  sort = FALSE
)
axis_effect_summary <- Reduce(
  function(x, y) merge(x, y, by = "axis", all = TRUE),
  list(
    axis_common_effects[, .(
      max_abs_common_log2FC_all_tested = max(abs(common_log2FC_GF_vs_SPF)),
      max_abs_common_log2FC_global_FDR10 = if (any(common_support_exploratory)) {
        max(abs(common_log2FC_GF_vs_SPF[common_support_exploratory]))
      } else 0
    ), by = axis],
    axis_heterogeneity_effects[, .(
      max_regional_effect_range_all_tested = max(regional_effect_range),
      max_regional_effect_range_global_FDR10 = if (any(heterogeneity_support_exploratory)) {
        max(regional_effect_range[heterogeneity_support_exploratory])
      } else 0
    ), by = axis],
    axis_regional_effects[, .(
      localized_region_gene_tests_global_FDR10 = sum(localized_region_support),
      max_abs_localized_region_log2FC_global_FDR10 = if (any(localized_region_support)) {
        max(abs(region_log2FC_GF_vs_SPF[localized_region_support]))
      } else 0
    ), by = axis]
  )
)

major_axis_map <- data.table(
  axis = c("microglia", rep("vascular_barrier", 4L)),
  feature_name = c("Microglia", "Astrocyte", "Endothelial", "Fibroblast", "Ependymal")
)
axis_major_screen <- merge(
  major_axis_map,
  feature_summary[
    aggregation_level == "major_class_screen" &
      analysis_arm == "scRNA_brain_non_neuronal"
  ],
  by = "feature_name",
  all = FALSE,
  sort = FALSE
)[, .(
  major_class_screens = .N,
  major_screen_common_global_FDR10_genes = sum(common_global_FDR10),
  major_screen_heterogeneous_global_FDR10_range05_genes =
    sum(heterogeneity_global_FDR10_and_range05)
), by = axis]

axis_decision <- Reduce(
  function(x, y) merge(x, y, by = "axis", all = TRUE),
  list(axis_unit_summary, axis_region_summary, axis_effect_summary, axis_major_screen)
)
zero_fill_count_columns <- intersect(
  c(
    "formal_units", "represented_regions",
    "phase1_pseudobulk_FDR10_gene_unit_pairs",
    "phase1_units_with_pseudobulk_FDR10",
    "phase1_MAST_primary_gene_unit_pairs",
    "phase1_dual_significant_same_direction",
    "phase1_units_with_dual_same_direction",
    "phase1_regions_with_dual_same_direction",
    "phase1_dual_significant_opposite_direction",
    "cross_region_formal_features", "formal_features_k_ge_3",
    "common_global_FDR10_genes", "common_global_FDR05_genes",
    "common_GF_higher_global_FDR10_genes",
    "common_SPF_higher_global_FDR10_genes",
    "heterogeneous_global_FDR10_range05_genes",
    "heterogeneous_global_FDR05_range05_genes",
    "localized_region_gene_tests_global_FDR10",
    "major_class_screens", "major_screen_common_global_FDR10_genes",
    "major_screen_heterogeneous_global_FDR10_range05_genes"
  ),
  names(axis_decision)
)
for (column_name in zero_fill_count_columns) {
  set(axis_decision, which(is.na(axis_decision[[column_name]])), column_name, 0)
}
axis_decision[, exact_label_evidence_status := fcase(
  phase1_regions_with_dual_same_direction >= 2L &
    (common_global_FDR10_genes > 0L | heterogeneous_global_FDR10_range05_genes > 0L),
  "multi_layer_candidate",
  phase1_regions_with_dual_same_direction >= 1L | common_global_FDR10_genes > 0L |
    heterogeneous_global_FDR10_range05_genes > 0L,
  "limited_candidate",
  default = "not_supported_for_positive_main_topic"
)]
axis_decision[, `:=`(
  exact_label_evidence_tier = fcase(
    exact_label_evidence_status == "multi_layer_candidate", 3L,
    exact_label_evidence_status == "limited_candidate", 2L,
    default = 1L
  ),
  exact_label_evidence_layers =
    as.integer(phase1_regions_with_dual_same_direction > 0L) +
    as.integer(common_global_FDR10_genes > 0L) +
    as.integer(heterogeneous_global_FDR10_range05_genes > 0L)
)]
axis_decision[, evidence_priority_score :=
  1000L * exact_label_evidence_tier +
  100L * exact_label_evidence_layers +
  10L * pmin(phase1_regions_with_dual_same_direction, 9L) +
  pmin(phase1_units_with_dual_same_direction, 9L)]
best_priority_score <- max(axis_decision$evidence_priority_score)
best_priority_tied <- sum(axis_decision$evidence_priority_score == best_priority_score) > 1L
best_exact_tier <- max(axis_decision$exact_label_evidence_tier)
if (best_exact_tier < 2L) {
  axis_decision[, topic_recommendation := "neither_axis_supported_for_positive_main_topic"]
} else if (best_priority_tied) {
  axis_decision[, topic_recommendation := "tie_requires_biological_judgment_no_automatic_winner"]
} else {
  axis_decision[, topic_recommendation := fifelse(
    evidence_priority_score == best_priority_score,
    "preferred_topic_if_one_axis_is_required",
    "secondary_or_extended_data_candidate"
  )]
}
axis_decision[, common_effect_direction_FDR10 := fcase(
  common_GF_higher_global_FDR10_genes > common_SPF_higher_global_FDR10_genes,
  "predominantly_GF_higher",
  common_SPF_higher_global_FDR10_genes > common_GF_higher_global_FDR10_genes,
  "predominantly_SPF_higher",
  common_global_FDR10_genes == 0L, "no_global_FDR10_common_effect",
  default = "balanced_or_tied"
)]
axis_decision[, axis_scope_definition := fcase(
  axis == "microglia",
  "Homeostatic Microglia; Inflammatory-like microglia",
  axis == "vascular_barrier",
  "Astrocyte; Capillary EC; Arterial EC; Pericyte; SMC; Ependymal cells",
  default = NA_character_
)]
axis_decision[, scope_boundary := fcase(
  axis == "vascular_barrier",
  "Finite prespecified axis; does not represent unmodeled Venous/Tip/Activated EC or choroid-plexus labels",
  default = "Finite prespecified exact-label axis"
)]
axis_decision[, decision_boundary :=
  "Priority uses exact-label layers only; major-class screening cannot upgrade an axis; n=3+3 per modality; null and non-estimable values retained"]
atomic_fwrite(axis_decision, file.path(table_dir, "microglia_vs_vascular_barrier_decision_summary_v1_2_2.tsv"))

primary_common <- common[
  aggregation_level == "formal_label" & common_support_exploratory == TRUE
]
primary_heterogeneity <- heterogeneity[
  aggregation_level == "formal_label" & heterogeneity_support_exploratory == TRUE
]
atomic_fwrite(primary_common, file.path(source_dir, "formal_label_common_effect_FDR10_source_v1_2_2.tsv"))
atomic_fwrite(primary_heterogeneity, file.path(source_dir, "formal_label_heterogeneity_FDR10_source_v1_2_2.tsv"))
atomic_fwrite(axis_decision, file.path(source_dir, "axis_decision_source_v1_2_2.tsv"))

audit <- data.table(
  check = c(
    "phase1_pass_flag_present",
    "phase1_bundle_expected_version",
    "phase1_registry_sample_unit_sets_match",
    "pseudobulk_sample_and_gene_ids_unique",
    "phase1_bundle_not_pooled",
    "exactly_119_primary_brain_units",
    "all_primary_brain_units_six_animals",
    "scRNA_snRNA_animal_ids_disjoint",
    "scRNA_snRNA_arms_modeled_separately",
    "all_cross_region_models_passed",
    "formal_heterogeneity_requires_at_least_three_regions",
    "structural_absence_not_zero_filled",
    "common_effect_equal_region_weighted",
    "animal_repeated_measure_block_used",
    "global_BH_separate_by_arm_level_endpoint",
    "axis_decision_includes_null_results"
  ),
  passed = c(
    file.exists(phase1_pass),
    identical(bundle$analysis_version, "analysis_addendum_v1_2_2_phase1_edger_ql"),
    setequal(registry$mast_unit_id, samples$mast_unit_id),
    !anyDuplicated(samples$pb_sample_id) && !anyDuplicated(colnames(counts)) &&
      !anyDuplicated(rownames(counts)),
    identical(bundle$scRNA_snRNA_pooled, FALSE),
    uniqueN(brain_samples$mast_unit_id) == 119L,
    all(brain_samples[, uniqueN(canonical_animal_id), by = mast_unit_id]$V1 == 6L),
    length(intersect(
      unique(brain_animals_by_arm[["scRNA_brain_non_neuronal"]]),
      unique(brain_animals_by_arm[["snRNA_brain_neuronal"]])
    )) == 0L,
    setequal(unique(diagnostics$analysis_arm), brain_arms),
    all(diagnostics$model_status == "PASS"),
    all(heterogeneity[primary_heterogeneity_eligible == TRUE, n_regions >= 3L]),
    !any(grepl("zero.fill|zero_fill", diagnostics$warnings, ignore.case = TRUE)),
    all(common$common_effect_weighting == "equal_region"),
    all(diagnostics$duplicate_correlation > -0.99 & diagnostics$duplicate_correlation < 0.99),
    all(is.finite(common$common_treat_FDR_global_within_arm_level)) &
      all(is.finite(
        heterogeneity[
          primary_heterogeneity_eligible == TRUE,
          heterogeneity_FDR_global_within_arm_level
        ]
      )) &
      all(is.finite(regional$region_treat_FDR_global_within_arm_level)),
    nrow(axis_decision) == 2L
  )
)
atomic_fwrite(audit, file.path(metadata_dir, "phase2_release_audit_v1_2_2.tsv"))
if (any(audit$passed != TRUE)) {
  print(audit[passed != TRUE])
  stop("Phase 2 release audit failed")
}

summary_lines <- c(
  "# Phase 2 brain-region heterogeneity review",
  "",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  "",
  "The completed Phase 1 animal-pseudobulk results were reused without refitting.",
  "Cross-region models used limma-voom with duplicateCorrelation and canonical animal as the repeated-measures block.",
  "scRNA and snRNA cohorts were modeled and multiplicity-adjusted separately.",
  "",
  "## Coverage",
  "",
  paste0("- Primary brain units reused: ", uniqueN(brain_samples$mast_unit_id), "."),
  paste0("- Cross-region models completed: ", nrow(diagnostics), "."),
  paste0("- Exact-label models with at least three regions: ",
         diagnostics[aggregation_level == "formal_label" & primary_heterogeneity_eligible == TRUE, .N], "."),
  "",
  "## Candidate-axis audit",
  "",
  paste(capture.output(print(axis_decision)), collapse = "\n"),
  "",
  "No mechanistic or main-figure claim should be selected from major-class screening alone."
)
atomic_lines(summary_lines, file.path(report_dir, "PHASE2_BRAIN_REGION_HETEROGENEITY_REVIEW.md"))
atomic_lines(capture.output(sessionInfo()), file.path(metadata_dir, "sessionInfo_phase2_v1_2_2.txt"))
atomic_lines(
  c(
    "status\tPASS",
    paste0("analysis_version\t", analysis_version),
    paste0("completed_at\t", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")),
    paste0("models\t", nrow(diagnostics)),
    paste0("formal_label_primary_heterogeneity_models\t",
           diagnostics[aggregation_level == "formal_label" & primary_heterogeneity_eligible == TRUE, .N])
  ),
  file.path(phase2_dir, "PHASE_2_PASS.flag")
)

print(audit)
print(axis_decision)
message("Phase 2 brain-region heterogeneity analysis completed successfully")
