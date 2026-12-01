#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1)

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(SeuratObject)
  library(edgeR)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: phase1_pseudobulk_core_v1_2_2.R <project_root> <addendum_root>")
}

P <- normalizePath(args[[1L]], mustWork = TRUE)
A <- normalizePath(args[[2L]], mustWork = TRUE)
analysis_version <- "analysis_addendum_v1_2_2_phase1_edger_ql"
workers <- suppressWarnings(as.integer(Sys.getenv("V122_EDGER_WORKERS", "8")))
if (is.na(workers) || workers < 1L) stop("V122_EDGER_WORKERS must be a positive integer")
workers <- min(workers, 12L)
setDTthreads(1L)

phase_dir <- file.path(A, "02_animal_pseudobulk")
table_dir <- file.path(phase_dir, "tables")
metadata_dir <- file.path(phase_dir, "metadata")
checkpoint_dir <- file.path(metadata_dir, "checkpoints")
log_dir <- file.path(phase_dir, "logs")
report_dir <- file.path(phase_dir, "reports")
source_dir <- file.path(A, "11_source_data")
admin_dir <- file.path(A, "00_admin")
for (d in c(table_dir, metadata_dir, checkpoint_dir, log_dir, report_dir, source_dir, admin_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

log_file <- file.path(log_dir, "phase1_pseudobulk_core_v1_2_2.log")
sink(log_file, append = TRUE, split = TRUE)
on.exit(sink(), add = TRUE)

atomic_lines <- function(lines, path) {
  tmp <- paste0(path, ".tmp.", Sys.getpid())
  writeLines(lines, tmp, useBytes = TRUE)
  if (!file.rename(tmp, path)) stop("Could not atomically write ", path)
}

set_status <- function(task, percent, latest_output = "") {
  atomic_lines("PHASE 1 - modality-specific animal pseudobulk", file.path(admin_dir, "CURRENT_PHASE.txt"))
  atomic_lines(task, file.path(admin_dir, "NEXT_ACTION.txt"))
  heartbeat <- c(
    paste0("timestamp\t", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")),
    "phase\tPHASE 1",
    paste0("task\t", task),
    paste0("pid\t", Sys.getpid()),
    paste0("latest_completed_step\t", percent, "%"),
    paste0("latest_output\t", latest_output)
  )
  atomic_lines(heartbeat, file.path(admin_dir, "HEARTBEAT.txt"))
  cat(sprintf("[%s] %s (%s%%)\n", format(Sys.time()), task, percent))
}

append_progress <- function(task, status, percent, current_output = "", notes = "") {
  path <- file.path(admin_dir, "PROGRESS.tsv")
  row <- data.table(
    timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    phase = "PHASE_1",
    task = task,
    status = status,
    percent_complete = percent,
    pid = Sys.getpid(),
    elapsed = NA_character_,
    current_output = current_output,
    log_file = log_file,
    warning_count = 0L,
    error_count = 0L,
    notes = notes
  )
  fwrite(row, path, sep = "\t", append = file.exists(path), col.names = !file.exists(path))
}

eligibility_file <- file.path(A, "00_protocol_freeze", "new_analysis_eligibility_registry_v1_2_2.tsv")
metadata_file <- file.path(P, "05_annotation_qc_multireference_v1_2_1", "downstream_inputs", "downstream_cell_metadata_v1_2_1.tsv.gz")
counts_object_file <- file.path(P, "03_derived_data_condition_blinded_v1_2_1", "condition_blinded_counts_v1_2_1.rds")
required_inputs <- c(eligibility_file, metadata_file, counts_object_file)
if (!all(file.exists(required_inputs))) {
  stop("Missing input(s): ", paste(required_inputs[!file.exists(required_inputs)], collapse = "; "))
}

set_status("Reading frozen eligibility and cell metadata", 5, eligibility_file)
append_progress("pseudobulk_core", "RUNNING", 5, eligibility_file, "Reading frozen registries")
eligibility <- fread(eligibility_file)
required_eligibility <- c(
  "analysis_unit_v1_2_1", "mast_unit_id", "analysis_arm",
  "eligible_for_pseudobulk", "tissue_or_region", "assay_modality",
  "celltype_major_v1_2_1", "analysis_label_v1_2_1", "cohort_id",
  "compartment", "total_cells"
)
if (!all(required_eligibility %in% names(eligibility))) {
  stop("Eligibility registry schema is incomplete: ", paste(setdiff(required_eligibility, names(eligibility)), collapse = ", "))
}
eligible_units <- copy(eligibility[eligible_for_pseudobulk == TRUE])
expected_arms <- c("scRNA_brain_non_neuronal", "snRNA_brain_neuronal", "scRNA_peripheral")
if (nrow(eligible_units) != 157L || !setequal(unique(eligible_units$analysis_arm), expected_arms)) {
  stop("Expected exactly 157 eligible units across the three predefined arms")
}
if (anyDuplicated(eligible_units$analysis_unit_v1_2_1) || anyDuplicated(eligible_units$mast_unit_id)) {
  stop("Eligible unit identifiers are not unique")
}
setorder(eligible_units, analysis_arm, tissue_or_region, analysis_label_v1_2_1, mast_unit_id)
eligible_units[, pseudobulk_unit_index := seq_len(.N)]

meta <- fread(metadata_file)
required_meta <- c(
  "barcode", "sample_id", "condition", "canonical_animal_id", "cohort_id",
  "compartment", "tissue_or_region", "assay_modality", "celltype_major_v1_2_1",
  "analysis_label_v1_2_1", "analysis_unit_v1_2_1", "analysis_eligible_v1_2_1"
)
if (!all(required_meta %in% names(meta))) stop("Frozen downstream metadata schema is incomplete")
if (nrow(meta) != 985486L || anyDuplicated(meta$barcode)) stop("Frozen metadata barcode universe changed")
if (!setequal(unique(meta$condition), c("GF", "SPF"))) stop("Unexpected condition levels")

unit_map <- eligible_units[, .(
  analysis_unit_v1_2_1, mast_unit_id, analysis_arm, pseudobulk_unit_index
)]
selected <- merge(
  meta,
  unit_map,
  by = "analysis_unit_v1_2_1",
  all = FALSE,
  sort = FALSE
)
if (!nrow(selected)) stop("No cells matched the pseudobulk eligibility registry")
if (any(selected$analysis_eligible_v1_2_1 != TRUE)) stop("An atlas-only cell entered Phase 1")

observed_signature <- unique(selected[, .(
  analysis_unit_v1_2_1, compartment, tissue_or_region, assay_modality,
  celltype_major_v1_2_1, analysis_label_v1_2_1, cohort_id
)])
expected_signature <- eligible_units[, .(
  analysis_unit_v1_2_1, compartment, tissue_or_region, assay_modality,
  celltype_major_v1_2_1, analysis_label_v1_2_1, cohort_id
)]
setkey(observed_signature, analysis_unit_v1_2_1)
setkey(expected_signature, analysis_unit_v1_2_1)
if (nrow(observed_signature) != nrow(expected_signature) ||
    !identical(observed_signature, expected_signature)) {
  stop("Frozen eligibility registry annotations do not match cell-level metadata")
}

brain_regions <- c("brainstem", "cerebellum", "hippocampus", "hypothalamus",
                   "prefrontal_cortex", "striatum")
peripheral_tissues <- c("ileum", "colon", "cecum", "PBMC", "skull_bone_marrow")
arm_semantics_ok <- eligible_units[
  analysis_arm == "scRNA_brain_non_neuronal",
  all(assay_modality == "scRNA" & tissue_or_region %in% brain_regions &
      !celltype_major_v1_2_1 %in% c("Neuron", "Neural/glial ambiguous"))
] && eligible_units[
  analysis_arm == "snRNA_brain_neuronal",
  all(assay_modality == "snRNA" & tissue_or_region %in% brain_regions &
      celltype_major_v1_2_1 == "Neuron")
] && eligible_units[
  analysis_arm == "scRNA_peripheral",
  all(assay_modality == "scRNA" & tissue_or_region %in% peripheral_tissues)
]
if (!isTRUE(arm_semantics_ok)) stop("A unit violates the preregistered modality-arm semantics")

animal_counts <- selected[, .(
  cell_count = .N,
  library_count = uniqueN(sample_id),
  library_ids = paste(sort(unique(sample_id)), collapse = ";")
), by = .(
  pseudobulk_unit_index, mast_unit_id, analysis_unit_v1_2_1, analysis_arm,
  compartment, tissue_or_region, assay_modality, celltype_major_v1_2_1,
  analysis_label_v1_2_1, cohort_id, canonical_animal_id, condition
)]
unit_coverage <- animal_counts[, .(
  animals = uniqueN(canonical_animal_id),
  GF_animals = uniqueN(canonical_animal_id[condition == "GF"]),
  SPF_animals = uniqueN(canonical_animal_id[condition == "SPF"]),
  min_cells_per_animal = min(cell_count),
  max_cells_per_animal = max(cell_count),
  total_cells = sum(cell_count)
), by = .(pseudobulk_unit_index, mast_unit_id, analysis_unit_v1_2_1, analysis_arm)]
if (!all(unit_coverage$animals == 6L & unit_coverage$GF_animals == 3L &
         unit_coverage$SPF_animals == 3L & unit_coverage$min_cells_per_animal >= 50L)) {
  fwrite(unit_coverage, file.path(metadata_dir, "failed_unit_coverage_v1_2_2.tsv"), sep = "\t")
  stop("Predefined six-animal/minimum-50-cell coverage was not preserved")
}
coverage_vs_registry <- merge(
  unit_coverage[, .(analysis_unit_v1_2_1, observed_total_cells = total_cells)],
  eligible_units[, .(analysis_unit_v1_2_1, registered_total_cells = total_cells)],
  by = "analysis_unit_v1_2_1", all = TRUE
)
if (nrow(coverage_vs_registry) != 157L ||
    any(coverage_vs_registry$observed_total_cells != coverage_vs_registry$registered_total_cells)) {
  stop("Cell totals differ between the frozen registry and current metadata")
}
if (any(animal_counts$library_count != 1L)) stop("A unit-animal aggregate maps to more than one library")
setorder(animal_counts, pseudobulk_unit_index, condition, canonical_animal_id)
animal_counts[, pb_sample_id := paste(mast_unit_id, canonical_animal_id, sep = "__")]
if (anyDuplicated(animal_counts$pb_sample_id) || nrow(animal_counts) != 157L * 6L) {
  stop("Pseudobulk sample registry is not one row per unit and animal")
}
fwrite(animal_counts, file.path(metadata_dir, "pseudobulk_sample_registry_v1_2_2.tsv"), sep = "\t")
fwrite(unit_coverage, file.path(metadata_dir, "pseudobulk_unit_coverage_v1_2_2.tsv"), sep = "\t")

set_status("Loading condition-blinded sparse RNA counts", 15, counts_object_file)
obj <- readRDS(counts_object_file)
if (!inherits(obj, "Seurat") || ncol(obj) != 985486L || nrow(obj) != 31414L) {
  stop("Condition-blinded sparse-count object dimensions changed")
}
rna_layers <- SeuratObject::Layers(obj[["RNA"]])
if (!identical(rna_layers, "counts")) {
  stop("Condition-blinded RNA assay must contain exactly one layer named counts")
}
raw_counts <- SeuratObject::LayerData(obj[["RNA"]], layer = "counts")
raw_counts <- as(raw_counts, "CsparseMatrix")
if (nrow(raw_counts) != 31414L || ncol(raw_counts) != 985486L) stop("Raw count dimensions changed")
if (length(raw_counts@x) && any(raw_counts@x != floor(raw_counts@x))) stop("RNA counts are not integer-valued")
if (length(raw_counts@x) && any(!is.finite(raw_counts@x) | raw_counts@x < 0)) stop("RNA counts contain invalid values")
if (is.null(rownames(raw_counts)) || is.null(colnames(raw_counts)) ||
    anyDuplicated(rownames(raw_counts)) || anyDuplicated(colnames(raw_counts))) {
  stop("Raw count dimnames are absent or duplicated")
}
object_barcodes <- colnames(raw_counts)
selected[, object_cell_index := match(barcode, object_barcodes)]
if (anyNA(selected$object_cell_index) || anyDuplicated(selected$object_cell_index)) {
  stop("Selected frozen barcodes do not map one-to-one to the count object")
}

set_status("Aggregating sparse counts by animal, region, modality and frozen label", 28, phase_dir)
membership_j <- match(
  paste(selected$mast_unit_id, selected$canonical_animal_id, sep = "__"),
  animal_counts$pb_sample_id
)
if (anyNA(membership_j)) stop("Cell-to-pseudobulk membership construction failed")
membership <- sparseMatrix(
  i = selected$object_cell_index,
  j = membership_j,
  x = 1,
  dims = c(ncol(raw_counts), nrow(animal_counts))
)
pseudobulk_counts <- raw_counts %*% membership
pseudobulk_counts <- as(pseudobulk_counts, "CsparseMatrix")
rownames(pseudobulk_counts) <- rownames(raw_counts)
colnames(pseudobulk_counts) <- animal_counts$pb_sample_id
animal_counts[, raw_library_size := as.numeric(Matrix::colSums(pseudobulk_counts))]
if (any(animal_counts$raw_library_size <= 0)) stop("At least one pseudobulk library is empty")
fwrite(animal_counts, file.path(metadata_dir, "pseudobulk_sample_registry_v1_2_2.tsv"), sep = "\t")

bundle_file <- file.path(phase_dir, "animal_pseudobulk_counts_bundle_v1_2_2.rds")
saveRDS(list(
  analysis_version = analysis_version,
  counts = pseudobulk_counts,
  samples = animal_counts,
  registry = eligible_units,
  coverage = unit_coverage,
  aggregation = "sum_raw_RNA_counts_by_canonical_animal_id_x_tissue_or_region_x_assay_modality_x_analysis_label_v1_2_1",
  source_counts = counts_object_file,
  source_metadata = metadata_file,
  scRNA_snRNA_pooled = FALSE
), bundle_file, compress = FALSE)

rm(obj, raw_counts, membership, meta, selected, object_barcodes)
invisible(gc())
append_progress("sparse_pseudobulk_aggregation", "PASS", 35, bundle_file,
                paste0(nrow(animal_counts), " animal-level aggregates; ", nrow(eligible_units), " units"))

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1L]]) else NA_character_
sha256_one <- function(path) {
  if (is.na(path) || !file.exists(path)) return(NA_character_)
  out <- system2("sha256sum", path, stdout = TRUE, stderr = FALSE)
  strsplit(out[[1L]], "[[:space:]]+")[[1L]][[1L]]
}
provenance_key <- paste(
  analysis_version,
  sha256_one(eligibility_file),
  sha256_one(script_path),
  sha256_one(file.path(metadata_dir, "pseudobulk_sample_registry_v1_2_2.tsv")),
  file.info(counts_object_file)$size,
  file.info(metadata_file)$size,
  "filterByExpr_default|TMM|robust_QL|FDR0.10",
  sep = "|"
)

run_unit <- function(unit_index_value) {
  registry_row <- eligible_units[pseudobulk_unit_index == unit_index_value]
  mast_id <- registry_row$mast_unit_id[[1L]]
  checkpoint_path <- file.path(checkpoint_dir, paste0(mast_id, "__edgeR_QL_v1_2_2.rds"))
  if (file.exists(checkpoint_path)) {
    checkpoint <- readRDS(checkpoint_path)
    if (identical(checkpoint$analysis_version, analysis_version) &&
        identical(checkpoint$mast_unit_id, mast_id) &&
        identical(checkpoint$provenance_key, provenance_key) &&
        identical(checkpoint$status, "PASS")) {
      return(checkpoint)
    }
    if (identical(checkpoint$status, "PASS")) {
      stop("Successful checkpoint provenance mismatch: ", checkpoint_path)
    }
    unlink(checkpoint_path)
  }

  output <- tryCatch({
    sample_table <- copy(animal_counts[pseudobulk_unit_index == unit_index_value])
    sample_table[, condition_factor := factor(condition, levels = c("SPF", "GF"))]
    setorder(sample_table, condition_factor, canonical_animal_id)
    if (nrow(sample_table) != 6L || uniqueN(sample_table$canonical_animal_id) != 6L ||
        sum(sample_table$condition == "GF") != 3L || sum(sample_table$condition == "SPF") != 3L) {
      stop("Unit does not retain the fixed 3-GF/3-SPF animal design")
    }
    column_index <- match(sample_table$pb_sample_id, colnames(pseudobulk_counts))
    unit_counts <- as.matrix(pseudobulk_counts[, column_index, drop = FALSE])
    storage.mode(unit_counts) <- "integer"
    design <- model.matrix(~ condition_factor, data = sample_table)
    if (qr(design)$rank != 2L) stop("Condition design is rank deficient")

    y <- DGEList(counts = unit_counts, group = sample_table$condition_factor)
    genes_before <- nrow(y)
    keep <- filterByExpr(y, design = design)
    if (sum(keep) < 100L) stop("Fewer than 100 genes passed the preregistered filterByExpr rule")
    coverage_counts <- unit_counts[keep, , drop = FALSE]
    y <- y[keep, , keep.lib.sizes = FALSE]
    y <- calcNormFactors(y, method = "TMM")
    local_warnings <- character()
    fit_objects <- withCallingHandlers({
      y <- estimateDisp(y, design, robust = TRUE)
      fit <- glmQLFit(y, design, robust = TRUE)
      test <- glmQLFTest(fit, coef = "condition_factorGF")
      list(y = y, fit = fit, test = test)
    }, warning = function(w) {
      local_warnings <<- c(local_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })

    result <- as.data.table(
      topTags(fit_objects$test, n = Inf, sort.by = "none")$table,
      keep.rownames = "gene"
    )
    setnames(result, c("logFC", "logCPM", "F", "PValue", "FDR"),
             c("log2FC_GF_vs_SPF", "logCPM", "QLF", "p_value", "FDR"))
    norm_cpm <- cpm(fit_objects$y, log = FALSE)
    gf_columns <- sample_table$condition == "GF"
    spf_columns <- sample_table$condition == "SPF"
    result[, `:=`(
      standard_error_or_CI_if_available = NA_real_,
      standard_error_status = "not_directly_returned_by_edgeR_QLF",
      mean_expression = rowMeans(norm_cpm),
      sample_coverage_n = rowSums(coverage_counts > 0),
      GF_sample_coverage_n = rowSums(coverage_counts[, gf_columns, drop = FALSE] > 0),
      SPF_sample_coverage_n = rowSums(coverage_counts[, spf_columns, drop = FALSE] > 0)
    )]
    result[, sample_coverage := paste0(sample_coverage_n, "/6")]
    result[, direction := fifelse(log2FC_GF_vs_SPF > 0, "GF_higher",
                                  fifelse(log2FC_GF_vs_SPF < 0, "SPF_higher", "zero"))]
    result[, pseudobulk_FDR_lt_0_10 := FDR < 0.10]
    result[, signed_rank_statistic := sign(log2FC_GF_vs_SPF) * sqrt(pmax(QLF, 0))]
    result[, `:=`(
      pseudobulk_unit_index = unit_index_value,
      mast_unit_id = mast_id,
      analysis_unit_v1_2_1 = registry_row$analysis_unit_v1_2_1[[1L]],
      analysis_arm = registry_row$analysis_arm[[1L]],
      compartment = registry_row$compartment[[1L]],
      tissue_or_region = registry_row$tissue_or_region[[1L]],
      assay_modality = registry_row$assay_modality[[1L]],
      celltype_major_v1_2_1 = registry_row$celltype_major_v1_2_1[[1L]],
      analysis_label_v1_2_1 = registry_row$analysis_label_v1_2_1[[1L]],
      n_animals = 6L,
      n_GF_animals = 3L,
      n_SPF_animals = 3L,
      analysis_version = analysis_version
    )]

    diagnostic <- data.table(
      pseudobulk_unit_index = unit_index_value,
      mast_unit_id = mast_id,
      analysis_arm = registry_row$analysis_arm[[1L]],
      tissue_or_region = registry_row$tissue_or_region[[1L]],
      analysis_label_v1_2_1 = registry_row$analysis_label_v1_2_1[[1L]],
      status = "PASS",
      genes_before_filter = genes_before,
      genes_tested = nrow(result),
      pseudobulk_DE_FDR10 = sum(result$pseudobulk_FDR_lt_0_10),
      GF_higher_FDR10 = sum(result$pseudobulk_FDR_lt_0_10 & result$log2FC_GF_vs_SPF > 0),
      SPF_higher_FDR10 = sum(result$pseudobulk_FDR_lt_0_10 & result$log2FC_GF_vs_SPF < 0),
      warning_count = length(unique(local_warnings)),
      warnings = paste(unique(local_warnings), collapse = " | ")
    )
    list(
      analysis_version = analysis_version,
      provenance_key = provenance_key,
      mast_unit_id = mast_id,
      status = "PASS",
      result = result,
      diagnostic = diagnostic
    )
  }, error = function(e) {
    list(
      analysis_version = analysis_version,
      provenance_key = provenance_key,
      mast_unit_id = mast_id,
      status = "FAIL",
      error = conditionMessage(e),
      diagnostic = data.table(
        pseudobulk_unit_index = unit_index_value,
        mast_unit_id = mast_id,
        analysis_arm = registry_row$analysis_arm[[1L]],
        tissue_or_region = registry_row$tissue_or_region[[1L]],
        analysis_label_v1_2_1 = registry_row$analysis_label_v1_2_1[[1L]],
        status = "FAIL",
        warning_count = NA_integer_,
        warnings = "",
        error = conditionMessage(e)
      )
    )
  })
  saveRDS(output, checkpoint_path, compress = "gzip")
  output
}

set_status(paste0("Running edgeR robust QL for 157 units with ", workers, " workers"), 40, checkpoint_dir)
unit_indices <- eligible_units$pseudobulk_unit_index
if (.Platform$OS.type == "unix" && workers > 1L) {
  results <- parallel::mclapply(unit_indices, run_unit, mc.cores = workers,
                               mc.preschedule = FALSE, mc.set.seed = FALSE)
} else {
  results <- lapply(unit_indices, run_unit)
}

diagnostics <- rbindlist(lapply(results, `[[`, "diagnostic"), use.names = TRUE, fill = TRUE)
setorder(diagnostics, pseudobulk_unit_index)
fwrite(diagnostics, file.path(metadata_dir, "pseudobulk_unit_model_diagnostics_v1_2_2.tsv"), sep = "\t")
if (nrow(diagnostics) != 157L || any(diagnostics$status != "PASS")) {
  failures <- diagnostics[status != "PASS"]
  fwrite(failures, file.path(metadata_dir, "pseudobulk_failed_units_v1_2_2.tsv"), sep = "\t")
  stop(nrow(failures), " pseudobulk unit model(s) failed")
}

all_results <- rbindlist(lapply(results, `[[`, "result"), use.names = TRUE, fill = TRUE)
setcolorder(all_results, c(
  "pseudobulk_unit_index", "mast_unit_id", "analysis_unit_v1_2_1", "analysis_arm",
  "compartment", "tissue_or_region", "assay_modality", "celltype_major_v1_2_1",
  "analysis_label_v1_2_1", "gene", "log2FC_GF_vs_SPF",
  "standard_error_or_CI_if_available", "standard_error_status", "p_value", "FDR",
  "logCPM", "mean_expression", "sample_coverage", "sample_coverage_n",
  "GF_sample_coverage_n", "SPF_sample_coverage_n", "QLF", "signed_rank_statistic",
  "direction", "pseudobulk_FDR_lt_0_10", "n_animals", "n_GF_animals",
  "n_SPF_animals", "analysis_version"
))
all_results[, abs_log2FC_for_sort := abs(log2FC_GF_vs_SPF)]
setorder(all_results, pseudobulk_unit_index, FDR, -abs_log2FC_for_sort, gene)
all_results[, abs_log2FC_for_sort := NULL]
all_results_file <- file.path(table_dir, "pseudobulk_all_gene_results_v1_2_2.tsv.gz")
fwrite(all_results, all_results_file, sep = "\t", compress = "gzip")
fwrite(all_results[pseudobulk_FDR_lt_0_10 == TRUE],
       file.path(table_dir, "pseudobulk_DE_FDR_lt_0_10_v1_2_2.tsv.gz"),
       sep = "\t", compress = "gzip")

for (arm in expected_arms) {
  arm_safe <- gsub("[^A-Za-z0-9_]+", "_", arm)
  fwrite(all_results[analysis_arm == arm],
         file.path(table_dir, paste0("pseudobulk_all_gene_", arm_safe, "_v1_2_2.tsv.gz")),
         sep = "\t", compress = "gzip")
}

unit_summary <- merge(
  eligible_units,
  diagnostics[, .(
    pseudobulk_unit_index, genes_before_filter, genes_tested,
    pseudobulk_DE_FDR10, GF_higher_FDR10, SPF_higher_FDR10,
    model_status = status, model_warnings = warnings
  )],
  by = "pseudobulk_unit_index", all.x = TRUE, sort = FALSE
)
setorder(unit_summary, analysis_arm, tissue_or_region, -pseudobulk_DE_FDR10,
         analysis_label_v1_2_1, mast_unit_id)
unit_summary_file <- file.path(table_dir, "pseudobulk_unit_model_summary_v1_2_2.tsv")
fwrite(unit_summary, unit_summary_file, sep = "\t")

arm_summary <- unit_summary[, .(
  eligible_units = .N,
  tested_gene_unit_pairs = sum(genes_tested),
  pseudobulk_DE_FDR10 = sum(pseudobulk_DE_FDR10),
  units_with_pseudobulk_DE_FDR10 = sum(pseudobulk_DE_FDR10 > 0),
  GF_higher_FDR10 = sum(GF_higher_FDR10),
  SPF_higher_FDR10 = sum(SPF_higher_FDR10),
  total_cells_or_nuclei = sum(total_cells)
), by = analysis_arm]
arm_summary[, arm_order__ := match(analysis_arm, expected_arms)]
setorder(arm_summary, arm_order__)
arm_summary[, arm_order__ := NULL]
fwrite(arm_summary, file.path(table_dir, "pseudobulk_arm_summary_v1_2_2.tsv"), sep = "\t")

checks <- data.table(
  check = c(
    "three_predefined_analysis_arms_only",
    "exactly_157_prespecified_units",
    "one_pseudobulk_per_animal_and_unit",
    "six_animals_per_unit",
    "three_GF_and_three_SPF_per_unit",
    "minimum_50_cells_per_animal_and_unit",
    "all_edgeR_QL_models_completed",
    "all_FDR_values_in_range",
    "all_primary_statistics_finite_and_valid",
    "scRNA_and_snRNA_not_pooled"
  ),
  passed = c(
    setequal(unique(eligible_units$analysis_arm), expected_arms),
    nrow(eligible_units) == 157L,
    nrow(animal_counts) == 157L * 6L & !anyDuplicated(animal_counts$pb_sample_id),
    all(unit_coverage$animals == 6L),
    all(unit_coverage$GF_animals == 3L & unit_coverage$SPF_animals == 3L),
    all(unit_coverage$min_cells_per_animal >= 50L),
    nrow(diagnostics) == 157L & all(diagnostics$status == "PASS"),
    all(is.finite(all_results$FDR) & all_results$FDR >= 0 & all_results$FDR <= 1),
    all(is.finite(all_results$log2FC_GF_vs_SPF) & is.finite(all_results$logCPM) &
        is.finite(all_results$QLF) & is.finite(all_results$p_value) &
        all_results$p_value >= 0 & all_results$p_value <= 1),
    TRUE
  )
)
fwrite(checks, file.path(metadata_dir, "phase1_model_completion_checks_v1_2_2.tsv"), sep = "\t")
if (!all(checks$passed)) stop("Phase 1 model completion checks failed")

writeLines(capture.output(sessionInfo()), file.path(metadata_dir, "sessionInfo_phase1_core_v1_2_2.txt"))
append_progress("pseudobulk_core", "PASS", 72, all_results_file,
                paste0("157/157 models completed; ", nrow(all_results), " tested gene-unit pairs"))
set_status("Core pseudobulk complete; proceeding to MAST comparison and LOAO", 72, all_results_file)
cat("Phase 1 core complete\n")
print(arm_summary)
