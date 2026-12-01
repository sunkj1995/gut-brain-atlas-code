#!/usr/bin/env Rscript

# Animal-aware transcriptome-wide impact analysis for SPF versus GF.
#
# Usage on the analysis server:
#   Rscript run_trade_ti_server_v1.R pilot 1
#   Rscript run_trade_ti_server_v1.R observed 8
#   Rscript run_trade_ti_server_v1.R permutation 8
#   Rscript run_trade_ti_server_v1.R loao 8
#   Rscript run_trade_ti_server_v1.R export 1
#
# The analysis unit is the animal-level pseudobulk sample (3 GF + 3 SPF),
# never an individual cell. TI is unsigned: reversing the contrast changes
# gene-level signs but not transcriptome-wide impact.

options(stringsAsFactors = FALSE, warn = 1)
Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1"
)

args <- commandArgs(trailingOnly = TRUE)
stage <- if (length(args) >= 1L) args[[1L]] else "pilot"
cores <- if (length(args) >= 2L) as.integer(args[[2L]]) else 1L
if (!stage %in% c("pilot", "observed", "permutation", "loao", "export", "all")) {
  stop("stage must be one of: pilot, observed, permutation, loao, export, all")
}
if (!is.finite(cores) || cores < 1L) stop("cores must be a positive integer")

analysis_version <- "TRADE_TI_SPFminusGF_v1_3_20260906"
trade_commit <- "3432d108c43325e9df65276563d65144a26b69ce"
if (length(args) != 5L) stop("Usage: STAGE WORKERS PRIMARY_BUNDLE SECONDARY_BUNDLE OUTPUT_DIR")
primary_path <- normalizePath(args[3], mustWork=TRUE)
secondary_path <- normalizePath(args[4], mustWork=TRUE)
root <- args[5]

dirs <- file.path(root, c(
  "scripts", "logs", "manifests", "Rlib", "results",
  "results/observed", "results/permutation", "results/loao",
  "results/pilot/observed", "results/pilot/permutation", "results/pilot/loao",
  "results/source_data"
))
for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)

completion_marker <- file.path(root, "results", "PIPELINE_COMPLETE.txt")
if (stage != "export" && file.exists(completion_marker)) {
  superseded <- paste0(completion_marker, ".superseded_", format(Sys.time(), "%Y%m%d_%H%M%S"))
  if (!file.rename(completion_marker, superseded)) stop("Could not supersede stale completion marker")
}

.libPaths(c(file.path(root, "Rlib"), .libPaths()))

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(DESeq2)
  library(TRADEtools)
  library(EnsDb.Mmusculus.v79)
  library(ensembldb)
  library(AnnotationFilter)
})

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x

if (as.character(packageVersion("TRADEtools")) != "0.99.0") {
  stop("Unexpected TRADEtools version: ", as.character(packageVersion("TRADEtools")))
}
trade_remote_sha <- packageDescription("TRADEtools")$RemoteSha %||% NA_character_
if (!identical(trade_remote_sha, trade_commit)) {
  stop("Installed TRADEtools RemoteSha does not match the frozen commit")
}

log_file <- file.path(root, "logs", paste0("run_", stage, ".log"))
log_line <- function(...) {
  line <- paste(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), paste(..., collapse = " "))
  cat(line, "\n")
  cat(line, "\n", file = log_file, append = TRUE)
}

atomic_save_rds <- function(object, path, compress = "gzip") {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".tmp.", Sys.getpid())
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(object, tmp, compress = compress)
  if (!file.rename(tmp, path)) stop("Could not atomically promote ", path)
  invisible(path)
}

seed_for <- function(unit_id, offset = 0L) {
  code <- sum(utf8ToInt(unit_id) * seq_along(utf8ToInt(unit_id)))
  as.integer(100000L + code * 100L + offset)
}

capture_conditions <- function(expr) {
  warnings <- character()
  messages <- character()
  value <- withCallingHandlers(
    expr,
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  list(value = value, warnings = unique(warnings), messages = unique(messages))
}

log_line("Loading frozen animal-pseudobulk bundles")
input_bundle_md5 <- unname(tools::md5sum(c(primary_path, secondary_path)))
names(input_bundle_md5) <- c("primary", "secondary")
primary <- readRDS(primary_path)
secondary <- readRDS(secondary_path)

input_bundle_versions <- c(
  primary = as.character(primary$analysis_version),
  secondary = as.character(secondary$analysis_version)
)

stopifnot(inherits(primary$counts, "Matrix"), inherits(secondary$counts, "Matrix"))
stopifnot(identical(rownames(primary$counts), rownames(secondary$counts)))
stopifnot(identical(colnames(primary$counts), as.character(primary$samples$pb_sample_id)))
stopifnot(identical(colnames(secondary$counts), as.character(secondary$samples$pb_sample_id)))

primary_samples <- as.data.table(primary$samples)
secondary_samples <- as.data.table(secondary$samples)
primary_registry <- as.data.table(primary$registry)
secondary_registry <- as.data.table(secondary$registry)
primary_samples[, bundle := "primary"]
secondary_samples[, bundle := "secondary"]
primary_registry[, bundle := "primary"]
secondary_registry[, bundle := "secondary"]

counts <- cbind(primary$counts, secondary$counts)
samples <- rbindlist(list(primary_samples, secondary_samples), use.names = TRUE, fill = TRUE)
registry <- rbindlist(list(primary_registry, secondary_registry), use.names = TRUE, fill = TRUE)
rm(primary, secondary, primary_samples, secondary_samples, primary_registry, secondary_registry)
gc()

stopifnot(!anyDuplicated(registry$mast_unit_id))
stopifnot(!anyDuplicated(samples$pb_sample_id))
stopifnot(identical(colnames(counts), as.character(samples$pb_sample_id)))
stopifnot(nrow(registry) == 184L, nrow(samples) == 1104L, ncol(counts) == 1104L)
stopifnot(setequal(samples$mast_unit_id, registry$mast_unit_id))
stopifnot(all(table(samples$mast_unit_id) == 6L))
stopifnot(all(samples[, uniqueN(canonical_animal_id), by = mast_unit_id]$V1 == 6L))
stopifnot(!anyDuplicated(samples[, .(mast_unit_id, canonical_animal_id)]))
stopifnot(all(samples[, .(n_GF = sum(condition == "GF"), n_SPF = sum(condition == "SPF")),
                      by = mast_unit_id][, n_GF == 3L & n_SPF == 3L]))
stopifnot(all(registry$n_GF_animals == 3L), all(registry$n_SPF_animals == 3L))
stopifnot(!anyDuplicated(rownames(counts)), !anyDuplicated(colnames(counts)))
stopifnot(all(is.finite(counts@x)), all(counts@x >= 0),
          all(abs(counts@x - round(counts@x)) < 1e-8))

log_line("Resolving protein-coding genes from EnsDb.Mmusculus.v79 / Ensembl 79")
gene_annot <- ensembldb::genes(
  EnsDb.Mmusculus.v79::EnsDb.Mmusculus.v79,
  filter = AnnotationFilter::GeneBiotypeFilter("protein_coding"),
  return.type = "DataFrame"
)
protein_symbols <- sort(unique(as.character(gene_annot$gene_name)))
protein_symbols <- protein_symbols[!is.na(protein_symbols) & nzchar(protein_symbols)]
protein_in_counts <- rownames(counts) %in% protein_symbols
all_input_genes <- rownames(counts)
unmatched_gene_universe <- data.table(
  gene = all_input_genes[!protein_in_counts],
  exclusion_reason = "not_matched_to_protein_coding_gene_name_in_EnsDb.Mmusculus.v79"
)
counts <- counts[protein_in_counts, , drop = FALSE]
protein_gene_universe <- data.table(
  gene = rownames(counts),
  annotation = "EnsDb.Mmusculus.v79",
  ensembl_release = 79L,
  genome = "GRCm38",
  gene_biotype = "protein_coding"
)
rm(gene_annot, protein_symbols, protein_in_counts)
gc()
log_line("Retained", nrow(counts), "protein-coding genes across", nrow(registry), "units")

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- if (length(script_arg)) normalizePath(sub("^--file=", "", script_arg[[1L]]), mustWork = TRUE) else NA_character_
script_md5 <- if (is.na(script_path)) NA_character_ else unname(tools::md5sum(script_path))
annotation_dir <- system.file("extdata", package = "EnsDb.Mmusculus.v79")
annotation_files <- list.files(annotation_dir, full.names = TRUE, recursive = TRUE)
annotation_db_file <- annotation_files[grepl("\\.sqlite$|\\.db$", annotation_files, ignore.case = TRUE)][1L]
annotation_db_md5 <- if (length(annotation_db_file) && !is.na(annotation_db_file)) {
  unname(tools::md5sum(annotation_db_file))
} else {
  NA_character_
}
signature_fields <- c(
  analysis_version = analysis_version,
  primary_md5 = input_bundle_md5[["primary"]],
  secondary_md5 = input_bundle_md5[["secondary"]],
  script_md5 = script_md5,
  DESeq2 = as.character(packageVersion("DESeq2")),
  TRADEtools = as.character(packageVersion("TRADEtools")),
  TRADEtools_commit = trade_remote_sha,
  ashr = as.character(packageVersion("ashr")),
  mashr = as.character(packageVersion("mashr")),
  EnsDb = as.character(packageVersion("EnsDb.Mmusculus.v79")),
  annotation_db_md5 = annotation_db_md5,
  contrast = "SPF_minus_GF",
  protein_coding = "EnsDb.Mmusculus.v79_gene_name",
  count_prefilter = "rowSums_raw_counts_ge_10",
  independentFiltering = "FALSE",
  cooksCutoff = "TRUE",
  TRADE_model_significant = "FALSE",
  canonical_partitions = "10",
  LOAO = "6"
)
signature_file <- tempfile("trade_signature_")
writeLines(paste(names(signature_fields), signature_fields, sep = "="), signature_file)
pipeline_signature <- unname(tools::md5sum(signature_file))
unlink(signature_file)

registry_export <- registry[, .(
  mast_unit_id,
  analysis_unit_v1_2_1,
  analysis_arm,
  primary_or_secondary,
  bundle,
  compartment,
  tissue_or_region,
  assay_modality,
  celltype_major_v1_2_1,
  analysis_label_v1_2_1,
  cohort_id,
  total_cells,
  n_animals,
  n_GF_animals,
  n_SPF_animals,
  min_cells_per_animal,
  median_cells_per_animal,
  eligible_for_pseudobulk,
  eligibility_rule
)]
registry_export[, frozen_bundle_included := TRUE]

cache_is_valid <- function(path, kind, expected_unit_id) {
  if (!file.exists(path)) return(FALSE)
  tryCatch({
    x <- readRDS(path)
    expected_schema <- paste0(kind, "_v1")
    base_ok <- identical(x$schema_version, expected_schema) &&
      identical(x$analysis_version, analysis_version) &&
      identical(x$trade_commit, trade_commit) &&
      identical(x$input_bundle_versions, input_bundle_versions) &&
      identical(x$pipeline_signature, pipeline_signature)
    if (!isTRUE(base_ok)) return(FALSE)
    if (kind == "observed") {
      return(isTRUE(nrow(x$summary) == 1L) &&
        identical(x$summary$mast_unit_id[[1L]], expected_unit_id) &&
        identical(x$summary$status[[1L]], "PASS"))
    }
    if (kind == "permutation") {
      return(identical(x$mast_unit_id, expected_unit_id) &&
        isTRUE(nrow(x$table) == 10L) &&
        isTRUE(all(x$table$mast_unit_id == expected_unit_id, na.rm = FALSE)) &&
        isTRUE(all(x$table$status == "PASS", na.rm = FALSE)) &&
        isTRUE(sum(x$table$is_observed_partition, na.rm = FALSE) == 1L) &&
        isTRUE(is.finite(x$exact_p)) && isTRUE(x$exact_p >= 0.1 - 1e-12))
    }
    if (kind == "loao") {
      return(identical(x$mast_unit_id, expected_unit_id) &&
        isTRUE(nrow(x$table) == 6L) &&
        isTRUE(all(x$table$mast_unit_id == expected_unit_id, na.rm = FALSE)) &&
        isTRUE(all(x$table$status == "PASS", na.rm = FALSE)))
    }
    FALSE
  }, error = function(e) FALSE)
}

archive_invalid_cache <- function(path) {
  if (!file.exists(path)) return(invisible(FALSE))
  suffix <- format(Sys.time(), "%Y%m%d_%H%M%S")
  archived <- paste0(path, ".invalid_", suffix, "_pid", Sys.getpid())
  if (!file.rename(path, archived)) stop("Could not archive invalid cache: ", path)
  invisible(TRUE)
}

get_unit_data <- function(unit_id) {
  meta <- copy(samples[mast_unit_id == unit_id])
  if (nrow(meta) != 6L) stop(unit_id, ": expected 6 pseudobulk samples, found ", nrow(meta))
  meta[, condition := factor(condition, levels = c("GF", "SPF"))]
  setorder(meta, condition, canonical_animal_id)
  if (!identical(as.character(meta$condition), c(rep("GF", 3L), rep("SPF", 3L)))) {
    stop(unit_id, ": expected 3 GF followed by 3 SPF after ordering")
  }
  idx <- match(meta$pb_sample_id, colnames(counts))
  if (anyNA(idx)) stop(unit_id, ": sample columns absent from count matrix")
  mat <- as.matrix(counts[, idx, drop = FALSE])
  colnames(mat) <- meta$pb_sample_id
  storage.mode(mat) <- "integer"
  keep <- rowSums(mat) >= 10L
  mat <- mat[keep, , drop = FALSE]
  if (nrow(mat) < 1000L) stop(unit_id, ": fewer than 1,000 genes after count prefilter")
  list(counts = mat, meta = meta, n_genes_before_count_filter = length(keep))
}

fit_deseq_trade <- function(mat, condition, numerator, denominator, seed, n_sample,
                            retain_details = FALSE) {
  if (length(condition) != ncol(mat)) stop("condition length does not match count columns")
  nonzero <- rowSums(mat) > 0L
  mat <- mat[nonzero, , drop = FALSE]
  condition <- factor(condition, levels = c(denominator, numerator))
  coldata <- data.frame(condition = condition, row.names = colnames(mat))
  warnings <- character()
  messages <- character()
  started <- proc.time()[["elapsed"]]

  result <- tryCatch(
    withCallingHandlers({
      dds <- DESeq2::DESeqDataSetFromMatrix(
        countData = mat,
        colData = coldata,
        design = ~ condition
      )
      size_factor_type <- "ratio"
      dds <- tryCatch(
        DESeq2::DESeq(dds, quiet = TRUE),
        error = function(e) {
          if (!grepl("every gene contains at least one zero|geometric means", conditionMessage(e), ignore.case = TRUE)) {
            stop(e)
          }
          size_factor_type <<- "poscounts_fallback"
          DESeq2::DESeq(dds, quiet = TRUE, sfType = "poscounts")
        }
      )
      de_no_cooks_filter <- as.data.frame(DESeq2::results(
        dds,
        contrast = c("condition", numerator, denominator),
        independentFiltering = FALSE,
        cooksCutoff = FALSE,
        alpha = 0.05
      ))
      de <- as.data.frame(DESeq2::results(
        dds,
        contrast = c("condition", numerator, denominator),
        independentFiltering = FALSE,
        cooksCutoff = TRUE,
        alpha = 0.05
      ))
      de$gene <- rownames(de)
      de$pvalue_no_cooks_filter <- de_no_cooks_filter$pvalue
      de$cooks_excluded <- is.finite(de_no_cooks_filter$pvalue) & !is.finite(de$pvalue)
      de$padj_all_tested <- p.adjust(de$pvalue, method = "BH")
      valid_estimate <- is.finite(de$log2FoldChange) & is.finite(de$lfcSE) &
        de$lfcSE > 0 & abs(de$log2FoldChange) <= 10
      de$primary_trade_keep <- valid_estimate & is.finite(de$pvalue)
      de$include_cooks_sensitivity_keep <- valid_estimate & is.finite(de$pvalue_no_cooks_filter)
      de$primary_trade_exclusion_reason <- fifelse(
        !is.finite(de$log2FoldChange) | !is.finite(de$lfcSE), "nonfinite_effect_or_se",
        fifelse(de$lfcSE <= 0, "nonpositive_se",
          fifelse(abs(de$log2FoldChange) > 10, "absolute_lfc_gt_10",
            fifelse(de$cooks_excluded, "cooks_outlier", fifelse(!is.finite(de$pvalue), "nonfinite_pvalue", "included"))))
      )
      de <- de[, c(
        "gene", "baseMean", "log2FoldChange", "lfcSE", "stat",
        "pvalue", "padj_all_tested", "pvalue_no_cooks_filter", "cooks_excluded",
        "primary_trade_keep", "include_cooks_sensitivity_keep",
        "primary_trade_exclusion_reason"
      )]

      trade_keep <- de$primary_trade_keep
      trade_input <- de[trade_keep, c("log2FoldChange", "lfcSE", "pvalue"), drop = FALSE]
      rownames(trade_input) <- de$gene[trade_keep]
      if (nrow(trade_input) < 1000L) stop("fewer than 1,000 finite genes for TRADE")

      set.seed(seed)
      trade <- suppressMessages(TRADEtools::TRADE(
        mode = "univariate",
        results1 = trade_input,
        model_significant = FALSE,
        n_sample = n_sample,
        verbose = FALSE
      ))
      ti <- as.numeric(trade$distribution_summary$transcriptome_wide_impact)
      # A fitted point mass at zero is a valid null-like TRADE result and is
      # especially common under label permutation. Only negative/non-finite
      # variances indicate failure.
      if (!is.finite(ti) || ti < 0) stop("TRADE returned negative/non-finite TI")

      fit_type <- attr(DESeq2::dispersionFunction(dds), "fitType") %||% NA_character_
      ti_include_cooks <- NA_real_
      cooks_sensitivity_status <- "NOT_RUN"
      cooks_sensitivity_error <- ""
      if (retain_details) {
        sensitivity <- tryCatch({
          sensitivity_keep <- de$include_cooks_sensitivity_keep
          sensitivity_input <- de[sensitivity_keep, c("log2FoldChange", "lfcSE", "pvalue_no_cooks_filter"), drop = FALSE]
          names(sensitivity_input)[[3L]] <- "pvalue"
          rownames(sensitivity_input) <- de$gene[sensitivity_keep]
          set.seed(seed + 50000L)
          sensitivity_trade <- suppressMessages(TRADEtools::TRADE(
            mode = "univariate",
            results1 = sensitivity_input,
            model_significant = FALSE,
            n_sample = 500L,
            verbose = FALSE
          ))
          sensitivity_ti <- as.numeric(sensitivity_trade$distribution_summary$transcriptome_wide_impact)
          if (length(sensitivity_ti) != 1L || !is.finite(sensitivity_ti) || sensitivity_ti < 0) {
            stop("Cook's include-all sensitivity returned an invalid TI")
          }
          list(
            status = "PASS",
            error = "",
            ti = sensitivity_ti
          )
        }, error = function(e) list(status = "FAIL", error = conditionMessage(e), ti = NA_real_))
        ti_include_cooks <- sensitivity$ti
        cooks_sensitivity_status <- sensitivity$status
        cooks_sensitivity_error <- sensitivity$error
      }

      summary <- data.table(
        status = "PASS",
        error = "",
        n_genes_count_filtered = nrow(mat),
        n_genes_trade = nrow(trade_input),
        n_genes_nonfinite_or_extreme = nrow(de) - nrow(trade_input),
        n_genes_cooks_excluded = sum(de$cooks_excluded, na.rm = TRUE),
        ti = ti,
        log10_ti = if (ti > 0) log10(ti) else NA_real_,
        ti_include_cooks = ti_include_cooks,
        ti_include_cooks_ratio = if (is.finite(ti_include_cooks) && ti > 0) ti_include_cooks / ti else NA_real_,
        cooks_sensitivity_status = cooks_sensitivity_status,
        cooks_sensitivity_error = cooks_sensitivity_error,
        trade_mean = as.numeric(trade$distribution_summary$mean),
        trade_Me = as.numeric(trade$distribution_summary$Me),
        n_de_fdr_0_05 = sum(de$padj_all_tested < 0.05, na.rm = TRUE),
        n_de_fdr_0_10 = sum(de$padj_all_tested < 0.10, na.rm = TRUE),
        median_abs_lfc = median(abs(de$log2FoldChange[trade_keep]), na.rm = TRUE),
        median_lfc_se = median(de$lfcSE[trade_keep], na.rm = TRUE),
        de_dispersion_fit_type = as.character(fit_type),
        de_size_factor_type = size_factor_type,
        runtime_seconds = proc.time()[["elapsed"]] - started
      )
      details <- NULL
      if (retain_details) {
        details <- list(
          gene_results = as.data.table(de),
          inferred_effect_samples = as.numeric(trade$samples),
          fit_components = data.table(
            component = seq_along(trade$fit$distribution$pi),
            pi = as.numeric(trade$fit$distribution$pi),
            a = as.numeric(trade$fit$distribution$a),
            b = as.numeric(trade$fit$distribution$b)
          )
        )
      }
      list(summary = summary, details = details)
    }, warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }, message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    }),
    error = function(e) {
      list(
        summary = data.table(
          status = "FAIL",
          error = conditionMessage(e),
          n_genes_count_filtered = nrow(mat),
          n_genes_trade = NA_integer_,
          n_genes_nonfinite_or_extreme = NA_integer_,
          n_genes_cooks_excluded = NA_integer_,
          ti = NA_real_, log10_ti = NA_real_, ti_include_cooks = NA_real_,
          ti_include_cooks_ratio = NA_real_, cooks_sensitivity_status = "NOT_RUN",
          cooks_sensitivity_error = "", trade_mean = NA_real_, trade_Me = NA_real_,
          n_de_fdr_0_05 = NA_integer_, n_de_fdr_0_10 = NA_integer_,
          median_abs_lfc = NA_real_, median_lfc_se = NA_real_,
          de_dispersion_fit_type = NA_character_,
          de_size_factor_type = NA_character_,
          runtime_seconds = proc.time()[["elapsed"]] - started
        ),
        details = NULL
      )
    }
  )
  result$warnings <- unique(warnings)
  result$messages <- unique(messages)
  result
}

unit_metadata <- function(unit_id) {
  z <- registry_export[mast_unit_id == unit_id]
  if (nrow(z) != 1L) stop("Registry row missing or duplicated for ", unit_id)
  z
}

process_observed <- function(unit_id, out_dir) {
  path <- file.path(out_dir, paste0(unit_id, ".rds"))
  if (cache_is_valid(path, "observed", unit_id)) return(data.table(mast_unit_id = unit_id, state = "SKIP_VALID"))
  archive_invalid_cache(path)
  dat <- get_unit_data(unit_id)
  fit <- fit_deseq_trade(
    mat = dat$counts,
    condition = as.character(dat$meta$condition),
    numerator = "SPF",
    denominator = "GF",
    seed = seed_for(unit_id, 1L),
    n_sample = 20000L,
    retain_details = TRUE
  )
  fit$summary[, `:=`(
    analysis_version = analysis_version,
    mast_unit_id = unit_id,
    contrast = "SPF_minus_GF",
    n_genes_protein_coding_universe = dat$n_genes_before_count_filter,
    n_samples = nrow(dat$meta),
    n_GF = sum(dat$meta$condition == "GF"),
    n_SPF = sum(dat$meta$condition == "SPF")
  )]
  fit$summary[, `:=`(
    warning_text = paste(fit$warnings, collapse = " | "),
    message_text = paste(fit$messages, collapse = " | ")
  )]
  fit$summary <- merge(unit_metadata(unit_id), fit$summary, by = "mast_unit_id", all = TRUE)
  fit$sample_metadata <- dat$meta
  fit$schema_version <- "observed_v1"
  fit$analysis_version <- analysis_version
  fit$trade_commit <- trade_commit
  fit$input_bundle_versions <- input_bundle_versions
  fit$pipeline_signature <- pipeline_signature
  atomic_save_rds(fit, path)
  data.table(mast_unit_id = unit_id, state = fit$summary$status)
}

canonical_partitions <- function(n = 6L, group_size = 3L) {
  p <- combn(n, group_size, simplify = FALSE)
  p[vapply(p, function(x) 1L %in% x, logical(1L))]
}

process_permutation <- function(unit_id, observed_dir, out_dir) {
  path <- file.path(out_dir, paste0(unit_id, ".rds"))
  if (cache_is_valid(path, "permutation", unit_id)) return(data.table(mast_unit_id = unit_id, state = "SKIP_VALID"))
  archive_invalid_cache(path)
  obs_path <- file.path(observed_dir, paste0(unit_id, ".rds"))
  if (!cache_is_valid(obs_path, "observed", unit_id)) stop("Valid observed result missing for ", unit_id)
  obs <- readRDS(obs_path)
  observed_ti <- obs$summary$ti[[1L]]
  if (!is.finite(observed_ti) || observed_ti < 0) stop("Invalid observed TI for ", unit_id)
  dat <- get_unit_data(unit_id)
  parts <- canonical_partitions(ncol(dat$counts), 3L)
  rows <- vector("list", length(parts))
  actual_GF <- which(as.character(dat$meta$condition) == "GF")
  for (i in seq_along(parts)) {
    A <- parts[[i]]
    pseudo <- ifelse(seq_len(ncol(dat$counts)) %in% A, "A", "B")
    fit <- fit_deseq_trade(
      mat = dat$counts,
      condition = pseudo,
      numerator = "B",
      denominator = "A",
      seed = seed_for(unit_id, 100L + i),
      n_sample = 500L,
      retain_details = FALSE
    )
    rows[[i]] <- cbind(
      data.table(
        mast_unit_id = unit_id,
        partition_id = sprintf("P%02d", i),
        group_A_animals = paste(dat$meta$canonical_animal_id[A], collapse = ";"),
        group_B_animals = paste(dat$meta$canonical_animal_id[-A], collapse = ";"),
        is_observed_partition = identical(sort(A), sort(actual_GF))
      ),
      fit$summary,
      data.table(
        warning_text = paste(fit$warnings, collapse = " | "),
        message_text = paste(fit$messages, collapse = " | ")
      )
    )
  }
  tab <- rbindlist(rows, fill = TRUE)
  valid <- tab$status == "PASS" & is.finite(tab$ti) & tab$ti >= 0
  if (sum(tab$is_observed_partition) != 1L) stop("Expected exactly one observed partition for ", unit_id)
  if (!all(valid)) stop("One or more canonical partitions failed for ", unit_id)
  partition_observed_ti <- tab[is_observed_partition == TRUE, ti][[1L]]
  agreement_tolerance <- max(1e-12, abs(observed_ti) * 1e-8)
  if (abs(partition_observed_ti - observed_ti) > agreement_tolerance) {
    stop("Observed TI does not match the observed canonical partition for ", unit_id)
  }
  tol <- max(1e-12, abs(observed_ti) * 1e-10)
  exact_p <- mean(tab$ti >= observed_ti - tol)
  out <- list(
    schema_version = "permutation_v1",
    analysis_version = analysis_version,
    trade_commit = trade_commit,
    input_bundle_versions = input_bundle_versions,
    pipeline_signature = pipeline_signature,
    mast_unit_id = unit_id,
    observed_ti = observed_ti,
    n_canonical_partitions = length(parts),
    exact_p = exact_p,
    table = tab
  )
  atomic_save_rds(out, path)
  data.table(mast_unit_id = unit_id, state = ifelse(all(valid), "PASS", "PARTIAL"), exact_p = exact_p)
}

process_loao <- function(unit_id, out_dir) {
  path <- file.path(out_dir, paste0(unit_id, ".rds"))
  if (cache_is_valid(path, "loao", unit_id)) return(data.table(mast_unit_id = unit_id, state = "SKIP_VALID"))
  archive_invalid_cache(path)
  dat <- get_unit_data(unit_id)
  rows <- vector("list", ncol(dat$counts))
  for (i in seq_len(ncol(dat$counts))) {
    keep <- setdiff(seq_len(ncol(dat$counts)), i)
    fit <- fit_deseq_trade(
      mat = dat$counts[, keep, drop = FALSE],
      condition = as.character(dat$meta$condition[keep]),
      numerator = "SPF",
      denominator = "GF",
      seed = seed_for(unit_id, 200L + i),
      n_sample = 500L,
      retain_details = FALSE
    )
    rows[[i]] <- cbind(
      data.table(
        mast_unit_id = unit_id,
        leave_out_animal = dat$meta$canonical_animal_id[[i]],
        leave_out_condition = as.character(dat$meta$condition[[i]])
      ),
      fit$summary,
      data.table(
        warning_text = paste(fit$warnings, collapse = " | "),
        message_text = paste(fit$messages, collapse = " | ")
      )
    )
  }
  tab <- rbindlist(rows, fill = TRUE)
  out <- list(
    schema_version = "loao_v1",
    analysis_version = analysis_version,
    trade_commit = trade_commit,
    input_bundle_versions = input_bundle_versions,
    pipeline_signature = pipeline_signature,
    mast_unit_id = unit_id,
    table = tab
  )
  atomic_save_rds(out, path)
  data.table(mast_unit_id = unit_id, state = ifelse(all(tab$status == "PASS"), "PASS", "PARTIAL"))
}

run_units <- function(ids, FUN, cores, ...) {
  ids <- as.character(ids)
  fun_label <- deparse(substitute(FUN))
  log_line("Starting", length(ids), "units with", cores, "worker(s)")
  wrapper <- function(id) {
    tryCatch(
      FUN(id, ...),
      error = function(e) data.table(mast_unit_id = id, state = "FATAL", error = conditionMessage(e))
    )
  }
  ans <- if (cores > 1L && .Platform$OS.type == "unix") {
    parallel::mclapply(ids, wrapper, mc.cores = cores, mc.preschedule = FALSE, mc.set.seed = FALSE)
  } else {
    lapply(ids, wrapper)
  }
  tab <- rbindlist(ans, fill = TRUE)
  status_path <- file.path(root, "logs", paste0("stage_", stage, "_", fun_label, "_status.tsv"))
  fwrite(tab, status_path, sep = "\t", na = "NA")
  log_line("Finished:", paste(capture.output(print(table(tab$state, useNA = "ifany"))), collapse = " "))
  allowed <- tab$state %chin% c("PASS", "SKIP_VALID")
  if (!all(allowed)) {
    stop("Stage ", stage, " / ", fun_label, " failed for ", sum(!allowed),
         " unit(s); see ", status_path)
  }
  tab
}

aggregate_results <- function() {
  if (file.exists(completion_marker)) {
    superseded <- paste0(completion_marker, ".superseded_", format(Sys.time(), "%Y%m%d_%H%M%S"))
    if (!file.rename(completion_marker, superseded)) stop("Could not supersede prior completion marker")
  }
  observed_dir <- file.path(root, "results", "observed")
  permutation_dir <- file.path(root, "results", "permutation")
  loao_dir <- file.path(root, "results", "loao")
  source_dir <- file.path(root, "results", "source_data")
  source_stage <- file.path(root, "results", paste0(".source_data_staging_", Sys.getpid()))
  if (dir.exists(source_stage)) unlink(source_stage, recursive = TRUE, force = TRUE)
  dir.create(source_stage, recursive = TRUE, showWarnings = FALSE)

  obs_files <- file.path(observed_dir, paste0(registry_export$mast_unit_id, ".rds"))
  if (!all(file.exists(obs_files))) stop("Observed results incomplete: ", sum(!file.exists(obs_files)), " missing")
  obs_valid <- mapply(
    function(path, id) cache_is_valid(path, "observed", id),
    obs_files, registry_export$mast_unit_id, USE.NAMES = FALSE
  )
  if (!all(obs_valid)) {
    stop("Observed cache validation failed during export")
  }
  obs <- lapply(obs_files, readRDS)
  ti <- rbindlist(lapply(obs, `[[`, "summary"), fill = TRUE)
  if (nrow(ti) != 184L || uniqueN(ti$mast_unit_id) != 184L ||
      !setequal(ti$mast_unit_id, registry_export$mast_unit_id) || any(ti$status != "PASS")) {
    stop("Expected exactly one PASS observed result for each of 184 units")
  }
  if (sum(ti$compartment == "brain") != 146L) stop("Expected exactly 146 brain units")
  ti[, rank_all := frank(-ti, ties.method = "min")]
  ti[compartment == "brain", rank_brain := frank(-ti, ties.method = "min")]
  ti[, percentile_all := frank(ti, ties.method = "average") / .N]
  ti[compartment == "brain", percentile_brain := frank(ti, ties.method = "average") / .N]

  perm_files <- file.path(permutation_dir, paste0(registry_export$mast_unit_id, ".rds"))
  if (!all(file.exists(perm_files))) stop("Permutation results incomplete: ", sum(!file.exists(perm_files)), " missing")
  perm_valid <- mapply(
    function(path, id) cache_is_valid(path, "permutation", id),
    perm_files, registry_export$mast_unit_id, USE.NAMES = FALSE
  )
  if (!all(perm_valid)) stop("Permutation cache/completeness validation failed")
  perm_obj <- lapply(perm_files, readRDS)
  perm <- rbindlist(lapply(perm_obj, `[[`, "table"), fill = TRUE)
  perm_summary <- rbindlist(lapply(perm_obj, function(x) {
    valid <- x$table$status == "PASS" & is.finite(x$table$ti)
    data.table(
      mast_unit_id = x$mast_unit_id,
      ti_exact_permutation_p = x$exact_p,
      n_permutations_valid = sum(valid),
      permutation_median_ti = median(x$table$ti[valid], na.rm = TRUE),
      permutation_max_ti = max(x$table$ti[valid], na.rm = TRUE)
    )
  }), fill = TRUE)

  loao_files <- file.path(loao_dir, paste0(registry_export$mast_unit_id, ".rds"))
  if (!all(file.exists(loao_files))) stop("LOAO results incomplete: ", sum(!file.exists(loao_files)), " missing")
  loao_valid <- mapply(
    function(path, id) cache_is_valid(path, "loao", id),
    loao_files, registry_export$mast_unit_id, USE.NAMES = FALSE
  )
  if (!all(loao_valid)) stop("LOAO cache/completeness validation failed")
  loao_obj <- lapply(loao_files, readRDS)
  loao <- rbindlist(lapply(loao_obj, `[[`, "table"), fill = TRUE)
  loao_summary <- loao[status == "PASS" & is.finite(ti) & ti >= 0, .(
    n_loao_valid = .N,
    loao_median_ti = median(ti),
    loao_min_ti = min(ti),
    loao_max_ti = max(ti),
    loao_mean_ti = mean(ti),
    loao_delete1_sd_ti = sd(ti),
    loao_delete1_cv_ti = if (mean(ti) > 0) sd(ti) / mean(ti) else NA_real_,
    loao_zero_ti = sum(ti == 0),
    loao_log10_range = if (all(ti > 0)) diff(range(log10(ti))) else NA_real_
  ), by = mast_unit_id]

  ti <- Reduce(function(x, y) merge(x, y, by = "mast_unit_id", all.x = TRUE),
               list(ti, perm_summary, loao_summary))
  if (any(ti$n_permutations_valid != 10L) || any(ti$n_loao_valid != 6L)) {
    stop("Not all units have 10 valid partitions and 6 valid LOAO fits")
  }
  if (any(ti$ti_exact_permutation_p < 0.1 - 1e-12, na.rm = TRUE)) {
    stop("Exact permutation p below the design-imposed minimum of 0.10")
  }
  setorder(ti, rank_all, mast_unit_id)

  # Frozen before viewing TI: these are the six representative neuronal states
  # used in the preceding composition figure.
  focus_neurons <- c("M289", "M184", "M364", "M228", "M061", "M116")
  focus_neuron_check <- ti[mast_unit_id %chin% focus_neurons]
  if (nrow(focus_neuron_check) != 6L || any(focus_neuron_check$assay_modality != "snRNA") ||
      !setequal(focus_neuron_check$mast_unit_id, focus_neurons)) {
    stop("Frozen representative-neuron registry did not resolve to six snRNA units")
  }
  focus_glia <- ti[
    compartment == "brain" & (
      celltype_major_v1_2_1 == "OPC/Oligodendrocyte" |
      (tissue_or_region == "prefrontal_cortex" & analysis_label_v1_2_1 %chin% c("Astrocyte", "Homeostatic Microglia", "OPC"))
    ), mast_unit_id
  ]
  top_brain <- head(ti[compartment == "brain" & status == "PASS"][order(-ti)]$mast_unit_id, 12L)
  focus_ids <- unique(c(focus_neurons, focus_glia, top_brain))
  focus_registry <- ti[, .(
    mast_unit_id,
    prespecified_neuron = mast_unit_id %chin% focus_neurons,
    prespecified_glia = mast_unit_id %chin% focus_glia,
    top12_brain_TI = mast_unit_id %chin% top_brain,
    export_gene_level = mast_unit_id %chin% focus_ids
  )]

  fit_components <- rbindlist(lapply(obs, function(x) {
    cbind(data.table(mast_unit_id = x$summary$mast_unit_id[[1L]]), x$details$fit_components)
  }), fill = TRUE)
  focus_gene_results <- rbindlist(lapply(obs, function(x) {
    id <- x$summary$mast_unit_id[[1L]]
    if (!id %chin% focus_ids) return(NULL)
    cbind(data.table(mast_unit_id = id), x$details$gene_results)
  }), fill = TRUE)
  focus_samples <- rbindlist(lapply(obs, function(x) {
    id <- x$summary$mast_unit_id[[1L]]
    if (!id %chin% focus_ids) return(NULL)
    data.table(mast_unit_id = id, inferred_log2FC = x$details$inferred_effect_samples)
  }), fill = TRUE)

  fwrite(ti, file.path(source_stage, "trade_ti_summary_all184.tsv"), sep = "\t", na = "NA")
  fwrite(ti[compartment == "brain"], file.path(source_stage, "trade_ti_summary_brain146.tsv"), sep = "\t", na = "NA")
  fwrite(perm, file.path(source_stage, "trade_ti_exact_permutations.tsv.gz"), sep = "\t", na = "NA")
  fwrite(loao, file.path(source_stage, "trade_ti_loao.tsv.gz"), sep = "\t", na = "NA")
  fwrite(fit_components, file.path(source_stage, "trade_fit_components_all184.tsv.gz"), sep = "\t", na = "NA")
  fwrite(focus_gene_results, file.path(source_stage, "trade_focus_gene_results.tsv.gz"), sep = "\t", na = "NA")
  fwrite(focus_samples, file.path(source_stage, "trade_focus_inferred_effect_samples.tsv.gz"), sep = "\t", na = "NA")
  fwrite(focus_registry, file.path(source_stage, "trade_focus_registry.tsv"), sep = "\t", na = "NA")
  fwrite(registry_export, file.path(source_stage, "analysis_unit_registry.tsv"), sep = "\t", na = "NA")
  fwrite(protein_gene_universe, file.path(source_stage, "protein_coding_gene_universe.tsv.gz"), sep = "\t", na = "NA")
  fwrite(unmatched_gene_universe, file.path(source_stage, "unmatched_non_protein_coding_or_unmapped_genes.tsv.gz"), sep = "\t", na = "NA")

  params <- data.table(
    parameter = c(
      "analysis_version", "contrast", "biological_unit", "n_GF", "n_SPF",
      "gene_annotation", "gene_biotype", "gene_count_prefilter",
      "DE_method", "DE_design", "DE_independent_filtering", "DE_cooks_cutoff",
      "TRADE_version", "TRADE_git_commit", "TRADE_mode", "TRADE_model_significant",
      "n_canonical_label_partitions", "minimum_exact_permutation_p",
      "LOAO_replicates", "TI_units", "pipeline_signature", "analysis_script_md5",
      "input_primary_md5", "input_secondary_md5", "annotation_db_md5",
      "protein_coding_genes_matched", "input_genes_total", "input_genes_unmatched",
      "permutation_exchangeability"
    ),
    value = c(
      analysis_version, "SPF - GF", "animal pseudobulk", "3", "3",
      "EnsDb.Mmusculus.v79 / Ensembl 79 / GRCm38", "protein_coding", "rowSums(raw counts) >= 10",
      paste0("DESeq2 ", packageVersion("DESeq2")), "~ condition", "FALSE", "TRUE; excluded from primary TRADE, include-all sensitivity saved",
      as.character(packageVersion("TRADEtools")), trade_commit, "univariate", "FALSE (TI unaffected; avoids subset refits)",
      "10 (20 labelings collapsed over complementary swaps)", "0.10",
      "6 leave-one-animal-out fits per unit", "(log2 fold-change)^2",
      pipeline_signature, script_md5, input_bundle_md5[["primary"]], input_bundle_md5[["secondary"]],
      annotation_db_md5, as.character(nrow(protein_gene_universe)),
      as.character(nrow(protein_gene_universe) + nrow(unmatched_gene_universe)),
      as.character(nrow(unmatched_gene_universe)),
      "Unrestricted 3-vs-3 labels; cage/batch/sex block fields absent from pseudobulk metadata, so p is descriptive"
    )
  )
  fwrite(params, file.path(source_stage, "analysis_parameters.tsv"), sep = "\t")

  input_manifest <- data.table(
    role = c("primary_bundle", "secondary_bundle"),
    path = c(primary_path, secondary_path),
    bytes = as.numeric(file.info(c(primary_path, secondary_path))$size),
    md5 = unname(input_bundle_md5)
  )
  fwrite(input_manifest, file.path(root, "manifests", "input_bundle_manifest.tsv"), sep = "\t")
  software_manifest <- data.table(
    component = c("analysis_script", "TRADEtools", "ashr", "mashr", "DESeq2", "EnsDb.Mmusculus.v79", "annotation_database"),
    version_or_commit = c(script_md5, trade_remote_sha, as.character(packageVersion("ashr")),
                          as.character(packageVersion("mashr")), as.character(packageVersion("DESeq2")),
                          as.character(packageVersion("EnsDb.Mmusculus.v79")), annotation_db_md5),
    path_or_source = c(script_path, "https://github.com/ajaynadig/TRADEtools", "CRAN", "CRAN",
                       "Bioconductor", "Bioconductor", annotation_db_file)
  )
  fwrite(software_manifest, file.path(root, "manifests", "software_manifest.tsv"), sep = "\t", na = "NA")
  writeLines(capture.output(sessionInfo()), file.path(root, "manifests", "analysis_sessionInfo.txt"))
  completion_lines <- c(
    paste0("analysis_version=", analysis_version),
    paste0("completed_at=", format(Sys.time(), tz = "Asia/Shanghai", usetz = TRUE)),
    paste0("n_units=", nrow(ti)),
    paste0("n_brain_units=", sum(ti$compartment == "brain")),
    paste0("n_observed_pass=", sum(ti$status == "PASS")),
    paste0("minimum_exact_p=", min(ti$ti_exact_permutation_p, na.rm = TRUE))
  )
  if (dir.exists(source_dir)) {
    archived_source <- paste0(source_dir, ".superseded_", format(Sys.time(), "%Y%m%d_%H%M%S"))
    if (!file.rename(source_dir, archived_source)) stop("Could not archive prior source_data directory")
  }
  if (!file.rename(source_stage, source_dir)) stop("Could not atomically publish source_data directory")
  marker_tmp <- paste0(completion_marker, ".tmp.", Sys.getpid())
  writeLines(completion_lines, marker_tmp)
  if (!file.rename(marker_tmp, completion_marker)) stop("Could not atomically publish completion marker")
  log_line("Exported analysis tables for", nrow(ti), "units")
  invisible(ti)
}

all_ids <- registry_export$mast_unit_id
pilot_id <- "M306"  # PFC snRNA OPC, prespecified before TI estimation.

if (stage == "pilot") {
  obs_dir <- file.path(root, "results", "pilot", "observed")
  perm_dir <- file.path(root, "results", "pilot", "permutation")
  loao_dir <- file.path(root, "results", "pilot", "loao")
  run_units(pilot_id, process_observed, 1L, out_dir = obs_dir)
  run_units(pilot_id, process_permutation, 1L, observed_dir = obs_dir, out_dir = perm_dir)
  run_units(pilot_id, process_loao, 1L, out_dir = loao_dir)
  x <- readRDS(file.path(obs_dir, paste0(pilot_id, ".rds")))
  p <- readRDS(file.path(perm_dir, paste0(pilot_id, ".rds")))
  l <- readRDS(file.path(loao_dir, paste0(pilot_id, ".rds")))
  pilot_summary <- merge(
    x$summary,
    data.table(
      mast_unit_id = pilot_id,
      exact_p = p$exact_p,
      permutation_pass = sum(p$table$status == "PASS"),
      loao_pass = sum(l$table$status == "PASS"),
      loao_min_ti = min(l$table$ti, na.rm = TRUE),
      loao_max_ti = max(l$table$ti, na.rm = TRUE)
    ),
    by = "mast_unit_id",
    all = TRUE
  )
  fwrite(pilot_summary, file.path(root, "results", "pilot", "pilot_summary.tsv"), sep = "\t", na = "NA")
  print(pilot_summary)
}

if (stage %in% c("observed", "all")) {
  run_units(all_ids, process_observed, cores, out_dir = file.path(root, "results", "observed"))
}

if (stage %in% c("permutation", "all")) {
  run_units(
    all_ids, process_permutation, cores,
    observed_dir = file.path(root, "results", "observed"),
    out_dir = file.path(root, "results", "permutation")
  )
}

if (stage %in% c("loao", "all")) {
  run_units(all_ids, process_loao, cores, out_dir = file.path(root, "results", "loao"))
}

if (stage %in% c("export", "all")) aggregate_results()

log_line("Stage", stage, "complete")
