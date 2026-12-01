#!/usr/bin/env Rscript
# Counts rows/columns MUST follow genes.tsv/subcluster_samples.tsv row order.
options(stringsAsFactors = FALSE, warn = 1)

adjust_subcluster_families <- function(all_genes, all_planned_inputs_available) {
  all_genes[, `:=`(q_new_family = NA_real_, q_available_family_exploratory = NA_real_)]
  if (!"q_within_subcluster" %in% names(all_genes)) all_genes[, q_within_subcluster := NA_real_]
  if (all_planned_inputs_available) {
    all_genes[is.finite(p_value), q_new_family := p.adjust(p_value, method = "BH")]
  } else {
    all_genes[is.finite(p_value), q_available_family_exploratory := p.adjust(p_value, method = "BH")]
  }
  all_genes[is.finite(p_value), q_within_subcluster := {
    expected <- p.adjust(p_value, method = "BH")
    if (any(is.finite(q_within_subcluster))) {
      stopifnot(all(is.finite(q_within_subcluster)),
                isTRUE(all.equal(q_within_subcluster, expected, tolerance = 1e-12)))
      q_within_subcluster
    } else expected
  }, by = unit_id]
  all_genes[, `:=`(significant_new_family = q_new_family < 0.10,
                   significant_available_family_exploratory = q_available_family_exploratory < 0.10,
                   significant_within_subcluster = q_within_subcluster < 0.10)]
  invisible(all_genes)
}

load_verified_history <- function(root, counts, genes, samples, units, config, hashes, meta_fields, log_line) {
  amendment_path <- file.path(root, "resume_amendment.json")
  if (!file.exists(amendment_path)) return(list())
  require_cache <- function(ok, detail) {
    if (!isTRUE(ok)) stop("Cache reuse refused: ", detail)
  }
  amendment <- jsonlite::fromJSON(amendment_path, simplifyVector = FALSE)
  history <- file.path(root, amendment$history_root)
  expected_md5 <- unlist(amendment$historical_file_md5)
  historical_paths <- file.path(history, names(expected_md5))
  require_cache(all(file.exists(historical_paths)), "one or more frozen historical files are missing")
  require_cache(all(unname(tools::md5sum(historical_paths)) == unname(expected_md5)),
                "a historical input/result/model file differs from the resume amendment")
  old_hashes <- fread(file.path(history, "logs", "input_md5.tsv"))
  for (role_name in c("config", "planned_registry", "parent_script", "genes")) {
    require_cache(identical(unname(hashes[[role_name]]), old_hashes[old_hashes$role == role_name, md5][[1L]]),
                  paste("current", role_name, "does not match the original fitted inputs"))
  }
  session <- readLines(file.path(history, "logs", "sessionInfo.txt"), warn = FALSE)
  require_cache(identical(session[[1L]], R.version.string), "R version differs from the fitted history")
  session_tokens <- strsplit(paste(session, collapse = " "), "[[:space:]]+")[[1L]]
  for (pkg in c("edgeR", "limma", "Matrix", "statmod", "data.table")) {
    require_cache(paste0(pkg, "_", packageDescription(pkg, fields = "Version")) %in% session_tokens,
                  paste(pkg, "version differs from the fitted history"))
  }
  old_genes <- fread(file.path(history, "inputs", "genes.tsv"), colClasses = "character")
  old_samples <- fread(file.path(history, "inputs", "subcluster_samples.tsv"))
  old_summary <- fread(file.path(history, "tables", "subcluster_model_summary.tsv"), na.strings = "NA")
  old_output <- fread(file.path(history, "tables", "subcluster_DE_all_genes.tsv.gz"), na.strings = "NA")
  cache_ids <- old_summary[status == "PASS", unit_id]
  require_cache(length(cache_ids) == amendment$expected_cached_units && !anyDuplicated(cache_ids),
                "historical PASS-model count differs from the frozen amendment")
  require_cache(all(cache_ids %chin% units$unit_id), "a previously fitted unit is absent from current validated inputs")
  require_cache(identical(old_genes$gene, genes$gene), "full input gene identities/order changed")
  connection <- gzfile(file.path(history, "inputs", "subcluster_counts.mtx.gz"), open = "rt")
  old_counts <- tryCatch(as(readMM(connection), "CsparseMatrix"), finally = close(connection))
  require_cache(identical(dim(old_counts), c(nrow(genes), nrow(old_samples))) &&
                  !anyDuplicated(old_samples$pb_sample_id), "historical matrix/sample alignment invalid")
  dimnames(old_counts) <- list(genes$gene, as.character(old_samples$pb_sample_id))
  output_fields <- c(meta_fields, "gene", "gene_filter_pass", "gene_test_status", "log2FC_GF_vs_SPF",
    "log2FC_SPF_minus_GF", "logCPM", "QLF", "p_value", "mean_CPM_SPF", "mean_CPM_GF",
    "n_animals_nonzero_SPF", "n_animals_nonzero_GF", "q_within_subcluster")
  summary_fields <- c(meta_fields, "status", "stage", "error", "n_samples", "n_SPF", "n_GF",
    "min_cells_per_animal", "n_cells_total", "n_genes_input", "n_genes_retained", "n_tests_finite",
    "warning_count", "warnings", "model_rds")
  sample_fields <- c(meta_fields, "canonical_animal_id", "condition", "n_cells", "pb_sample_id")
  cache <- audit <- list()
  for (id in cache_ids) {
    current_samples <- copy(samples[unit_id == id])
    current_samples[, condition_factor := factor(condition, levels = c("SPF", "GF"))]
    setorder(current_samples, condition_factor, canonical_animal_id)
    prior_samples <- old_samples[match(current_samples$pb_sample_id, pb_sample_id)]
    require_cache(all(vapply(sample_fields, function(field)
      identical(as.character(current_samples[[field]]), as.character(prior_samples[[field]])), logical(1))),
      paste(id, "sample metadata differ"))
    current_columns <- match(current_samples$pb_sample_id, colnames(counts))
    prior_columns <- match(current_samples$pb_sample_id, colnames(old_counts))
    require_cache(!anyNA(current_columns) && !anyNA(prior_columns) &&
      all(counts[, current_columns, drop = FALSE] == old_counts[, prior_columns, drop = FALSE]),
      paste(id, "full raw gene-by-animal counts differ, including filtered-out genes"))
    prior_summary <- old_summary[unit_id == id, ..summary_fields]
    model_relative <- prior_summary$model_rds[[1L]]
    cached <- readRDS(file.path(history, model_relative))
    require_cache(identical(cached$status, "PASS") && identical(cached$unit$unit_id, id) &&
                    identical(cached$config, config) && identical(cached$genes, genes$gene),
                  paste(id, "saved model status, identity, config or gene universe differ"))
    cached_hash_index <- match(names(cached$input_md5), old_hashes$role)
    missing_role <- is.na(cached_hash_index)
    cached_hash_index[missing_role] <- match(names(cached$input_md5)[missing_role], old_hashes$path)
    require_cache(!anyNA(cached_hash_index) &&
                    identical(unname(cached$input_md5), old_hashes$md5[cached_hash_index]),
                  paste(id, "saved model input hashes differ from historical roles/paths"))
    require_cache(all(vapply(sample_fields, function(field)
      identical(as.character(current_samples[[field]]), as.character(cached$samples[[field]])), logical(1))),
      paste(id, "saved model sample metadata/order differ"))
    design <- model.matrix(~condition_factor, data = current_samples)
    require_cache(identical(design, cached$design), paste(id, "condition design differs"))
    raw <- as.matrix(counts[, current_columns, drop = FALSE])
    storage.mode(raw) <- "integer"
    keep <- filterByExpr(DGEList(counts = raw, group = current_samples$condition_factor), design = design)
    require_cache(identical(keep, cached$keep) &&
                    identical(dimnames(cached$y$counts), dimnames(raw[keep, , drop = FALSE])) &&
                    all(cached$y$counts == raw[keep, , drop = FALSE]),
                  paste(id, "gene filtering or saved filtered counts differ"))
    output <- copy(old_output[unit_id == id, ..output_fields])
    require_cache(nrow(output) == nrow(genes) && !anyDuplicated(output$gene) &&
                    setequal(output$gene, genes$gene), paste(id, "historical exported gene rows incomplete"))
    output <- output[match(genes$gene, gene)]
    require_cache(identical(unname(output$gene_filter_pass), unname(keep)), paste(id, "exported filter decisions differ"))
    result <- as.data.table(topTags(cached$test, n = Inf, sort.by = "none")$table, keep.rownames = "gene")
    tested <- output[match(result$gene, gene)]
    require_cache(isTRUE(all.equal(tested$log2FC_GF_vs_SPF, result$logFC, tolerance = 1e-12)) &&
                    isTRUE(all.equal(tested$p_value, result$PValue, tolerance = 1e-12)) &&
                    isTRUE(all.equal(tested$q_within_subcluster, result$FDR, tolerance = 1e-12)) &&
                    all(tested$log2FC_SPF_minus_GF == -tested$log2FC_GF_vs_SPF) &&
                    prior_summary$n_tests_finite == nrow(result) && prior_summary$n_genes_retained == sum(keep),
                  paste(id, "historical exported results differ from the saved fit"))
    destination <- file.path(root, model_relative)
    if (file.exists(destination)) {
      require_cache(identical(unname(tools::md5sum(destination)),
                              unname(tools::md5sum(file.path(history, model_relative)))),
                    paste(id, "current model RDS differs from the historical cache"))
    } else {
      require_cache(file.copy(file.path(history, model_relative), destination, overwrite = FALSE),
                    paste(id, "could not restore its unchanged model RDS"))
    }
    prior_summary[, `:=`(fit_origin = "REUSED_VERIFIED_PARTIAL16", cache_source = amendment$history_root)]
    cache[[id]] <- list(output = output, summary = prior_summary)
    audit[[id]] <- data.table(unit_id = id, status = "PASS_REUSE_VALIDATION", raw_genes_checked = nrow(genes),
      animals_checked = nrow(current_samples), raw_counts_exact = TRUE, metadata_exact = TRUE,
      design_exact = TRUE, filter_exact = TRUE, filtered_counts_exact = TRUE,
      saved_result_matches = TRUE, config_hash_matches = TRUE, runtime_matches = TRUE,
      edgeR_version = as.character(packageVersion("edgeR")), model_rds = model_relative)
  }
  fwrite(rbindlist(audit), file.path(root, "logs", "cache_reuse_validation.tsv"), sep = "\t")
  log_line("CACHE PREFLIGHT PASS:", length(cache), "historical units; complete raw counts, metadata, design, filter, runtime and results verified")
  cache
}

main <- function(root) {
  stopifnot(length(root) == 1L, grepl("^[dD]:[/\\\\]", root), dir.exists(root))
  config_path <- file.path(root, "analysis_config.json")
  stopifnot(file.exists(config_path))
  for (folder in c("tables", "models", "logs")) {
    dir.create(file.path(root, folder), showWarnings = FALSE)
  }
  log_path <- file.path(root, "logs", "fit_subcluster_pb.log")
  log_line <- function(...) {
    line <- paste(format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), paste(..., collapse = " "))
    cat(line, "\n")
    cat(line, "\n", file = log_path, append = TRUE)
  }
  on.exit(writeLines(capture.output(sessionInfo()),
                     file.path(root, "logs", "sessionInfo.txt")), add = TRUE)
  log_line("START; exploratory frozen-subcluster analysis; SPF minus GF display contrast")
  startup_warnings <- character()
  withCallingHandlers({
    for (pkg in c("data.table", "Matrix", "edgeR", "jsonlite")) {
      if (!requireNamespace(pkg, quietly = TRUE)) stop("Required installed package missing: ", pkg)
    }
    suppressPackageStartupMessages({
      library(data.table)
      library(Matrix)
      library(edgeR)
    })
  }, warning = function(w) {
    startup_warnings <<- c(startup_warnings, conditionMessage(w))
    log_line("PACKAGE WARNING:", conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  setDTthreads(1L)
  config <- jsonlite::fromJSON(config_path, simplifyVector = FALSE)
  stopifnot(grepl("SPF reference", config$model, fixed = TRUE),
            grepl("negating GF coefficient", config$model, fixed = TRUE),
            grepl("q<0.10", config$primary_new_family, fixed = TRUE),
            grepl("no additional effect-size cutoff", config$primary_new_family, fixed = TRUE))

  paths <- c(config = config_path,
             availability_amendment = file.path(root, "analysis_availability_amendment.json"),
             planned_registry = file.path(root, "input_audit", "frozen_subcluster_31_inclusion.tsv"),
             counts = file.path(root, "inputs", "subcluster_counts.mtx.gz"),
             genes = file.path(root, "inputs", "genes.tsv"),
             samples = file.path(root, "inputs", "subcluster_samples.tsv"),
             parent_script = file.path(root, "inputs", "original_parent_pseudobulk.R"),
             analysis_script = file.path(root, "scripts", "fit_subcluster_pb.R"))
  if (file.exists(file.path(root, "resume_amendment.json"))) {
    paths <- c(paths, resume_amendment = file.path(root, "resume_amendment.json"))
  }
  if (!all(file.exists(paths))) stop("Missing input(s): ", paste(paths[!file.exists(paths)], collapse = "; "))
  hashes <- tools::md5sum(paths)
  names(hashes) <- names(paths)
  fwrite(data.table(role = names(paths), path = unname(paths), md5 = unname(hashes)),
         file.path(root, "logs", "input_md5.tsv"), sep = "\t")

  genes <- fread(paths[["genes"]], colClasses = "character")
  samples <- fread(paths[["samples"]])
  planned_registry <- fread(paths[["planned_registry"]])
  stopifnot(nrow(planned_registry) == 31L,
            uniqueN(planned_registry$parent_mast_unit_id) == 30L,
            all(planned_registry$included_for_subcluster_DE),
            all(planned_registry$min_profiles_per_animal >= 50L))
  planned_units <- planned_registry[, .(unit_id = frozen_subcluster_v1_2_1,
    parent_mast_unit_id, lineage, tissue_or_region, assay_modality, analysis_label_v1_2_1)]
  stopifnot(!anyDuplicated(planned_units$unit_id))
  required <- c("unit_id", "parent_mast_unit_id", "lineage", "tissue_or_region",
                "assay_modality", "analysis_label_v1_2_1", "canonical_animal_id",
                "condition", "n_cells")
  stopifnot("gene" %in% names(genes), all(required %in% names(samples)),
            !anyNA(genes$gene), all(nzchar(genes$gene)), !anyDuplicated(genes$gene))
  for (field in setdiff(required, "n_cells")) {
    set(samples, j = field, value = as.character(samples[[field]]))
    stopifnot(!anyNA(samples[[field]]), all(nzchar(samples[[field]])))
  }
  stopifnot(nrow(samples) > 0L, uniqueN(samples$unit_id) <= nrow(planned_units),
            nrow(samples) == 6L * uniqueN(samples$unit_id),
            all(samples$unit_id %chin% planned_units$unit_id),
            all(samples$condition %in% c("SPF", "GF")),
            is.numeric(samples$n_cells), all(is.finite(samples$n_cells)),
            all(samples$n_cells == floor(samples$n_cells)), all(samples$n_cells >= 50L),
            !anyDuplicated(samples[, .(unit_id, canonical_animal_id)]))
  if ("matrix_column_index" %in% names(samples)) {
    stopifnot(identical(as.integer(samples$matrix_column_index), seq_len(nrow(samples))))
  }
  samples[, matrix_column_index := seq_len(.N)]
  if (!"pb_sample_id" %in% names(samples)) {
    samples[, pb_sample_id := paste(unit_id, canonical_animal_id, sep = "__")]
  }
  stopifnot(!anyNA(samples$pb_sample_id), !anyDuplicated(samples$pb_sample_id),
            all(nzchar(samples$pb_sample_id)))
  animal_conditions <- unique(samples[, .(canonical_animal_id, condition)])
  stopifnot(!anyDuplicated(animal_conditions$canonical_animal_id))
  meta_fields <- c("unit_id", "parent_mast_unit_id", "lineage", "tissue_or_region",
                   "assay_modality", "analysis_label_v1_2_1")
  units <- unique(samples[, ..meta_fields])
  stopifnot(!anyDuplicated(units$unit_id),
            all(units$lineage %in% c("Oligodendroglia", "Neurons", "Epithelium")),
            all(grepl("^snRNA", units[lineage == "Neurons", assay_modality])),
            all(grepl("^scRNA", units[lineage != "Neurons", assay_modality])))
  expected_metadata <- planned_units[match(units$unit_id, planned_units$unit_id)]
  stopifnot(all(vapply(meta_fields, function(field)
    identical(as.character(units[[field]]), as.character(expected_metadata[[field]])), logical(1))))
  blocked_units <- planned_units[!unit_id %chin% units$unit_id]
  all_planned_inputs_available <- nrow(blocked_units) == 0L
  balance <- samples[, .(n_samples = .N, n_animals = uniqueN(canonical_animal_id),
                         n_SPF = sum(condition == "SPF"), n_GF = sum(condition == "GF")), by = unit_id]
  stopifnot(all(balance$n_samples == 6L), all(balance$n_animals == 6L),
            all(balance$n_SPF == 3L), all(balance$n_GF == 3L))
  connection <- gzfile(paths[["counts"]], open = "rt")
  counts <- tryCatch(as(readMM(connection), "CsparseMatrix"), finally = close(connection))
  stopifnot(identical(dim(counts), c(nrow(genes), nrow(samples))),
            all(is.finite(counts@x)), all(counts@x >= 0),
            all(counts@x == floor(counts@x)), all(counts@x <= .Machine$integer.max),
            all(Matrix::colSums(counts) > 0))
  dimnames(counts) <- list(genes$gene, as.character(samples$pb_sample_id))
  fwrite(samples, file.path(root, "tables", "subcluster_samples_used.tsv"), sep = "\t", na = "NA")
  log_line("INPUT PASS:", nrow(counts), "genes;", ncol(counts), "samples;",
           nrow(units), "/31 available subclusters;", uniqueN(units$parent_mast_unit_id),
           "/30 available parents;", nrow(blocked_units), "BLOCKED_INPUT")
  if ('--check-inputs' %in% commandArgs(trailingOnly=TRUE)) return(0L)
  verified_cache <- load_verified_history(root, counts, genes, samples, units, config, hashes, meta_fields, log_line)

  fit_unit <- function(i) {
    meta <- units[i]
    if (meta$unit_id %in% names(verified_cache)) {
      log_line("REUSED VERIFIED MODEL", meta$unit_id, "without refitting")
      return(verified_cache[[meta$unit_id]])
    }
    sample_table <- copy(samples[unit_id == meta$unit_id])
    sample_table[, condition_factor := factor(condition, levels = c("SPF", "GF"))]
    setorder(sample_table, condition_factor, canonical_animal_id)
    unit_counts <- as.matrix(counts[, sample_table$matrix_column_index, drop = FALSE])
    storage.mode(unit_counts) <- "integer"
    stopifnot(identical(colnames(unit_counts), as.character(sample_table$pb_sample_id)),
              identical(levels(sample_table$condition_factor), c("SPF", "GF")))
    design <- model.matrix(~condition_factor, data = sample_table)
    stopifnot(qr(design)$rank == 2L,
              identical(colnames(design), c("(Intercept)", "condition_factorGF")),
              all(design[, "condition_factorGF"] == as.integer(sample_table$condition == "GF")))
    output <- data.table(gene = genes$gene, gene_filter_pass = NA,
                         gene_test_status = "NOT_REACHED", log2FC_GF_vs_SPF = NA_real_,
                         log2FC_SPF_minus_GF = NA_real_, logCPM = NA_real_, QLF = NA_real_,
                         p_value = NA_real_, mean_CPM_SPF = NA_real_, mean_CPM_GF = NA_real_,
                         n_animals_nonzero_SPF = as.integer(rowSums(unit_counts[, sample_table$condition == "SPF", drop = FALSE] > 0)),
                         n_animals_nonzero_GF = as.integer(rowSums(unit_counts[, sample_table$condition == "GF", drop = FALSE] > 0)))
    for (field in meta_fields) set(output, j = field, value = meta[[field]])
    keep <- rep(NA, nrow(genes))
    y <- fit <- test <- NULL
    warnings <- character()
    stage <- "DGEList"
    status <- "MODEL_FAILED"
    error_message <- NA_character_
    tryCatch(withCallingHandlers({
      y <- DGEList(counts = unit_counts, group = sample_table$condition_factor)
      stage <- "filterByExpr"
      keep <- filterByExpr(y, design = design)
      stopifnot(is.logical(keep), length(keep) == nrow(genes), !anyNA(keep))
      output[, gene_filter_pass := keep]
      output[, gene_test_status := ifelse(keep, "KEPT_NOT_TESTED", "FILTERED_LOW_EXPRESSION")]
      if (sum(keep) < 100L) {
        status <- "FILTER_FAILED"
        stop("Fewer than 100 genes passed filterByExpr: ", sum(keep))
      }
      y <- y[keep, , keep.lib.sizes = FALSE]
      stage <- "TMM"
      y <- calcNormFactors(y, method = "TMM")
      stage <- "estimateDisp"
      y <- estimateDisp(y, design, robust = TRUE)
      stage <- "glmQLFit"
      fit <- glmQLFit(y, design, robust = TRUE)
      stage <- "glmQLFTest"
      test <- glmQLFTest(fit, coef = "condition_factorGF")
      stage <- "validate_result"
      result <- as.data.table(topTags(test, n = Inf, sort.by = "none")$table, keep.rownames = "gene")
      stopifnot(nrow(result) == sum(keep), !anyDuplicated(result$gene),
                setequal(result$gene, genes$gene[keep]),
                all(is.finite(result$logFC)), all(is.finite(result$logCPM)),
                all(is.finite(result$F)), all(result$F >= 0),
                all(is.finite(result$PValue)), all(result$PValue >= 0 & result$PValue <= 1),
                isTRUE(all.equal(result$FDR, p.adjust(result$PValue, method = "BH"), tolerance = 1e-12)))
      norm_cpm <- cpm(y, log = FALSE)
      index <- match(result$gene, output$gene)
      cpm_index <- match(result$gene, rownames(norm_cpm))
      stopifnot(!anyNA(index), !anyNA(cpm_index))
      output[index, `:=`(gene_test_status = "TESTED", log2FC_GF_vs_SPF = result$logFC,
                         log2FC_SPF_minus_GF = -result$logFC, logCPM = result$logCPM,
                         QLF = result$F, p_value = result$PValue,
                         mean_CPM_SPF = rowMeans(norm_cpm[cpm_index, sample_table$condition == "SPF", drop = FALSE]),
                         mean_CPM_GF = rowMeans(norm_cpm[cpm_index, sample_table$condition == "GF", drop = FALSE]))]
      status <- "PASS"
      stage <- "complete"
    }, warning = function(w) {
      warnings <<- c(warnings, paste0(stage, ": ", conditionMessage(w)))
      invokeRestart("muffleWarning")
    }), error = function(e) {
      status <<- if (stage == "filterByExpr") "FILTER_FAILED" else "MODEL_FAILED"
      error_message <<- conditionMessage(e)
    })
    if (status != "PASS") {
      output[, c("log2FC_GF_vs_SPF", "log2FC_SPF_minus_GF", "logCPM", "QLF", "p_value",
                 "mean_CPM_SPF", "mean_CPM_GF") := NA_real_]
      output[gene_test_status == "TESTED", gene_test_status := status]
      output[gene_test_status == "KEPT_NOT_TESTED", gene_test_status := status]
      output[gene_test_status == "NOT_REACHED", gene_test_status := status]
    }
    model_path <- file.path("models", paste0("subcluster_", gsub(":", "_", meta$unit_id), ".rds"))
    saveRDS(list(unit = meta, samples = sample_table, design = design, keep = keep,
                 genes = genes$gene, y = y, fit = fit, test = test, status = status,
                 stage = stage, error = error_message, warnings = unique(warnings),
                 contrast_fitted = "GF-SPF", contrast_displayed = "SPF-GF",
                 config = config, input_md5 = hashes), file.path(root, model_path))
    summary <- copy(meta)
    summary[, `:=`(status = status, stage = stage, error = error_message,
                   n_samples = nrow(sample_table), n_SPF = 3L, n_GF = 3L,
                   min_cells_per_animal = min(sample_table$n_cells),
                   n_cells_total = sum(sample_table$n_cells), n_genes_input = nrow(genes),
                   n_genes_retained = if (all(is.na(keep))) NA_integer_ else sum(keep),
                   n_tests_finite = sum(is.finite(output$p_value)),
                   warning_count = length(warnings), warnings = paste(unique(warnings), collapse = " | "),
                   model_rds = model_path, fit_origin = "FIT_CURRENT_RUN", cache_source = NA_character_)]
    log_line(sprintf("AVAILABLE UNIT %02d/%02d (planned 31)", i, nrow(units)), meta$unit_id, status,
             "retained=", summary$n_genes_retained, "tests=", summary$n_tests_finite,
             "warnings=", length(warnings), if (!is.na(error_message)) error_message else "")
    list(output = output, summary = summary)
  }

  fitted <- lapply(seq_len(nrow(units)), fit_unit)
  all_genes <- rbindlist(lapply(fitted, `[[`, "output"), use.names = TRUE, fill = TRUE)
  summary <- rbindlist(lapply(fitted, `[[`, "summary"), use.names = TRUE, fill = TRUE)
  rm(fitted)
  stopifnot(nrow(summary) == nrow(units), nrow(all_genes) == nrow(units) * nrow(genes),
            !anyDuplicated(all_genes[, .(unit_id, gene)]),
            all(all_genes[is.finite(p_value), gene_filter_pass]),
            all(all_genes[is.finite(p_value), gene_test_status] == "TESTED"),
            all(all_genes[is.finite(p_value), log2FC_SPF_minus_GF + log2FC_GF_vs_SPF] == 0))
  # A partial-input exploratory family cannot stand in for the planned 31-unit family.
  adjust_subcluster_families(all_genes, all_planned_inputs_available)
  all_genes[, direction_SPF_minus_GF := fifelse(is.na(log2FC_SPF_minus_GF), NA_character_,
                     fifelse(log2FC_SPF_minus_GF > 0, "SPF_higher",
                       fifelse(log2FC_SPF_minus_GF < 0, "GF_higher", "zero")))]
  active_q_column <- if (all_planned_inputs_available) "q_new_family" else "q_available_family_exploratory"
  stopifnot(identical(is.finite(all_genes$p_value), is.finite(all_genes[[active_q_column]])),
            identical(is.finite(all_genes$p_value), is.finite(all_genes$q_within_subcluster)),
            all(all_genes[is.finite(p_value), get(active_q_column)] >= 0),
            all(all_genes[is.finite(p_value), get(active_q_column)] <= 1),
            isTRUE(all.equal(all_genes[is.finite(p_value), get(active_q_column)],
                             p.adjust(all_genes[is.finite(p_value), p_value], "BH"), tolerance = 0)))
  if (!all_planned_inputs_available) {
    stopifnot(all(is.na(all_genes$q_new_family)), all(is.na(all_genes$significant_new_family)))
  } else {
    stopifnot(all(is.na(all_genes$q_available_family_exploratory)))
  }
  count_observed_hits <- function(x) if (all(is.na(x))) NA_integer_ else sum(x, na.rm = TRUE)
  hits <- all_genes[, .(n_significant_new_family = count_observed_hits(significant_new_family),
                        n_significant_available_family_exploratory = count_observed_hits(significant_available_family_exploratory),
                        n_significant_within_subcluster = count_observed_hits(significant_within_subcluster)), by = unit_id]
  if (nrow(blocked_units)) {
    blocked_summary <- copy(blocked_units)
    blocked_summary[, `:=`(status = "BLOCKED_INPUT", stage = "input_availability",
      error = "Frozen planned unit has no available validated raw-count input; no model attempted",
      n_samples = 0L, n_SPF = 0L, n_GF = 0L, min_cells_per_animal = NA_real_,
      n_cells_total = NA_real_, n_genes_input = NA_integer_, n_genes_retained = NA_integer_,
      n_tests_finite = NA_integer_, warning_count = NA_integer_, warnings = NA_character_, model_rds = NA_character_)]
    summary <- rbindlist(list(summary, blocked_summary), use.names = TRUE, fill = TRUE)
  }
  summary <- merge(summary, hits, by = "unit_id", all.x = TRUE, sort = FALSE)
  summary <- summary[match(planned_units$unit_id, unit_id)]
  stopifnot(nrow(summary) == 31L, setequal(summary$unit_id, planned_units$unit_id),
            all(summary[status == "BLOCKED_INPUT", n_samples] == 0L),
            all(is.na(summary[status == "BLOCKED_INPUT", n_significant_within_subcluster])))
  finite_tests_available <- sum(is.finite(all_genes$p_value))
  family_state <- if (!all_planned_inputs_available) "PARTIAL_INPUT_PROVISIONAL_ONLY" else
    if (all(summary$status == "PASS")) "COMPLETE_31_UNITS" else "PARTIAL_MODEL_FAILURE"
  summary[, `:=`(planned_units = nrow(planned_units), available_input_units = nrow(units),
                 blocked_input_units = nrow(blocked_units),
                 new_family_tests = if (all_planned_inputs_available) finite_tests_available else NA_integer_,
                 available_family_exploratory_tests = if (!all_planned_inputs_available) finite_tests_available else NA_integer_,
                 family_status = family_state)]
  setcolorder(all_genes, c(meta_fields, setdiff(names(all_genes), meta_fields)))
  fwrite(all_genes, file.path(root, "tables", "subcluster_DE_all_genes.tsv.gz"),
         sep = "\t", na = "NA", compress = "gzip")
  fwrite(all_genes[, c(meta_fields, "gene", "gene_filter_pass", "gene_test_status"), with = FALSE],
         file.path(root, "tables", "subcluster_gene_filter_status.tsv.gz"),
         sep = "\t", na = "NA", compress = "gzip")
  fwrite(summary, file.path(root, "tables", "subcluster_model_summary.tsv"), sep = "\t", na = "NA")
  fwrite(summary[status == "BLOCKED_INPUT"],
         file.path(root, "tables", "subcluster_blocked_input_units.tsv"), sep = "\t", na = "NA")
  fwrite(all_genes[significant_new_family %in% TRUE],
         file.path(root, "tables", "subcluster_DE_significant_newfamily.tsv"), sep = "\t", na = "NA")
  fwrite(all_genes[significant_available_family_exploratory %in% TRUE],
         file.path(root, "tables", "subcluster_DE_significant_available_family_exploratory.tsv"), sep = "\t", na = "NA")
  fwrite(data.table(planned_units = nrow(planned_units), available_input_units = nrow(units),
                    attempted_units = nrow(units), blocked_input_units = nrow(blocked_units),
                    reused_verified_units = sum(summary$fit_origin == "REUSED_VERIFIED_PARTIAL16", na.rm = TRUE),
                    newly_fitted_units = sum(summary$fit_origin == "FIT_CURRENT_RUN", na.rm = TRUE),
                    successful_units = sum(summary$status == "PASS"),
                    filter_failed_units = sum(summary$status == "FILTER_FAILED"),
                    model_failed_units = sum(summary$status == "MODEL_FAILED"),
                    all_planned_inputs_available = all_planned_inputs_available,
                    available_family_provisional = !all_planned_inputs_available,
                    family_status = family_state,
                    planned_input_gene_by_unit_candidates = nrow(planned_units) * nrow(genes),
                    input_gene_by_unit_candidates = nrow(all_genes),
                    retained_gene_by_unit_candidates = sum(all_genes$gene_filter_pass, na.rm = TRUE),
                    finite_tests_available = finite_tests_available,
                    finite_tests_in_new_family = if (all_planned_inputs_available) finite_tests_available else NA_integer_,
                    available_family_exploratory_tests = if (!all_planned_inputs_available) finite_tests_available else NA_integer_,
                    n_significant_new_family = count_observed_hits(all_genes$significant_new_family),
                    n_significant_available_family_exploratory = count_observed_hits(all_genes$significant_available_family_exploratory),
                    filter_unavailable_gene_by_unit_candidates = sum(is.na(all_genes$gene_filter_pass)),
                    primary_threshold = 0.10, secondary_threshold = 0.10,
                    contrast = "SPF-GF", effect_size_cutoff = "none",
                    startup_warnings = paste(unique(startup_warnings), collapse = " | "),
                    scope = if (all_planned_inputs_available)
                      "All frozen31 inputs available; verified cached and newly fitted finite tests enter the full planned31 BH family; historical partial-family q is not used"
                    else "Planned frozen31; run only validated available inputs; unavailable units retain BLOCKED_INPUT and NA results; partial-input BH is provisional only"),
         file.path(root, "tables", "subcluster_testing_family.tsv"), sep = "\t", na = "NA")
  log_line("END; PASS models=", sum(summary$status == "PASS"), "/31; blocked inputs=", nrow(blocked_units),
           "; family status=", family_state, "; finite available tests=", finite_tests_available,
           "; new-family significant=", count_observed_hits(all_genes$significant_new_family),
           "; provisional available-family significant=", count_observed_hits(all_genes$significant_available_family_exploratory))
  if (!all_planned_inputs_available) {
    log_line("PLANNED FAMILY INCOMPLETE: q_new_family is NA throughout; available-family BH is explicitly provisional.")
  }
  if (any(summary$status %in% c("FILTER_FAILED", "MODEL_FAILED"))) {
    log_line("MODEL/FILTER FAILURE: inspect all attempted-unit failure records; no missing result is a zero significant count.")
    return(1L)
  }
  0L
}

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) < 1L) stop("Supply the analysis root as one absolute D: path, preferably its ASCII junction.")
exit_status <- tryCatch(main(arguments[[1]]), error = function(e) {
  text <- paste("FATAL:", conditionMessage(e))
  message(text)
  log_path <- file.path(arguments[[1]], "logs", "fit_subcluster_pb.log")
  if (dir.exists(dirname(log_path))) cat(text, "\n", file = log_path, append = TRUE)
  1L
})
quit(save = "no", status = exit_status)
