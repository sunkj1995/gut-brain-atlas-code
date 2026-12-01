#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1, width = 220, mc.cores = 1L)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
  library(jsonlite)
  library(MAST)
  library(parallel)
})

args_root <- commandArgs(TRUE)
if (length(args_root) != 1L) stop("Supply the prepared analysis project root")
root <- normalizePath(args_root[1], mustWork=TRUE)
release_dir <- file.path(root, "CURRENT_ANALYSIS_READY_ANNOTATION")
source_object <- file.path(release_dir, "atlas_reviewed_lightweight_v1_2_1.rds")
build_dir <- file.path(root, "31_mast_de", "mast_primary_v1_2_1.building")
final_dir <- file.path(root, "31_mast_de", "mast_primary_v1_2_1")
preflight_dir <- file.path(build_dir, "00_preflight")
checkpoint_dir <- file.path(build_dir, "01_unit_checkpoints")
result_dir <- file.path(build_dir, "02_primary_results")
worker_log_dir <- file.path(build_dir, "logs", "workers")
log_dir <- file.path(root, "99_logs", "v1_2_1_downstream")
status_path <- file.path(log_dir, "mast_primary_status_v1_2_1.json")
log_path <- file.path(log_dir, "mast_primary_v1_2_1.log")

if (dir.exists(final_dir)) stop("Published MAST primary directory already exists; refusing to overwrite")
dir.create(preflight_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(worker_log_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

finished <- FALSE
write_status <- function(state, detail = NA_character_) {
  payload <- list(state = state, detail = detail, updated = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"))
  write_json(payload, status_path, auto_unbox = TRUE, pretty = TRUE)
  cat(sprintf("[%s] %s | %s\n", payload$updated, state, detail), file = log_path, append = TRUE)
}
options(error = function() {
  if (!finished) try(write_status("failed", "See mast_primary_v1_2_1.log and unit checkpoints; building directory preserved"), silent = TRUE)
  q(save = "no", status = 1L, runLast = FALSE)
})

analysis_signature <- "mast_v1_2_1_primary_relaxed_seed20260807_cap500_detect5pct_total20_bayesglm_condition_cngenes_logumi_mito_estimable_only_effect_ln_to_log2_FDR005_effect05"
input_dir <- file.path(root, "05_annotation_qc_multireference_v1_2_1", "downstream_inputs")
metadata_path <- file.path(input_dir, "downstream_cell_metadata_v1_2_1.tsv.gz")
unit_registry_path <- file.path(input_dir, "mast_primary_unit_registry_v1_2_1.tsv")
input_validation_path <- file.path(input_dir, "downstream_input_validation_v1_2_1.tsv")
release_validation_path <- file.path(release_dir, "VALIDATION_v1_2_1.tsv")
rules <- data.table(
  rule_id = c(
    "UNIT_SET", "ANIMAL_BALANCE", "PRIMARY_SEED", "CELL_CAP", "GENE_FILTER", "MODEL", "SEX",
    "MODEL_ESTIMABILITY", "EFFECT_SCALE", "MULTIPLE_TESTING", "PRIMARY_DE_CALL", "ROLE", "NOT_RUN"
  ),
  fixed_rule = c(
    "Use all and only frozen v1.2.1 units passing the fixed 3-GF/3-SPF and minimum-50-cells-per-animal eligibility rule.",
    "Within every unit sample the same number of cells without replacement from each of the three GF and three SPF animals; stop if post-sampling counts are unequal.",
    "Use one prespecified primary discovery seed; later multi-seed, LOAO and label permutation analyses are robustness analyses, not independent evidence.",
    "Use min(500, minimum cells among the six animals) cells per animal.",
    "Test genes detected in at least 20 sampled cells overall and in at least 5% of sampled cells in either condition.",
    "MAST hurdle model: condition + standardized cellular gene-detection rate + standardized log1p UMI count + standardized percent mitochondrial reads; SPF is reference and conditionGF is tested by likelihood-ratio test.",
    "Include sex only if a validated sex/gender field exists and is estimable; the frozen v1.2.1 metadata has no validated sex field and omission is recorded.",
    "A screened gene is statistically tested only when MAST returns both a finite hurdle likelihood-ratio P value and a finite combined logFC contrast. Non-estimable genes are excluded from DE calls and retained in a dedicated audit table.",
    "The combined logFC contrast integrates detection and conditional expression and is divided by ln(2). The fitted effect is GF versus SPF.",
    "Benjamini-Hochberg adjustment is calculated within each analysis unit; a global BH value is also reported for audit only.",
    "Primary microbiota-DE gene: absolute MAST GF-versus-SPF effect greater than 0.5 and within-unit adjusted P less than 0.05. The former abs(effect)>1 and FDR<0.01 rule is retained only as a stringent reference flag.",
    "MAST is the high-resolution discovery layer; cell rows are not treated as independent animal-level replication.",
    "No edgeR QL, pathway analysis, multi-seed robustness, LOAO or label permutation is run in this primary stage."
  ),
  threshold = c("v1.2.1 fixed eligibility", "3 GF + 3 SPF; equal n", "20260807 + unit index", "<=500/animal",
                "total detected>=20 and max condition pct>=0.05", "hurdle LRT conditionGF", "conditional inclusion", "finite LRT P and finite condition coefficient",
                "coefficient/ln(2)", "BH within unit", "abs(effect)>0.5 and FDR<0.05", "discovery", "FALSE")
)
fwrite(rules, file.path(preflight_dir, "mast_primary_fixed_rules_v1_2_1.tsv"), sep = "\t", quote = FALSE)
writeLines(analysis_signature, file.path(preflight_dir, "mast_primary_analysis_signature_v1_2_1.txt"))

required <- c(source_object, metadata_path, unit_registry_path, input_validation_path, release_validation_path)
if (!all(file.exists(required))) stop("Frozen v1.2.1 source object or audited MAST inputs are absent")
release_validation <- fread(release_validation_path)
input_validation <- fread(input_validation_path)
if (!all(release_validation$pass) || !all(input_validation$pass)) stop("Upstream v1.2.1 validation failed")
source_before <- file.info(source_object)

write_status("loading_v1_2_1_for_mast", source_object)
obj <- readRDS(source_object)
if (!inherits(obj, "Seurat") || nrow(obj) != 31414L || ncol(obj) != 985486L) stop("Unexpected v1.2.1 source object")
md <- fread(metadata_path)
required_md <- c(
  "barcode", "condition", "canonical_animal_id", "sample_id", "cohort_id", "compartment", "celltype_major_v1_2_1",
  "tissue_or_region", "assay_modality", "analysis_label_v1_2_1", "analysis_unit_v1_2_1",
  "nCount_RNA", "nFeature_RNA", "percent.mito"
)
if (!all(required_md %in% names(md))) stop("Required MAST metadata fields are missing")
if (!setequal(unique(md$condition), c("GF", "SPF"))) stop("Unexpected condition coding")
if (nrow(md) != ncol(obj) || !identical(md$barcode, colnames(obj))) stop("Expression and audited metadata cell universes differ")

unit_registry <- fread(unit_registry_path)[mast_primary_eligible == TRUE]
setorder(unit_registry, mast_unit_id)
if (nrow(unit_registry) < 1L) stop("No MAST primary units passed the frozen eligibility rules")
primary_md <- md[analysis_unit_v1_2_1 %in% unit_registry$analysis_unit_v1_2_1]
unit_animal_base <- primary_md[, .N, by = .(
  analysis_unit_v1_2_1, compartment, celltype_major_v1_2_1, tissue_or_region, assay_modality, analysis_label_v1_2_1,
  cohort_id, canonical_animal_id, condition, sample_id
)]
unit_supplement <- unit_animal_base[, .(
  max_cells_per_animal = max(N),
  GF_cells = sum(N[condition == "GF"]),
  SPF_cells = sum(N[condition == "SPF"])
), by = analysis_unit_v1_2_1]
unit_registry <- unit_supplement[unit_registry, on = "analysis_unit_v1_2_1"]
unit_registry[, sampled_cells_primary := 6L * cells_per_animal_primary]
setcolorder(unit_registry, c("mast_unit_id", "analysis_unit_v1_2_1"))
if (!all(unit_registry$n_animals == 6L & unit_registry$n_GF_animals == 3L & unit_registry$n_SPF_animals == 3L) ||
    any(unit_registry$min_cells_per_animal < 50L) || any(unit_registry$cells_per_animal_primary > 500L)) {
  stop("v1.2.1 primary MAST unit registry failed the fixed 3-versus-3 design")
}
n_primary_units <- nrow(unit_registry)

sex_field <- NA_character_
unit_registry[, sex_covariate_field := ifelse(is.na(sex_field), "absent_or_not_estimable", sex_field)]
fwrite(unit_registry, file.path(preflight_dir, "mast_primary_unit_registry_v1_2_1.tsv"), sep = "\t", quote = FALSE)

unit_animal_counts <- unit_animal_base[, .(analysis_unit_v1_2_1, canonical_animal_id, condition, sample_id, N)]
unit_animal_counts <- unit_registry[, .(mast_unit_id, analysis_unit_v1_2_1, cells_per_animal_primary)][
  unit_animal_counts, on = "analysis_unit_v1_2_1"]
fwrite(unit_animal_counts, file.path(preflight_dir, "mast_primary_unit_animal_counts_v1_2_1.tsv.gz"),
       sep = "\t", quote = FALSE, compress = "gzip")

preflight_validation <- data.table(
  check = c("primary_units", "six_animals_each", "three_GF_each", "three_SPF_each", "minimum_50_cells_each_animal",
            "cell_cap_at_most_500", "sex_field", "source_object_unchanged_before_model"),
  observed = c(nrow(unit_registry), all(unit_registry$n_animals == 6L), all(unit_registry$n_GF_animals == 3L),
               all(unit_registry$n_SPF_animals == 3L), all(unit_registry$min_cells_per_animal >= 50L),
               all(unit_registry$cells_per_animal_primary <= 500L), ifelse(is.na(sex_field), "absent_or_not_estimable", sex_field),
               file.info(source_object)$size == source_before$size && file.info(source_object)$mtime == source_before$mtime),
  expected = c(n_primary_units, TRUE, TRUE, TRUE, TRUE, TRUE, ifelse(is.na(sex_field), "absent_or_not_estimable", sex_field), TRUE)
)
preflight_validation[, pass := as.character(observed) == as.character(expected)]
fwrite(preflight_validation, file.path(preflight_dir, "mast_primary_preflight_validation_v1_2_1.tsv"), sep = "\t", quote = FALSE)
if (!all(preflight_validation$pass)) stop("MAST preflight validation failed")

zscore_safe <- function(x) {
  s <- sd(x, na.rm = TRUE)
  if (!is.finite(s) || s <= 0) return(rep(0, length(x)))
  as.numeric((x - mean(x, na.rm = TRUE)) / s)
}
technical_flag <- function(gene) grepl("^(mt-|Rpl|Rps|Hb[ab])", gene, ignore.case = TRUE)

process_unit <- function(unit_index) {
  u <- unit_registry[unit_index]
  uid <- u$mast_unit_id[[1L]]
  unit_name <- u$analysis_unit_v1_2_1[[1L]]
  checkpoint <- file.path(checkpoint_dir, paste0(uid, "_mast_primary_v1_2_1.rds"))
  worker_log <- file.path(worker_log_dir, paste0(uid, ".log"))
  if (file.exists(checkpoint)) {
    chk <- try(readRDS(checkpoint), silent = TRUE)
    if (!inherits(chk, "try-error") && identical(chk$analysis_signature, analysis_signature) &&
        identical(chk$mast_unit_id, uid) && nrow(chk$results) >= 100L) {
      return(data.table(mast_unit_id = uid, state = "checkpoint_reused", detail = ""))
    }
    superseded <- paste0(checkpoint, ".superseded_", format(Sys.time(), "%Y%m%d%H%M%S"))
    if (!file.rename(checkpoint, superseded)) stop("Could not preserve superseded MAST checkpoint: ", checkpoint)
    cat(sprintf("[%s] preserved superseded checkpoint %s\n", Sys.time(), basename(superseded)),
        file = worker_log, append = TRUE)
  }
  cat(sprintf("[%s] start %s cells=%d target_per_animal=%d\n", Sys.time(), uid, u$total_cells, u$cells_per_animal_primary),
      file = worker_log, append = TRUE)
  tryCatch({
    z <- primary_md[analysis_unit_v1_2_1 == unit_name]
    setorder(z, canonical_animal_id, barcode)
    seed_value <- 20260807L + unit_index * 100L
    set.seed(seed_value)
    target <- u$cells_per_animal_primary[[1L]]
    sampled <- z[, .SD[sample.int(.N, target, replace = FALSE)], by = canonical_animal_id]
    balance <- sampled[, .N, by = .(canonical_animal_id, condition)]
    if (nrow(balance) != 6L || !all(balance$N == target) ||
        uniqueN(balance$canonical_animal_id[balance$condition == "GF"]) != 3L ||
        uniqueN(balance$canonical_animal_id[balance$condition == "SPF"]) != 3L) stop("Forced post-sampling balance check failed")
    sampled_cells <- sort(sampled$barcode)

    counts <- LayerData(obj[["RNA"]], layer = "counts", cells = sampled_cells)
    sampled <- sampled[match(colnames(counts), barcode)]
    if (anyNA(sampled$barcode) || !identical(sampled$barcode, colnames(counts))) stop("Expression and metadata order mismatch")
    gf <- sampled$condition == "GF"
    detected <- counts > 0
    pct_GF <- Matrix::rowMeans(detected[, gf, drop = FALSE])
    pct_SPF <- Matrix::rowMeans(detected[, !gf, drop = FALSE])
    n_detected_total <- Matrix::rowSums(detected)
    keep <- n_detected_total >= 20L & pmax(pct_GF, pct_SPF) >= 0.05
    genes <- rownames(counts)[keep]
    if (length(genes) < 100L) stop("Fewer than 100 genes passed the fixed expression filter")
    counts <- counts[genes, , drop = FALSE]
    expr_sparse <- counts %*% Diagonal(x = 10000 / pmax(sampled$nCount_RNA, 1))
    # Matrix multiplication takes column names from the right-hand operand.
    # Diagonal() has no dimnames, so restore the audited count-matrix order
    # explicitly before constructing the MAST SingleCellAssay.
    dimnames(expr_sparse) <- dimnames(counts)
    expr_sparse@x <- log1p(expr_sparse@x)
    if (!identical(colnames(expr_sparse), sampled$barcode) || !identical(rownames(expr_sparse), genes)) stop("Normalized expression order mismatch")
    avg_GF_log2 <- Matrix::rowMeans(expr_sparse[, gf, drop = FALSE]) / log(2)
    avg_SPF_log2 <- Matrix::rowMeans(expr_sparse[, !gf, drop = FALSE]) / log(2)
    expr <- as.matrix(expr_sparse)
    rm(expr_sparse, detected)

    cdata <- data.frame(
      condition = factor(sampled$condition, levels = c("SPF", "GF")),
      cngeneson_z = zscore_safe(sampled$nFeature_RNA),
      log_umi_z = zscore_safe(log1p(sampled$nCount_RNA)),
      percent_mito_z = zscore_safe(sampled$percent.mito),
      row.names = sampled$barcode,
      check.names = FALSE
    )
    formula_used <- ~ condition + cngeneson_z + log_umi_z + percent_mito_z
    sex_included <- FALSE
    if (!is.na(sex_field)) {
      sx <- factor(sampled[[sex_field]])
      cdata$sex_covariate <- sx
      candidate_formula <- ~ condition + cngeneson_z + log_umi_z + percent_mito_z + sex_covariate
      mm <- model.matrix(candidate_formula, data = cdata)
      if (qr(mm)$rank == ncol(mm)) {
        formula_used <- candidate_formula
        sex_included <- TRUE
      }
    }
    fdata <- data.frame(primerid = genes, row.names = genes, check.names = FALSE)
    sca <- FromMatrix(exprsArray = expr, cData = cdata, fData = fdata, check_sanity = TRUE)
    captured_warnings <- character()
    fit <- withCallingHandlers(
      zlm(formula_used, sca = sca, method = "bayesglm", silent = TRUE, ebayes = FALSE,
          parallel = FALSE, force = TRUE),
      warning = function(w) {
        captured_warnings <<- unique(c(captured_warnings, conditionMessage(w)))
        invokeRestart("muffleWarning")
      }
    )
    sm <- summary(fit, doLRT = "conditionGF")$datatable
    sm <- as.data.table(sm)
    p_col <- grep("Pr\\(>Chisq\\)", names(sm), value = TRUE)
    if (length(p_col) != 1L) stop("MAST hurdle summary lacks the expected likelihood-ratio P-value")
    hurdle <- sm[contrast == "conditionGF" & component == "H", .(primerid, p_value = get(p_col))]
    continuous <- sm[contrast == "conditionGF" & component == "logFC", .(primerid, coef, ci.lo, ci.hi)]
    if (anyDuplicated(hurdle$primerid) || anyDuplicated(continuous$primerid)) stop("Duplicated genes in MAST coefficient table")
    result_all <- merge(data.table(primerid = genes), hurdle, by = "primerid", all.x = TRUE)
    result_all <- merge(result_all, continuous, by = "primerid", all.x = TRUE)
    result_all[, model_estimable := is.finite(p_value) & is.finite(coef)]
    nonestimable <- result_all[model_estimable == FALSE, .(
      gene = primerid,
      exclusion_reason = fcase(
        !is.finite(p_value) & !is.finite(coef), "nonfinite_or_absent_hurdle_p_and_continuous_coefficient",
        !is.finite(p_value), "nonfinite_or_absent_hurdle_p",
        !is.finite(coef), "nonfinite_or_absent_continuous_coefficient",
        default = "unknown_nonestimable_reason"
      )
    )]
    result <- result_all[model_estimable == TRUE]
    result[, model_estimable := NULL]
    if (nrow(result) < 100L || anyNA(result$p_value) || anyNA(result$coef)) stop("Fewer than 100 estimable MAST genes or incomplete estimable table")
    stats <- data.table(
      primerid = genes, pct_expressing_GF = pct_GF[genes], pct_expressing_SPF = pct_SPF[genes],
      n_detected_total = n_detected_total[genes], avg_log2_normalized_GF = avg_GF_log2[genes],
      avg_log2_normalized_SPF = avg_SPF_log2[genes]
    )
    result <- stats[result, on = "primerid"]
    result[, `:=`(
      mast_effect_log2_GF_vs_SPF = coef / log(2),
      mast_effect_log2_ci_low = ci.lo / log(2),
      mast_effect_log2_ci_high = ci.hi / log(2),
      p_adj_BH_within_unit = p.adjust(p_value, method = "BH")
    )]
    result[, `:=`(
      primary_microbiota_DE = abs(mast_effect_log2_GF_vs_SPF) > 0.5 & p_adj_BH_within_unit < 0.05,
      stringent_reference_call = abs(mast_effect_log2_GF_vs_SPF) > 1 & p_adj_BH_within_unit < 0.01,
      direction = fifelse(mast_effect_log2_GF_vs_SPF > 0, "GF_up", "SPF_up"),
      technical_gene_flag = technical_flag(primerid),
      abs_mast_effect_log2 = abs(coef / log(2)),
      mast_unit_id = uid,
      analysis_unit_v1_2_1 = unit_name,
      compartment = u$compartment,
      celltype_major_v1_2_1 = u$celltype_major_v1_2_1,
      tissue_or_region = u$tissue_or_region,
      assay_modality = u$assay_modality,
      analysis_label_v1_2_1 = u$analysis_label_v1_2_1
    )]
    setnames(result, "primerid", "gene")
    setcolorder(result, c("mast_unit_id", "analysis_unit_v1_2_1", "compartment", "celltype_major_v1_2_1", "tissue_or_region",
                         "assay_modality", "analysis_label_v1_2_1", "gene"))
    setorder(result, p_adj_BH_within_unit, -abs_mast_effect_log2)

    audit <- data.table(
      mast_unit_id = uid, analysis_unit_v1_2_1 = unit_name, seed = seed_value,
      cells_per_animal = target, sampled_cells = nrow(sampled), GF_cells = sum(gf), SPF_cells = sum(!gf),
      animals = uniqueN(sampled$canonical_animal_id), genes_screened = length(genes), genes_tested = nrow(result),
      genes_model_estimable = nrow(result), genes_nonestimable = nrow(nonestimable),
      primary_DE_genes = sum(result$primary_microbiota_DE), GF_up_genes = sum(result$primary_microbiota_DE & result$direction == "GF_up"),
      SPF_up_genes = sum(result$primary_microbiota_DE & result$direction == "SPF_up"),
      stringent_reference_genes = sum(result$stringent_reference_call),
      sex_field = ifelse(is.na(sex_field), "absent_or_not_estimable", sex_field), sex_included = sex_included,
      formula = paste(deparse(formula_used), collapse = " "), warnings = paste(captured_warnings, collapse = " | ")
    )
    sampled_registry <- sampled[, .(barcode, canonical_animal_id, condition, sample_id)]
    payload <- list(
      analysis_signature = analysis_signature, mast_unit_id = uid, analysis_unit_v1_2_1 = unit_name,
      results = result, nonestimable_genes = nonestimable, audit = audit,
      post_sampling_balance = balance, sampled_cells = sampled_registry
    )
    tmp <- paste0(checkpoint, ".tmp.", Sys.getpid())
    saveRDS(payload, tmp, compress = "gzip")
    if (!file.rename(tmp, checkpoint)) stop("Could not finalize unit checkpoint")
    cat(sprintf("[%s] complete %s screened=%d estimable=%d nonestimable=%d DE=%d warnings=%d\n",
                Sys.time(), uid, length(genes), nrow(result), nrow(nonestimable),
                sum(result$primary_microbiota_DE), length(captured_warnings)), file = worker_log, append = TRUE)
    data.table(mast_unit_id = uid, state = "complete", detail = "")
  }, error = function(e) {
    cat(sprintf("[%s] failed %s %s\n", Sys.time(), uid, conditionMessage(e)), file = worker_log, append = TRUE)
    data.table(mast_unit_id = uid, state = "failed", detail = conditionMessage(e))
  })
}

trial_limit <- suppressWarnings(as.integer(Sys.getenv("MAST_TRIAL_UNIT_LIMIT", "0")))
trial_unit_id <- trimws(Sys.getenv("MAST_TRIAL_UNIT_ID", ""))
trial_mode <- nzchar(trial_unit_id) || (is.finite(trial_limit) && trial_limit > 0L)
if (trial_mode) {
  if (nzchar(trial_unit_id)) {
    trial_indices <- which(unit_registry$mast_unit_id == trial_unit_id)
    if (length(trial_indices) != 1L) stop("Requested MAST_TRIAL_UNIT_ID is not present in the unit registry")
  } else {
    median_cells <- median(unit_registry$total_cells)
    trial_indices <- order(abs(unit_registry$total_cells - median_cells))[seq_len(min(trial_limit, nrow(unit_registry)))]
  }
  write_status("running_mast_trial", sprintf("units=%d cap=500", length(trial_indices)))
  run_status <- rbindlist(lapply(trial_indices, process_unit))
  fwrite(run_status, file.path(preflight_dir, "mast_primary_trial_status_v1_2_1.tsv"), sep = "\t", quote = FALSE)
  if (any(run_status$state == "failed")) stop("MAST trial failed")
  finished <- TRUE
  write_status("trial_complete", sprintf("units=%d checkpoints=%d; full results not published", length(trial_indices),
                                           length(list.files(checkpoint_dir, pattern = "_mast_primary_v1_2_1.rds$"))))
  quit(save = "no", status = 0L)
}

cores <- min(48L, nrow(unit_registry))
write_status("running_mast_primary", sprintf("units=%d outer_cores=%d cap_per_animal=500", nrow(unit_registry), cores))
run_status <- rbindlist(mclapply(seq_len(nrow(unit_registry)), process_unit, mc.cores = cores, mc.preschedule = FALSE))
fwrite(run_status, file.path(result_dir, "mast_primary_unit_run_status_v1_2_1.tsv"), sep = "\t", quote = FALSE)
if (any(run_status$state == "failed")) stop(sprintf("%d MAST units failed; inspect worker logs", sum(run_status$state == "failed")))

checkpoint_paths <- file.path(checkpoint_dir, paste0(unit_registry$mast_unit_id, "_mast_primary_v1_2_1.rds"))
if (!all(file.exists(checkpoint_paths))) stop("One or more MAST unit checkpoints are absent")
write_status("assembling_mast_primary_results", sprintf("checkpoints=%d", length(checkpoint_paths)))
payloads <- lapply(checkpoint_paths, readRDS)
if (!all(vapply(payloads, function(x) identical(x$analysis_signature, analysis_signature), logical(1)))) stop("Checkpoint signature mismatch")
all_results <- rbindlist(lapply(payloads, `[[`, "results"), use.names = TRUE)
unit_audit <- rbindlist(lapply(payloads, `[[`, "audit"), use.names = TRUE)
nonestimable_audit <- rbindlist(lapply(payloads, function(x) {
  z <- copy(x$nonestimable_genes)
  if (nrow(z)) z[, mast_unit_id := x$mast_unit_id]
  z
}), use.names = TRUE, fill = TRUE)
balance_audit <- rbindlist(lapply(payloads, function(x) {
  z <- copy(x$post_sampling_balance); z[, mast_unit_id := x$mast_unit_id]; z
}), use.names = TRUE)
sampled_registry <- rbindlist(lapply(payloads, function(x) {
  z <- copy(x$sampled_cells); z[, mast_unit_id := x$mast_unit_id]; z
}), use.names = TRUE)
all_results[, p_adj_BH_global := p.adjust(p_value, method = "BH")]
setcolorder(all_results, c("mast_unit_id", "analysis_unit_v1_2_1", "compartment", "celltype_major_v1_2_1", "tissue_or_region",
                           "assay_modality", "analysis_label_v1_2_1", "gene", "mast_effect_log2_GF_vs_SPF",
                           "p_value", "p_adj_BH_within_unit", "p_adj_BH_global", "primary_microbiota_DE", "direction"))
setorder(all_results, mast_unit_id, p_adj_BH_within_unit, -abs_mast_effect_log2)
significant <- all_results[primary_microbiota_DE == TRUE]

summary_by_unit <- all_results[, .(
  genes_tested = .N,
  primary_DE_genes = sum(primary_microbiota_DE),
  stringent_reference_genes = sum(stringent_reference_call),
  GF_up_genes = sum(primary_microbiota_DE & direction == "GF_up"),
  SPF_up_genes = sum(primary_microbiota_DE & direction == "SPF_up"),
  technical_primary_DE_genes = sum(primary_microbiota_DE & technical_gene_flag)
), by = .(mast_unit_id, analysis_unit_v1_2_1, compartment, celltype_major_v1_2_1, tissue_or_region, assay_modality, analysis_label_v1_2_1)]
summary_by_compartment <- summary_by_unit[, .(
  primary_units = .N,
  units_with_DE = sum(primary_DE_genes > 0L),
  total_unit_gene_hits = sum(primary_DE_genes),
  stringent_reference_unit_gene_hits = sum(stringent_reference_genes),
  GF_up_unit_gene_hits = sum(GF_up_genes),
  SPF_up_unit_gene_hits = sum(SPF_up_genes)
), by = compartment]
compartment_unique <- significant[, .(unique_DE_genes = uniqueN(gene)), by = compartment]
summary_by_compartment <- compartment_unique[summary_by_compartment, on = "compartment"]
summary_by_compartment[is.na(unique_DE_genes), unique_DE_genes := 0L]

fwrite(all_results, file.path(result_dir, "mast_primary_all_gene_results_v1_2_1.tsv.gz"), sep = "\t", quote = FALSE, na = "NA", compress = "gzip")
fwrite(significant, file.path(result_dir, "mast_primary_significant_DE_genes_v1_2_1.tsv.gz"), sep = "\t", quote = FALSE, na = "NA", compress = "gzip")
fwrite(unit_audit, file.path(result_dir, "mast_primary_unit_model_audit_v1_2_1.tsv"), sep = "\t", quote = FALSE, na = "NA")
fwrite(nonestimable_audit, file.path(result_dir, "mast_primary_nonestimable_gene_audit_v1_2_1.tsv.gz"), sep = "\t", quote = FALSE, na = "NA", compress = "gzip")
fwrite(balance_audit, file.path(result_dir, "mast_primary_post_sampling_balance_v1_2_1.tsv"), sep = "\t", quote = FALSE)
fwrite(sampled_registry, file.path(result_dir, "mast_primary_sampled_cell_registry_v1_2_1.tsv.gz"), sep = "\t", quote = FALSE, compress = "gzip")
fwrite(summary_by_unit, file.path(result_dir, "mast_primary_summary_by_unit_v1_2_1.tsv"), sep = "\t", quote = FALSE)
fwrite(summary_by_compartment, file.path(result_dir, "mast_primary_summary_by_compartment_v1_2_1.tsv"), sep = "\t", quote = FALSE)

validation <- data.table(
  check = c(
    "primary_units", "unit_checkpoints", "all_units_completed", "six_animals_per_unit", "equal_cells_per_animal",
    "three_GF_three_SPF", "results_units", "all_p_values_bounded", "within_unit_FDR_bounded",
    "screened_genes_accounted", "nonestimable_rows_accounted", "primary_call_rule_exact",
    "source_object_unchanged", "edgeR_QL_not_run", "pathway_analysis_not_run",
    "robustness_analyses_not_run"
  ),
  observed = c(
    nrow(unit_registry), length(checkpoint_paths), all(run_status$state %in% c("complete", "checkpoint_reused")),
    all(balance_audit[, uniqueN(canonical_animal_id), by = mast_unit_id]$V1 == 6L),
    all(balance_audit[, uniqueN(N), by = mast_unit_id]$V1 == 1L),
    all(balance_audit[, .(GF = uniqueN(canonical_animal_id[condition == "GF"]), SPF = uniqueN(canonical_animal_id[condition == "SPF"])), by = mast_unit_id][, GF == 3L & SPF == 3L]),
    uniqueN(all_results$mast_unit_id), all(all_results$p_value >= 0 & all_results$p_value <= 1),
    all(all_results$p_adj_BH_within_unit >= 0 & all_results$p_adj_BH_within_unit <= 1),
    all(unit_audit$genes_screened == unit_audit$genes_model_estimable + unit_audit$genes_nonestimable),
    nrow(nonestimable_audit) == sum(unit_audit$genes_nonestimable),
    all(all_results$primary_microbiota_DE == (abs(all_results$mast_effect_log2_GF_vs_SPF) > 0.5 & all_results$p_adj_BH_within_unit < 0.05)),
    file.info(source_object)$size == source_before$size && file.info(source_object)$mtime == source_before$mtime,
    !any(grepl("edgeR|QL", list.files(result_dir, recursive = TRUE), ignore.case = TRUE)),
    !any(grepl("GSEA|ORA|pathway", list.files(result_dir, recursive = TRUE), ignore.case = TRUE)),
    !any(grepl("multiseed|LOAO|permutation", list.files(result_dir, recursive = TRUE), ignore.case = TRUE))
  ),
  expected = c(n_primary_units, n_primary_units, TRUE, TRUE, TRUE, TRUE, n_primary_units,
               TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE)
)
validation[, pass := as.character(observed) == as.character(expected)]
fwrite(validation, file.path(result_dir, "mast_primary_validation_v1_2_1.tsv"), sep = "\t", quote = FALSE)
if (!all(validation$pass)) stop("MAST primary validation failed")

readme <- c(
  "# v1.2.1 parent-level MAST primary discovery",
  "",
  paste0("Analysis signature: ", analysis_signature),
  sprintf("All %d frozen v1.2.1 primary units were analyzed with equal cells from each of three GF and three SPF animals.", n_primary_units),
  "SPF is the reference; positive effect means GF-up and negative effect means SPF-up.",
  "Primary call: abs(MAST GF-versus-SPF effect on approximate log2 scale) > 0.5 and within-unit BH adjusted P < 0.05.",
  "A stringent_reference_call column retains abs(effect)>1 and FDR<0.01 for comparison only; it is not the primary discovery threshold.",
  "Genes for which MAST did not return both a finite hurdle P value and a finite combined logFC contrast were excluded from DE calls and recorded in mast_primary_nonestimable_gene_audit_v1_2_1.tsv.gz.",
  "Sex was included only if estimable; its recorded field is in the unit audit.",
  "This is the cell-level high-resolution discovery layer; pathway, composition and robustness layers are executed as separate audited stages.",
  "The v1.2.1 source object was read only and not modified."
)
writeLines(readme, file.path(result_dir, "README.md"))
writeLines(capture.output(sessionInfo()), file.path(build_dir, "sessionInfo_mast_primary_v1_2_1.txt"))

rm(obj, md, primary_md, payloads)
invisible(gc(verbose = FALSE))
if (file.info(source_object)$size != source_before$size || file.info(source_object)$mtime != source_before$mtime) stop("v1.2.1 source object changed")

release_status <- list(
  state = "complete",
  version = "atlas_mast_primary_v1.2.1_20260820",
  analysis_signature = analysis_signature,
  primary_units = nrow(unit_registry),
  genes_screened = sum(unit_audit$genes_screened),
  tested_unit_gene_rows = nrow(all_results),
  nonestimable_unit_gene_rows = nrow(nonestimable_audit),
  primary_DE_unit_gene_hits = nrow(significant),
  unique_primary_DE_genes = uniqueN(significant$gene),
  stringent_reference_unit_gene_hits = sum(all_results$stringent_reference_call),
  v1_2_1_source_modified = FALSE,
  edgeR_QL_run = FALSE,
  pathway_analysis_run = FALSE,
  robustness_analyses_run = FALSE,
  completed = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
)
write_json(release_status, file.path(build_dir, "mast_primary_complete_v1_2_1.json"), auto_unbox = TRUE, pretty = TRUE)

write_status("writing_mast_release_checksums", sprintf("units=%d DE_hits=%d", n_primary_units, nrow(significant)))
artifact_paths <- list.files(build_dir, recursive = TRUE, full.names = FALSE)
oldwd <- getwd(); setwd(build_dir)
sha <- system2("sha256sum", c("--", artifact_paths), stdout = TRUE, stderr = TRUE)
setwd(oldwd)
writeLines(sha, file.path(build_dir, "sha256_manifest_mast_primary_v1_2_1.txt"))
if (!file.rename(build_dir, final_dir)) stop("Could not atomically publish MAST primary directory")
finished <- TRUE
write_status("complete", sprintf("directory=%s units=%d tested_rows=%d DE_hits=%d unique_DE_genes=%d",
                                  final_dir, n_primary_units, nrow(all_results), nrow(significant), uniqueN(significant$gene)))
