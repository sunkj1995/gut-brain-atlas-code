suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(lme4)
  library(glmmTMB)
  library(patchwork)
  library(scales)
})

options(stringsAsFactors = FALSE)
set.seed(20260905)

args <- commandArgs(trailingOnly = TRUE)
if (length(args)!=3L) stop("Usage: COMPOSITION_COUNTS NEURONAL_PAIRED_RESULT_TSV OUTPUT_DIR")
input_counts <- args[1]; neuronal_results_file <- args[2]; output_root <- args[3]
stopifnot(file.exists(input_counts),file.exists(neuronal_results_file))
dir.create(file.path(output_root,"source_data"),recursive=TRUE,showWarnings=FALSE)

region_levels <- c(
  "prefrontal_cortex", "hippocampus", "striatum",
  "hypothalamus", "brainstem", "cerebellum"
)
region_labels <- c(
  prefrontal_cortex = "PFC", hippocampus = "HIP", striatum = "STR",
  hypothalamus = "HYP", brainstem = "BS", cerebellum = "CB"
)
major_levels <- c(
  "Neuron", "Astrocyte", "Microglia", "OPC/Oligodendrocyte",
  "Endothelial", "Fibroblast", "Ependymal"
)
major_labels <- c(
  Neuron = "Neuron", Astrocyte = "Astro", Microglia = "Microglia",
  `OPC/Oligodendrocyte` = "OPC/Oligo", Endothelial = "Endothelial",
  Fibroblast = "Fibroblast", Ependymal = "Ependymal"
)
focus_glia <- c("OPC/Oligodendrocyte", "Astrocyte", "Microglia")
minimum_cells_per_animal <- 10L

counts <- fread(input_counts)
required_columns <- c(
  "analysis_unit_v1_2_1", "canonical_animal_id", "structural_total_cells",
  "n_cells", "compartment", "celltype_major_v1_2_1", "tissue_or_region",
  "assay_modality", "analysis_label_v1_2_1", "condition", "proportion",
  "model_eligible"
)
if (length(missing <- setdiff(required_columns, names(counts)))) {
  stop("Missing composition columns: ", paste(missing, collapse = ", "))
}

brain <- counts[
  compartment == "brain" &
    tissue_or_region %chin% region_levels &
    assay_modality %chin% c("scRNA", "snRNA")
]
if (nrow(brain) != 2484L || uniqueN(brain$canonical_animal_id) != 12L) {
  stop("Frozen brain composition universe changed: rows=", nrow(brain),
       "; animals=", uniqueN(brain$canonical_animal_id))
}
partition_audit <- brain[, .(
  denominator = unique(structural_total_cells),
  recovered = sum(n_cells)
), by = .(assay_modality, tissue_or_region, canonical_animal_id)]
if (any(lengths(partition_audit$denominator) != 1L) ||
    any(partition_audit$denominator != partition_audit$recovered)) {
  stop("Cell-count partition does not sum exactly to structural_total_cells")
}

condition_audit <- unique(brain[, .(assay_modality, canonical_animal_id, condition)])
condition_audit <- condition_audit[, .(
  n_animals = uniqueN(canonical_animal_id),
  n_GF = uniqueN(canonical_animal_id[condition == "GF"]),
  n_SPF = uniqueN(canonical_animal_id[condition == "SPF"])
), by = assay_modality]
if (any(condition_audit$n_animals != 6L | condition_audit$n_GF != 3L |
        condition_audit$n_SPF != 3L)) {
  stop("Expected independent 3 GF + 3 SPF cohorts in each modality")
}

major_counts <- brain[, .(
  n_cells = sum(n_cells),
  structural_total_cells = unique(structural_total_cells)
), by = .(
  assay_modality, tissue_or_region, canonical_animal_id, condition,
  celltype_major_v1_2_1
)][celltype_major_v1_2_1 %chin% major_levels]
major_counts[, proportion := n_cells / structural_total_cells]

major_eligibility <- major_counts[, .(
  n_animals = uniqueN(canonical_animal_id),
  n_GF = uniqueN(canonical_animal_id[condition == "GF"]),
  n_SPF = uniqueN(canonical_animal_id[condition == "SPF"]),
  minimum_n_cells = min(n_cells),
  total_n_cells = sum(n_cells)
), by = .(assay_modality, tissue_or_region, celltype_major_v1_2_1)]
major_eligibility[, eligible :=
  n_animals == 6L & n_GF == 3L & n_SPF == 3L &
    minimum_n_cells >= minimum_cells_per_animal]
major_eligibility[, exclusion_reason := fifelse(
  eligible, "tested",
  paste0("minimum per-animal count ", minimum_n_cells, " < ", minimum_cells_per_animal)
)]

neuron_scope <- unique(fread(
  neuronal_results_file,
  select = "analysis_unit_v1_2_1",
  showProgress = FALSE
)$analysis_unit_v1_2_1)
if (length(neuron_scope) != 56L) stop("Expected 56 frozen neuronal units; found ", length(neuron_scope))

eligible_fine <- brain[model_eligible == TRUE]
fine_coverage <- eligible_fine[, .(
  n_animals = uniqueN(canonical_animal_id),
  n_GF = uniqueN(canonical_animal_id[condition == "GF"]),
  n_SPF = uniqueN(canonical_animal_id[condition == "SPF"]),
  minimum_n_cells = min(n_cells),
  total_n_cells = sum(n_cells)
), by = .(
  analysis_unit_v1_2_1, assay_modality, tissue_or_region,
  celltype_major_v1_2_1, analysis_label_v1_2_1
)]
fine_coverage[, eligible_count_rule :=
  n_animals == 6L & n_GF == 3L & n_SPF == 3L &
    minimum_n_cells >= minimum_cells_per_animal]

neuronal_counts <- merge(
  eligible_fine[
    assay_modality == "snRNA" &
      celltype_major_v1_2_1 == "Neuron" &
      analysis_unit_v1_2_1 %chin% neuron_scope
  ],
  fine_coverage[, .(analysis_unit_v1_2_1, eligible_count_rule, minimum_n_cells)],
  by = "analysis_unit_v1_2_1", all.x = TRUE, sort = FALSE
)[eligible_count_rule == TRUE]
if (uniqueN(neuronal_counts$analysis_unit_v1_2_1) != 56L) {
  warning("The >=10 cells/animal rule retained ",
          uniqueN(neuronal_counts$analysis_unit_v1_2_1), " of 56 neuronal units")
}

glial_counts <- merge(
  eligible_fine[celltype_major_v1_2_1 %chin% focus_glia],
  fine_coverage[, .(analysis_unit_v1_2_1, eligible_count_rule, minimum_n_cells)],
  by = "analysis_unit_v1_2_1", all.x = TRUE, sort = FALSE
)[eligible_count_rule == TRUE]

warning_log <- list()
diagnostic_log <- list()
fit_counter <- 0L

capture_fit <- function(expr, model_id, engine) {
  local_warnings <- character()
  fit <- withCallingHandlers(
    tryCatch(expr, error = function(e) structure(list(message = conditionMessage(e)), class = "fit_error")),
    warning = function(w) {
      local_warnings <<- c(local_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  if (length(local_warnings)) {
    warning_log[[length(warning_log) + 1L]] <<- data.table(
      model_id = model_id, engine = engine,
      warning = unique(local_warnings)
    )
  }
  list(fit = fit, warnings = unique(local_warnings))
}

fixed_model_matrix <- function(data) {
  model.matrix(~ 0 + unit_code:condition, data = data)
}

fit_joint_count_model <- function(data, unit_metadata, model_id, tier, engine) {
  data <- copy(data)
  unit_metadata <- copy(unit_metadata)
  if (uniqueN(data$canonical_animal_id) != 6L || uniqueN(data$condition) != 2L) {
    stop("Internal model input does not contain 6 animals and 2 conditions: ", model_id)
  }
  if (uniqueN(data$unit_code) < 2L) {
    diagnostic_log[[length(diagnostic_log) + 1L]] <<- data.table(
      model_id = model_id, tier = tier, engine = engine, status = "SKIP",
      n_observations = nrow(data), n_units = uniqueN(data$unit_code),
      n_animals = uniqueN(data$canonical_animal_id), pearson_dispersion = NA_real_,
      singular = NA, random_intercept_variance = NA_real_, positive_definite_hessian = NA,
      convergence_message = "Fewer than two repeated units; animal random intercept is not identifiable"
    )
    return(NULL)
  }
  data[, unit_code := factor(unit_code, levels = unit_metadata$unit_code)]
  data[, condition := factor(condition, levels = c("GF", "SPF"))]
  data[, canonical_animal_id := factor(canonical_animal_id)]
  form <- n_cells ~ 0 + unit_code:condition +
    (1 | canonical_animal_id) + offset(log(structural_total_cells))

  fit_call <- if (engine == "poisson") {
    quote(glmer(
      form, data = data, family = poisson(link = "log"),
      control = glmerControl(
        optimizer = "bobyqa", optCtrl = list(maxfun = 200000),
        calc.derivs = TRUE
      )
    ))
  } else {
    quote(glmmTMB(
      form, data = data, family = nbinom2(link = "log"),
      control = glmmTMBControl(
        optCtrl = list(iter.max = 10000, eval.max = 10000)
      )
    ))
  }
  captured <- capture_fit(eval(fit_call), model_id, engine)
  fit <- captured$fit
  if (inherits(fit, "fit_error")) {
    diagnostic_log[[length(diagnostic_log) + 1L]] <<- data.table(
      model_id = model_id, tier = tier, engine = engine, status = "FAIL",
      n_observations = nrow(data), n_units = uniqueN(data$unit_code),
      n_animals = uniqueN(data$canonical_animal_id), pearson_dispersion = NA_real_,
      singular = NA, random_intercept_variance = NA_real_, positive_definite_hessian = NA,
      convergence_message = fit$message
    )
    return(NULL)
  }

  beta <- if (engine == "poisson") fixef(fit) else fixef(fit)$cond
  covariance <- if (engine == "poisson") as.matrix(vcov(fit)) else as.matrix(vcov(fit)$cond)
  new_data <- rbindlist(lapply(unit_metadata$unit_code, function(code) {
    data.table(
      unit_code = factor(code, levels = unit_metadata$unit_code),
      condition = factor(c("GF", "SPF"), levels = c("GF", "SPF"))
    )
  }))
  xmat <- fixed_model_matrix(new_data)
  missing_columns <- setdiff(names(beta), colnames(xmat))
  if (length(missing_columns)) stop("Model-matrix mismatch: ", paste(missing_columns, collapse = ", "))
  xmat <- xmat[, names(beta), drop = FALSE]

  out <- rbindlist(lapply(seq_len(nrow(unit_metadata)), function(i) {
    rows <- (2L * i - 1L):(2L * i)
    contrast <- xmat[rows[2L], ] - xmat[rows[1L], ]
    estimate <- as.numeric(crossprod(contrast, beta))
    standard_error <- sqrt(max(as.numeric(contrast %*% covariance %*% contrast), 0))
    z_value <- estimate / standard_error
    log_sign_error <- pnorm(abs(z_value), lower.tail = FALSE, log.p = TRUE)
    sign_error <- exp(log_sign_error)
    p_value <- min(1, 2 * sign_error)
    data.table(
      unit_code = as.character(unit_metadata$unit_code[i]),
      estimate_ln_SPF_vs_GF = estimate,
      standard_error_ln = standard_error,
      ci95_low_ln_SPF_vs_GF = estimate - qnorm(0.975) * standard_error,
      ci95_high_ln_SPF_vs_GF = estimate + qnorm(0.975) * standard_error,
      log2FC_SPF_vs_GF = estimate / log(2),
      ci95_low_log2_SPF_vs_GF = (estimate - qnorm(0.975) * standard_error) / log(2),
      ci95_high_log2_SPF_vs_GF = (estimate + qnorm(0.975) * standard_error) / log(2),
      z_value_SPF_vs_GF = z_value,
      p_value = p_value,
      gaussian_sign_probability = 1 - sign_error,
      gaussian_sign_error_probability = sign_error,
      neglog10_gaussian_sign_error = -log_sign_error / log(10)
    )
  }))
  out <- merge(out, unit_metadata, by = "unit_code", all.x = TRUE, sort = FALSE)
  out[, `:=`(model_id = model_id, tier = tier, engine = engine)]

  pearson <- residuals(fit, type = "pearson")
  residual_df <- max(nrow(data) - length(beta), 1L)
  pearson_dispersion <- sum(pearson^2, na.rm = TRUE) / residual_df
  if (engine == "poisson") {
    singular <- isSingular(fit, tol = 1e-5)
    random_variance <- suppressWarnings(as.numeric(as.data.frame(VarCorr(fit))$vcov[1L]))
    convergence_message <- paste(
      unlist(fit@optinfo$conv$lme4$messages), collapse = " | "
    )
    positive_hessian <- is.null(fit@optinfo$conv$lme4$messages)
  } else {
    singular <- NA
    random_variance <- suppressWarnings(as.numeric(VarCorr(fit)$cond$canonical_animal_id[1L]))
    positive_hessian <- isTRUE(fit$sdr$pdHess)
    convergence_message <- paste(
      c(if (!positive_hessian) "non-positive-definite Hessian" else NULL,
        captured$warnings), collapse = " | "
    )
  }
  diagnostic_log[[length(diagnostic_log) + 1L]] <<- data.table(
    model_id = model_id, tier = tier, engine = engine, status = "PASS",
    n_observations = nrow(data), n_units = uniqueN(data$unit_code),
    n_animals = uniqueN(data$canonical_animal_id),
    pearson_dispersion = pearson_dispersion,
    singular = singular,
    random_intercept_variance = random_variance,
    positive_definite_hessian = positive_hessian,
    convergence_message = convergence_message
  )
  out
}

add_animal_level_stability <- function(results, raw_data, raw_unit_col) {
  if (is.null(results) || !nrow(results)) return(results)
  stability <- rbindlist(lapply(unique(results$unit_key), function(key) {
    d <- raw_data[get(raw_unit_col) == key]
    d <- unique(d[, .(
      canonical_animal_id, condition, n_cells, structural_total_cells
    )])
    if (nrow(d) != 6L || uniqueN(d$canonical_animal_id) != 6L) {
      return(data.table(unit_key = key))
    }
    d[, log_rate := log((n_cells + 0.5) / (structural_total_cells + 1))]
    observed <- abs(mean(d[condition == "GF"]$log_rate) -
                      mean(d[condition == "SPF"]$log_rate))
    combinations <- combn(seq_len(6L), 3L)
    permuted <- apply(combinations, 2L, function(gf_index) {
      abs(mean(d$log_rate[gf_index]) - mean(d$log_rate[-gf_index]))
    })
    permutation_p <- mean(permuted >= observed - 1e-12)
    raw_effect <- log2(
      ((sum(d[condition == "SPF"]$n_cells) + 0.5) /
         (sum(d[condition == "SPF"]$structural_total_cells) + 1)) /
        ((sum(d[condition == "GF"]$n_cells) + 0.5) /
           (sum(d[condition == "GF"]$structural_total_cells) + 1))
    )
    loo_effects <- vapply(d$canonical_animal_id, function(animal) {
      z <- d[canonical_animal_id != animal]
      log2(
        ((sum(z[condition == "SPF"]$n_cells) + 0.5) /
           (sum(z[condition == "SPF"]$structural_total_cells) + 1)) /
          ((sum(z[condition == "GF"]$n_cells) + 0.5) /
             (sum(z[condition == "GF"]$structural_total_cells) + 1))
      )
    }, numeric(1))
    data.table(
      unit_key = key,
      raw_pooled_log2_rate_ratio_SPF_vs_GF = raw_effect,
      exact_animal_label_permutation_p = permutation_p,
      loao_same_direction_fraction = mean(sign(loo_effects) == sign(raw_effect)),
      loao_min_log2_rate_ratio_SPF_vs_GF = min(loo_effects),
      loao_max_log2_rate_ratio_SPF_vs_GF = max(loo_effects)
    )
  }), fill = TRUE)
  merge(results, stability, by = "unit_key", all.x = TRUE, sort = FALSE)
}

all_results <- list()

# Tier G: major classes. Each modality and class is fitted across eligible regions,
# so each animal contributes repeated regional observations to the random intercept.
for (modality_value in c("scRNA", "snRNA")) {
  for (class_value in major_levels) {
    eligible_regions <- major_eligibility[
      assay_modality == modality_value &
        celltype_major_v1_2_1 == class_value & eligible == TRUE,
      tissue_or_region
    ]
    d <- major_counts[
      assay_modality == modality_value &
        celltype_major_v1_2_1 == class_value &
        tissue_or_region %chin% eligible_regions
    ]
    if (!nrow(d)) next
    region_codes <- data.table(
      tissue_or_region = region_levels[region_levels %chin% eligible_regions]
    )
    region_codes[, unit_code := sprintf("U%03d", seq_len(.N))]
    d <- merge(d, region_codes, by = "tissue_or_region", all.x = TRUE, sort = FALSE)
    d[, unit_key := paste(tissue_or_region, celltype_major_v1_2_1, sep = "||")]
    metadata <- unique(d[, .(
      unit_code, unit_key, modality = assay_modality, region = tissue_or_region,
      major_class = celltype_major_v1_2_1,
      label = celltype_major_v1_2_1
    )])
    for (engine_value in c("poisson", "negative_binomial")) {
      fit_counter <- fit_counter + 1L
      model_id <- paste("major", modality_value, class_value, sep = "__")
      result <- fit_joint_count_model(d, metadata, model_id, "major_class", engine_value)
      if (!is.null(result)) {
        result <- add_animal_level_stability(result, d, "unit_key")
        all_results[[length(all_results) + 1L]] <- result
      }
    }
  }
}

# Tier I: the frozen 56 snRNA neuronal composition units, fitted within region.
for (region_value in region_levels) {
  d <- neuronal_counts[tissue_or_region == region_value]
  if (!nrow(d)) next
  unit_codes <- unique(d[, .(
    analysis_unit_v1_2_1, analysis_label_v1_2_1,
    assay_modality, tissue_or_region, celltype_major_v1_2_1
  )])
  setorder(unit_codes, analysis_label_v1_2_1)
  unit_codes[, unit_code := sprintf("U%03d", seq_len(.N))]
  d <- merge(d, unit_codes[, .(analysis_unit_v1_2_1, unit_code)],
             by = "analysis_unit_v1_2_1", all.x = TRUE, sort = FALSE)
  d[, unit_key := analysis_unit_v1_2_1]
  metadata <- unit_codes[, .(
    unit_code, unit_key = analysis_unit_v1_2_1,
    modality = assay_modality, region = tissue_or_region,
    major_class = celltype_major_v1_2_1, label = analysis_label_v1_2_1
  )]
  for (engine_value in c("poisson", "negative_binomial")) {
    model_id <- paste("neuronal", "snRNA", region_value, sep = "__")
    result <- fit_joint_count_model(d, metadata, model_id, "neuronal_subtype", engine_value)
    if (!is.null(result)) {
      result <- add_animal_level_stability(result, d, "unit_key")
      all_results[[length(all_results) + 1L]] <- result
    }
  }
}

# Tier K: the prespecified glial focus (OPC/oligodendrocyte, astrocyte, microglia),
# fitted within each independent modality and region.
for (modality_value in c("scRNA", "snRNA")) {
  for (region_value in region_levels) {
    d <- glial_counts[
      assay_modality == modality_value & tissue_or_region == region_value
    ]
    if (!nrow(d)) next
    unit_codes <- unique(d[, .(
      analysis_unit_v1_2_1, analysis_label_v1_2_1,
      assay_modality, tissue_or_region, celltype_major_v1_2_1
    )])
    setorder(unit_codes, celltype_major_v1_2_1, analysis_label_v1_2_1)
    unit_codes[, unit_code := sprintf("U%03d", seq_len(.N))]
    d <- merge(d, unit_codes[, .(analysis_unit_v1_2_1, unit_code)],
               by = "analysis_unit_v1_2_1", all.x = TRUE, sort = FALSE)
    d[, unit_key := analysis_unit_v1_2_1]
    metadata <- unit_codes[, .(
      unit_code, unit_key = analysis_unit_v1_2_1,
      modality = assay_modality, region = tissue_or_region,
      major_class = celltype_major_v1_2_1, label = analysis_label_v1_2_1
    )]
    for (engine_value in c("poisson", "negative_binomial")) {
      model_id <- paste("glial", modality_value, region_value, sep = "__")
      result <- fit_joint_count_model(d, metadata, model_id, "glial_subtype", engine_value)
      if (!is.null(result)) {
        result <- add_animal_level_stability(result, d, "unit_key")
        all_results[[length(all_results) + 1L]] <- result
      }
    }
  }
}

model_results <- rbindlist(all_results, use.names = TRUE, fill = TRUE)
if (!nrow(model_results)) stop("No models completed")
model_results[, fdr_within_tier_modality := p.adjust(p_value, method = "BH"),
              by = .(engine, tier, modality)]
model_results[, fdr_across_all_composition_tests := p.adjust(p_value, method = "BH"),
              by = engine]
model_results[, direction := fifelse(
  log2FC_SPF_vs_GF > 0, "SPF higher",
  fifelse(log2FC_SPF_vs_GF < 0, "GF higher", "zero")
)]

poisson_results <- model_results[engine == "poisson"]
nb_results <- model_results[engine == "negative_binomial", .(
  tier, modality, unit_key,
  nb_log2FC_SPF_vs_GF = log2FC_SPF_vs_GF,
  nb_standard_error_ln = standard_error_ln,
  nb_p_value = p_value,
  nb_fdr_within_tier_modality = fdr_within_tier_modality,
  nb_fdr_across_all_composition_tests = fdr_across_all_composition_tests,
  nb_direction = direction
)]
comparison <- merge(
  poisson_results,
  nb_results,
  by = c("tier", "modality", "unit_key"), all.x = TRUE, sort = FALSE
)
comparison[, direction_concordant_poisson_nb :=
  sign(log2FC_SPF_vs_GF) == sign(nb_log2FC_SPF_vs_GF)]

diagnostics <- rbindlist(diagnostic_log, use.names = TRUE, fill = TRUE)
warnings_table <- if (length(warning_log))
  rbindlist(warning_log, use.names = TRUE, fill = TRUE) else
  data.table(model_id = character(), engine = character(), warning = character())

major_output <- comparison[tier == "major_class"]
neuron_output <- comparison[tier == "neuronal_subtype"]
glia_output <- comparison[tier == "glial_subtype"]

fwrite(major_output, file.path(output_root, "source_data", "G_major_class_SPFminusGF_poisson_GLMM_results.tsv"), sep = "\t")
fwrite(neuron_output, file.path(output_root, "source_data", "I_neuronal_subtype_SPFminusGF_poisson_GLMM_results.tsv"), sep = "\t")
fwrite(glia_output, file.path(output_root, "source_data", "K_glial_subtype_SPFminusGF_poisson_GLMM_results.tsv"), sep = "\t")
fwrite(comparison, file.path(output_root, "source_data", "N_SPFminusGF_poisson_vs_negative_binomial_sensitivity.tsv"), sep = "\t")
fwrite(diagnostics, file.path(output_root, "source_data", "model_diagnostics.tsv"), sep = "\t")
fwrite(warnings_table, file.path(output_root, "source_data", "model_warnings.tsv"), sep = "\t")
fwrite(major_eligibility, file.path(output_root, "source_data", "major_class_eligibility.tsv"), sep = "\t")
fwrite(fine_coverage, file.path(output_root, "source_data", "fine_unit_eligibility.tsv"), sep = "\t")
fwrite(condition_audit, file.path(output_root, "source_data", "independent_cohort_audit.tsv"), sep = "\t")
fwrite(partition_audit, file.path(output_root, "source_data", "cell_count_partition_audit.tsv"), sep = "\t")

