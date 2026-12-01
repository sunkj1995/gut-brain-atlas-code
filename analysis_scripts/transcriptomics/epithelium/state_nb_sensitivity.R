#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(edgeR)
  library(glmmTMB)
})

Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1"
)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) {
  stop(
    "Usage: Rscript SCRIPT INPUT_RDS CANDIDATE_TABLE OUTPUT_DIR [WORKERS]"
  )
}

input_rds <- normalizePath(args[[1]], mustWork = TRUE)
candidate_file <- normalizePath(args[[2]], mustWork = TRUE)
output_dir <- args[[3]]
workers <- if (length(args) >= 4L) as.integer(args[[4]]) else 8L
if (is.na(workers) || workers < 1L) workers <- 1L
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

states <- c("Early_enterocyte", "Goblet", "TA")
segments <- c("cecum", "colon", "ileum")
conditions <- c("GF", "SPF")
expected_candidates <- 56L

write_tsv <- function(x, path) {
  write.table(
    x, path, sep = "\t", row.names = FALSE, col.names = TRUE,
    quote = FALSE, na = "NA"
  )
}

write_tsv_gz <- function(x, path) {
  con <- gzfile(path, open = "wt")
  tryCatch(
    write.table(
      x, con, sep = "\t", row.names = FALSE, col.names = TRUE,
      quote = FALSE, na = "NA"
    ),
    finally = close(con)
  )
}

bundle <- readRDS(input_rds)
stopifnot(all(c("counts", "samples") %in% names(bundle)))
counts <- bundle$counts
samples <- as.data.frame(bundle$samples, stringsAsFactors = FALSE)
stopifnot(identical(colnames(counts), samples$pb_sample_id))

required <- c(
  "pb_sample_id", "condition", "tissue_or_region", "cell_count",
  "raw_library_size", "assay_modality"
)
missing_columns <- setdiff(required, names(samples))
if (length(missing_columns)) {
  stop("Missing sample columns: ", paste(missing_columns, collapse = ", "))
}

animal_column <- if ("canonical_animal_id" %in% names(samples)) {
  "canonical_animal_id"
} else if ("animal_id" %in% names(samples)) {
  "animal_id"
} else {
  stop("Missing canonical_animal_id/animal_id")
}
state_column <- if ("analysis_label_v1_2_1" %in% names(samples)) {
  "analysis_label_v1_2_1"
} else if ("celltype_final" %in% names(samples)) {
  "celltype_final"
} else {
  stop("Missing analysis_label_v1_2_1/celltype_final")
}

samples$analysis_animal <- samples[[animal_column]]
samples$analysis_state <- gsub(" ", "_", samples[[state_column]], fixed = TRUE)
keep <- samples$analysis_state %in% states &
  samples$tissue_or_region %in% segments &
  samples$condition %in% conditions &
  samples$assay_modality == "scRNA"
meta <- samples[keep, , drop = FALSE]
meta <- meta[
  order(meta$analysis_animal, meta$tissue_or_region, meta$analysis_state),
  , drop = FALSE
]

if (nrow(meta) != 54L) stop("Expected 54 pseudobulk samples; found ", nrow(meta))
if (length(unique(meta$analysis_animal)) != 6L) stop("Expected 6 animals")
balance <- table(meta$condition, meta$tissue_or_region, meta$analysis_state)
if (!identical(dim(balance), c(2L, 3L, 3L)) || any(balance != 3L)) {
  stop("Expected exactly 3 animals per condition x segment x state")
}
if (any(meta$cell_count <= 0) || any(meta$raw_library_size <= 0)) {
  stop("Non-positive cell count or raw library size")
}

meta$condition <- factor(meta$condition, levels = conditions)
meta$segment <- factor(meta$tissue_or_region, levels = segments)
meta$state <- factor(meta$analysis_state, levels = states)
meta$animal <- factor(meta$analysis_animal)
meta$animal_segment <- factor(
  paste(meta$analysis_animal, meta$tissue_or_region, sep = "__")
)
group_levels <- unlist(lapply(conditions, function(condition) {
  unlist(lapply(segments, function(segment) {
    paste(condition, segment, states, sep = "_")
  }))
}))
meta$group <- factor(
  paste(meta$condition, meta$segment, meta$state, sep = "_"),
  levels = group_levels
)
rownames(meta) <- meta$pb_sample_id
if (anyNA(meta$group)) stop("Failed to encode condition x segment x state groups")
if (any(table(meta$animal) != 9L)) {
  stop("Each animal must contribute 9 pseudobulk samples")
}

candidate_registry <- read.delim(
  candidate_file, stringsAsFactors = FALSE, check.names = FALSE
)
if (!"gene" %in% names(candidate_registry)) {
  stop("Candidate table must contain a gene column")
}
if ("primary_FDR05" %in% names(candidate_registry)) {
  selected <- toupper(as.character(candidate_registry$primary_FDR05)) %in%
    c("TRUE", "T", "1")
  candidate_registry <- candidate_registry[selected, , drop = FALSE]
} else if ("formal_condition_state_FDR05" %in% names(candidate_registry)) {
  selected <- toupper(as.character(candidate_registry$formal_condition_state_FDR05)) %in%
    c("TRUE", "T", "1")
  candidate_registry <- candidate_registry[selected, , drop = FALSE]
}
candidate_registry$gene <- trimws(as.character(candidate_registry$gene))
candidate_registry <- candidate_registry[
  nzchar(candidate_registry$gene) & !duplicated(candidate_registry$gene),
  , drop = FALSE
]
candidate_genes <- candidate_registry$gene
if (length(candidate_genes) != expected_candidates) {
  stop(
    "Expected exactly ", expected_candidates,
    " frozen candidate genes; found ", length(candidate_genes)
  )
}
missing_genes <- setdiff(candidate_genes, rownames(counts))
if (length(missing_genes)) {
  stop("Candidate genes absent from count matrix: ", paste(missing_genes, collapse = ", "))
}

# Reconstruct the primary dream workflow's state-wise TMM offsets from the
# complete transcriptome. Candidate genes never determine normalization.
state_filters <- list()
state_sample_info <- list()
for (state in states) {
  index <- meta$state == state
  state_y <- DGEList(counts = counts[, meta$pb_sample_id[index], drop = FALSE])
  filter_group <- interaction(meta$condition[index], meta$segment[index], drop = TRUE)
  state_keep <- filterByExpr(state_y, group = filter_group, min.count = 10)
  state_filters[[state]] <- setNames(state_keep, rownames(counts))
  state_y <- state_y[state_keep, , keep.lib.sizes = FALSE]
  state_y <- calcNormFactors(state_y, method = "TMM")
  state_sample_info[[state]] <- data.frame(
    pb_sample_id = colnames(state_y),
    lib.size = state_y$samples$lib.size,
    norm.factor = state_y$samples$norm.factors,
    stringsAsFactors = FALSE
  )
}

failed_filter <- candidate_genes[!vapply(candidate_genes, function(gene) {
  all(vapply(state_filters, function(x) isTRUE(x[[gene]]), logical(1)))
}, logical(1))]
if (length(failed_filter)) {
  stop(
    "Frozen candidates failing filterByExpr in at least one state: ",
    paste(failed_filter, collapse = ", ")
  )
}

meta$log_tmm_offset <- NA_real_
for (state in states) {
  index <- meta$state == state
  info <- state_sample_info[[state]]
  match_index <- match(meta$pb_sample_id[index], info$pb_sample_id)
  if (anyNA(match_index)) stop("Failed to match TMM metadata for ", state)
  effective_library_size <-
    info$lib.size[match_index] * info$norm.factor[match_index]
  meta$log_tmm_offset[index] <- log(effective_library_size) - log(1e6)
}
if (any(!is.finite(meta$log_tmm_offset))) stop("Non-finite TMM offset")

fixed_design <- model.matrix(~ 0 + group, data = meta)
if (qr(fixed_design)$rank != 18L || ncol(fixed_design) != 18L) {
  stop("The 18-level fixed design is not full rank")
}
coef_names <- colnames(fixed_design)

group_name <- function(condition, segment, state) {
  paste0("group", condition, "_", segment, "_", state)
}
delta_vector <- function(segment, state) {
  out <- setNames(numeric(length(coef_names)), coef_names)
  out[[group_name("SPF", segment, state)]] <- 1
  out[[group_name("GF", segment, state)]] <- -1
  out
}
did_vector <- function(segment, state, reference = "Goblet") {
  delta_vector(segment, state) - delta_vector(segment, reference)
}
bind_named_rows <- function(vectors, row_names) {
  out <- do.call(rbind, vectors)
  rownames(out) <- row_names
  out
}

effect_names <- unlist(lapply(segments, function(segment) {
  paste("SPF_GF", segment, states, sep = "_")
}))
effect_vectors <- unlist(lapply(segments, function(segment) {
  lapply(states, function(state) delta_vector(segment, state))
}), recursive = FALSE)
L_effect <- bind_named_rows(effect_vectors, effect_names)

did_names <- unlist(lapply(segments, function(segment) {
  c(
    paste("DID_Early_vs_Goblet", segment, sep = "_"),
    paste("DID_TA_vs_Goblet", segment, sep = "_")
  )
}))
did_vectors <- unlist(lapply(segments, function(segment) {
  list(
    did_vector(segment, "Early_enterocyte"),
    did_vector(segment, "TA")
  )
}), recursive = FALSE)
L_did <- bind_named_rows(did_vectors, did_names)
L_segment <- setNames(lapply(segments, function(segment) {
  L_did[endsWith(rownames(L_did), paste0("_", segment)), , drop = FALSE]
}), segments)

mean_vectors <- function(vectors) {
  Reduce(`+`, vectors) / length(vectors)
}
L_marginal <- bind_named_rows(
  list(
    mean_vectors(lapply(segments, did_vector, state = "Early_enterocyte")),
    mean_vectors(lapply(segments, did_vector, state = "TA"))
  ),
  c("MARGINAL_Early_vs_Goblet", "MARGINAL_TA_vs_Goblet")
)
L_triple <- bind_named_rows(
  list(
    did_vector("colon", "Early_enterocyte") -
      did_vector("cecum", "Early_enterocyte"),
    did_vector("ileum", "Early_enterocyte") -
      did_vector("cecum", "Early_enterocyte"),
    did_vector("colon", "TA") - did_vector("cecum", "TA"),
    did_vector("ileum", "TA") - did_vector("cecum", "TA")
  ),
  c(
    "TRIPLE_Early_vs_Goblet_colon_vs_cecum",
    "TRIPLE_Early_vs_Goblet_ileum_vs_cecum",
    "TRIPLE_TA_vs_Goblet_colon_vs_cecum",
    "TRIPLE_TA_vs_Goblet_ileum_vs_cecum"
  )
)

if (qr(L_effect)$rank != 9L || qr(L_did)$rank != 6L ||
    qr(L_marginal)$rank != 2L || qr(L_triple)$rank != 4L) {
  stop("Joint contrast matrix is rank deficient")
}
segment_ranks <- vapply(L_segment, function(x) qr(x)$rank, integer(1))
if (any(segment_ranks != 2L)) stop("A segment contrast matrix is rank deficient")

wald_test <- function(beta, covariance, L) {
  theta <- drop(L %*% beta)
  theta_covariance <- L %*% covariance %*% t(L)
  if (any(!is.finite(theta_covariance)) ||
      qr(theta_covariance)$rank != nrow(L)) {
    stop("Invalid Wald contrast covariance")
  }
  statistic <- drop(crossprod(theta, solve(theta_covariance, theta)))
  degrees_freedom <- qr(L)$rank
  c(
    Wald_chisq = statistic,
    df = degrees_freedom,
    PValue = pchisq(statistic, df = degrees_freedom, lower.tail = FALSE)
  )
}

contrast_table <- function(beta, covariance, L, gene, effect_kind) {
  estimates <- drop(L %*% beta)
  variances <- diag(L %*% covariance %*% t(L))
  if (any(!is.finite(variances)) || any(variances <= 0)) {
    stop("Invalid contrast variance")
  }
  standard_errors <- sqrt(variances)
  z_values <- estimates / standard_errors
  scale_log2 <- log(2)
  data.frame(
    gene = gene,
    contrast = rownames(L),
    effect_kind = effect_kind,
    log2FC = estimates / scale_log2,
    SE_log2 = standard_errors / scale_log2,
    CI_low = (estimates - qnorm(0.975) * standard_errors) / scale_log2,
    CI_high = (estimates + qnorm(0.975) * standard_errors) / scale_log2,
    z = z_values,
    PValue = 2 * pnorm(abs(z_values), lower.tail = FALSE),
    stringsAsFactors = FALSE
  )
}

fit_gene <- function(count_vector, meta, gene) {
  warnings_seen <- character()
  tryCatch(
    withCallingHandlers({
      dat <- meta
      dat$count <- as.numeric(count_vector)
      fit_once <- function(control = NULL) {
        if (is.null(control)) {
          glmmTMB(
            count ~ 0 + group + offset(log_tmm_offset) +
              (1 | animal) + (1 | animal_segment),
            family = nbinom2(link = "log"), data = dat
          )
        } else {
          glmmTMB(
            count ~ 0 + group + offset(log_tmm_offset) +
              (1 | animal) + (1 | animal_segment),
            family = nbinom2(link = "log"), data = dat, control = control
          )
        }
      }
      invalid_reasons <- function(candidate) {
        if (is.null(candidate)) return("fit_error")
        tryCatch({
          beta_candidate <- fixef(candidate)$cond
          covariance_candidate <- as.matrix(vcov(candidate)$cond)
          se_candidate <- suppressWarnings(sqrt(diag(covariance_candidate)))
          reasons <- character()
          if (candidate$fit$convergence != 0L) {
            reasons <- c(reasons, "nonzero_convergence")
          }
          if (!isTRUE(candidate$sdr$pdHess)) {
            reasons <- c(reasons, "nonpositive_hessian")
          }
          if (!identical(names(beta_candidate), coef_names)) {
            reasons <- c(reasons, "unexpected_coefficients")
          }
          if (any(!is.finite(beta_candidate))) reasons <- c(reasons, "nonfinite_beta")
          if (any(!is.finite(covariance_candidate))) {
            reasons <- c(reasons, "nonfinite_covariance")
          }
          if (any(!is.finite(se_candidate))) reasons <- c(reasons, "nonfinite_se")
          reasons
        }, error = function(e) paste0("diagnostic_error:", conditionMessage(e)))
      }

      optimizer <- "nlminb_default"
      default_error <- ""
      bfgs_error <- ""
      fit <- tryCatch(
        fit_once(),
        error = function(e) {
          default_error <<- conditionMessage(e)
          NULL
        }
      )
      default_invalid <- invalid_reasons(fit)
      if (length(default_invalid)) {
        optimizer <- "optim_BFGS_retry"
        fit <- tryCatch(
          fit_once(glmmTMBControl(
            optimizer = optim,
            optArgs = list(method = "BFGS"),
            optCtrl = list(maxit = 10000)
          )),
          error = function(e) {
            bfgs_error <<- conditionMessage(e)
            NULL
          }
        )
      }
      bfgs_invalid <- invalid_reasons(fit)
      if (length(bfgs_invalid)) {
        stop(
          "model invalid after BFGS retry",
          " | default: ",
          paste(
            unique(c(default_invalid, default_error[nzchar(default_error)])),
            collapse = ";"
          ),
          " | BFGS: ",
          paste(
            unique(c(bfgs_invalid, bfgs_error[nzchar(bfgs_error)])),
            collapse = ";"
          )
        )
      }

      beta <- fixef(fit)$cond
      covariance <- as.matrix(vcov(fit)$cond)
      primary_test <- wald_test(beta, covariance, L_did)
      marginal_test <- wald_test(beta, covariance, L_marginal)
      triple_test <- wald_test(beta, covariance, L_triple)
      segment_tests <- do.call(rbind, lapply(segments, function(segment) {
        result <- wald_test(beta, covariance, L_segment[[segment]])
        data.frame(
          gene = gene, segment = segment,
          Wald_chisq = result[["Wald_chisq"]],
          df = result[["df"]], PValue = result[["PValue"]],
          stringsAsFactors = FALSE
        )
      }))
      effects <- contrast_table(
        beta, covariance, L_effect, gene, "segment_state_SPF_minus_GF"
      )
      dids <- contrast_table(
        beta, covariance, L_did, gene,
        "state_difference_in_condition_effect"
      )

      random_sd <- function(name) {
        component <- VarCorr(fit)$cond[[name]]
        if (is.null(component)) return(NA_real_)
        as.numeric(attr(component, "stddev"))[[1]]
      }
      fixed_effect_se <- sqrt(diag(covariance))
      qc <- data.frame(
        gene = gene,
        fit_success = TRUE,
        convergence = fit$fit$convergence,
        pdHess = isTRUE(fit$sdr$pdHess),
        optimizer = optimizer,
        dispersion_nbinom2 = as.numeric(sigma(fit)),
        animal_random_intercept_sd = random_sd("animal"),
        animal_segment_random_intercept_sd = random_sd("animal_segment"),
        max_abs_fixed_effect_beta = max(abs(beta)),
        max_fixed_effect_se = max(fixed_effect_se),
        large_beta_diagnostic = max(abs(beta)) >= 10,
        large_se_diagnostic = max(fixed_effect_se) >= 10,
        warning = paste(unique(warnings_seen), collapse = " | "),
        error = "",
        stringsAsFactors = FALSE
      )
      primary <- data.frame(
        gene = gene,
        Wald_chisq = primary_test[["Wald_chisq"]],
        df = primary_test[["df"]],
        PValue = primary_test[["PValue"]],
        stringsAsFactors = FALSE
      )
      marginal <- data.frame(
        gene = gene,
        Wald_chisq = marginal_test[["Wald_chisq"]],
        df = marginal_test[["df"]],
        PValue = marginal_test[["PValue"]],
        stringsAsFactors = FALSE
      )
      triple <- data.frame(
        gene = gene,
        Wald_chisq = triple_test[["Wald_chisq"]],
        df = triple_test[["df"]],
        PValue = triple_test[["PValue"]],
        stringsAsFactors = FALSE
      )
      list(
        primary = primary, marginal = marginal, triple = triple,
        effects = effects, dids = dids,
        segment_tests = segment_tests, qc = qc
      )
    }, warning = function(w) {
      warnings_seen <<- c(warnings_seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) {
      list(
        primary = data.frame(
          gene = gene, Wald_chisq = NA_real_, df = 6L,
          PValue = NA_real_, stringsAsFactors = FALSE
        ),
        marginal = data.frame(
          gene = gene, Wald_chisq = NA_real_, df = 2L,
          PValue = NA_real_, stringsAsFactors = FALSE
        ),
        triple = data.frame(
          gene = gene, Wald_chisq = NA_real_, df = 4L,
          PValue = NA_real_, stringsAsFactors = FALSE
        ),
        effects = data.frame(
          gene = gene, contrast = rownames(L_effect),
          effect_kind = "segment_state_SPF_minus_GF",
          log2FC = NA_real_, SE_log2 = NA_real_, CI_low = NA_real_,
          CI_high = NA_real_, z = NA_real_, PValue = NA_real_,
          stringsAsFactors = FALSE
        ),
        dids = data.frame(
          gene = gene, contrast = rownames(L_did),
          effect_kind = "state_difference_in_condition_effect",
          log2FC = NA_real_, SE_log2 = NA_real_, CI_low = NA_real_,
          CI_high = NA_real_, z = NA_real_, PValue = NA_real_,
          stringsAsFactors = FALSE
        ),
        segment_tests = data.frame(
          gene = gene, segment = segments, Wald_chisq = NA_real_,
          df = 2L, PValue = NA_real_, stringsAsFactors = FALSE
        ),
        qc = data.frame(
          gene = gene, fit_success = FALSE, convergence = NA_integer_,
          pdHess = FALSE, optimizer = "failed",
          dispersion_nbinom2 = NA_real_,
          animal_random_intercept_sd = NA_real_,
          animal_segment_random_intercept_sd = NA_real_,
          max_abs_fixed_effect_beta = NA_real_, max_fixed_effect_se = NA_real_,
          large_beta_diagnostic = NA, large_se_diagnostic = NA,
          warning = paste(unique(warnings_seen), collapse = " | "),
          error = conditionMessage(e), stringsAsFactors = FALSE
        )
      )
    }
  )
}

message(
  "[condition-state NB2] fitting ", length(candidate_genes),
  " frozen candidates across 54 pseudobulk samples"
)
candidate_counts <- counts[candidate_genes, meta$pb_sample_id, drop = FALSE]
fit_one <- function(i) {
  fit_gene(candidate_counts[i, ], meta, rownames(candidate_counts)[[i]])
}
if (.Platform$OS.type == "unix" && workers > 1L) {
  fitted <- parallel::mclapply(
    seq_len(nrow(candidate_counts)), fit_one,
    mc.cores = workers, mc.preschedule = TRUE, mc.set.seed = FALSE
  )
} else {
  fitted <- lapply(seq_len(nrow(candidate_counts)), fit_one)
}

extract_component <- function(name) {
  do.call(rbind, lapply(fitted, function(x) x[[name]]))
}
primary <- extract_component("primary")
marginal <- extract_component("marginal")
triple <- extract_component("triple")
effects <- extract_component("effects")
dids <- extract_component("dids")
segment_tests <- extract_component("segment_tests")
gene_qc <- extract_component("qc")
rownames(primary) <- rownames(marginal) <- rownames(triple) <-
  rownames(effects) <- rownames(dids) <-
  rownames(segment_tests) <- rownames(gene_qc) <- NULL

primary$FDR_frozen56 <- p.adjust(primary$PValue, method = "BH")
marginal$FDR_frozen56 <- p.adjust(marginal$PValue, method = "BH")
triple$FDR_frozen56 <- p.adjust(triple$PValue, method = "BH")
effects$FDR_frozen56_all_effects <- p.adjust(effects$PValue, method = "BH")
dids$FDR_frozen56_all_DIDs <- p.adjust(dids$PValue, method = "BH")
segment_tests$FDR_frozen56_all_segments <- p.adjust(
  segment_tests$PValue, method = "BH"
)

provenance_columns <- intersect(
  c(
    "primary_PValue", "primary_FDR_global", "primary_FDR_frozen",
    "main_figure_candidate"
  ),
  names(candidate_registry)
)
match_index <- match(primary$gene, candidate_registry$gene)
for (column in provenance_columns) {
  output_name <- paste0("dream_", column)
  primary[[output_name]] <- candidate_registry[[column]][match_index]
}
primary <- primary[match(candidate_genes, primary$gene), , drop = FALSE]

for (column in intersect(
  c("marginal_PValue", "marginal_FDR_global", "marginal_FDR_frozen"),
  names(candidate_registry)
)) {
  marginal[[paste0("dream_", column)]] <-
    candidate_registry[[column]][match(marginal$gene, candidate_registry$gene)]
}
for (column in intersect(
  c("triple_PValue", "triple_FDR_global", "triple_FDR_frozen"),
  names(candidate_registry)
)) {
  triple[[paste0("dream_", column)]] <-
    candidate_registry[[column]][match(triple$gene, candidate_registry$gene)]
}
marginal <- marginal[match(candidate_genes, marginal$gene), , drop = FALSE]
triple <- triple[match(candidate_genes, triple$gene), , drop = FALSE]

model_qc <- data.frame(
  check = c(
    "assay_modality", "n_pseudobulk_samples", "n_animals",
    "samples_per_animal", "condition_segment_state_cell_min",
    "minimum_cell_count", "minimum_raw_library_size",
    "fixed_design_rank", "fixed_design_columns", "candidate_genes",
    "effect_contrast_rank", "did_contrast_rank", "marginal_contrast_rank",
    "triple_contrast_rank",
    "segment_contrast_rank_min", "fit_successes", "fit_failures",
    "nlminb_successes", "BFGS_retry_successes", "primary_missing_P",
    "marginal_missing_P", "triple_missing_P", "primary_nominal_P05",
    "primary_FDR_frozen56_05", "marginal_FDR_frozen56_05",
    "triple_FDR_frozen56_05"
  ),
  value = c(
    "scRNA", nrow(meta), length(unique(meta$animal)),
    paste(sort(unique(as.integer(table(meta$animal)))), collapse = ";"),
    min(balance), min(meta$cell_count), min(meta$raw_library_size),
    qr(fixed_design)$rank, ncol(fixed_design), length(candidate_genes),
    qr(L_effect)$rank, qr(L_did)$rank, qr(L_marginal)$rank,
    qr(L_triple)$rank, min(segment_ranks),
    sum(gene_qc$fit_success), sum(!gene_qc$fit_success),
    sum(gene_qc$optimizer == "nlminb_default"),
    sum(gene_qc$optimizer == "optim_BFGS_retry" & gene_qc$fit_success),
    sum(!is.finite(primary$PValue)),
    sum(!is.finite(marginal$PValue)),
    sum(!is.finite(triple$PValue)),
    sum(primary$PValue < 0.05, na.rm = TRUE),
    sum(primary$FDR_frozen56 < 0.05, na.rm = TRUE),
    sum(marginal$FDR_frozen56 < 0.05, na.rm = TRUE),
    sum(triple$FDR_frozen56 < 0.05, na.rm = TRUE)
  ),
  stringsAsFactors = FALSE
)

analysis_metadata <- data.frame(
  field = c(
    "analysis_id", "reference_method", "input_rds", "candidate_table",
    "candidate_selector", "states", "segments", "condition_reference",
    "condition_effect", "pseudobulk_unit", "assay_modality",
    "normalization", "offset", "model", "family", "random_effects",
    "optimizer", "primary_test", "marginal_test", "threeway_test",
    "reported_effects", "segment_followup",
    "multiple_testing", "selection_caveat", "workers", "timestamp_utc"
  ),
  value = c(
    "Figure4_condition_state_NB2_sensitivity_frozen56_v1",
    "Gaur et al., Nature Communications 2025, doi:10.1038/s41467-025-65350-6",
    input_rds, candidate_file,
    if ("primary_FDR05" %in% names(read.delim(candidate_file, nrows = 1L))) {
      "primary_FDR05 == TRUE"
    } else if ("formal_condition_state_FDR05" %in%
               names(read.delim(candidate_file, nrows = 1L))) {
      "formal_condition_state_FDR05 == TRUE; input table already restricted"
    } else {
      "all unique genes in candidate table"
    },
    paste(states, collapse = ";"), paste(segments, collapse = ";"),
    "GF", "SPF minus GF",
    "animal x segment x epithelial state raw UMI sum", "scRNA",
    "edgeR filterByExpr and TMM within state on the complete transcriptome",
    "log(TMM effective library size)-log(1e6)",
    "raw count ~ 0 + condition:segment:state cell means + offset + (1|animal) + (1|animal:segment)",
    "glmmTMB nbinom2(link=log)",
    "animal and animal-by-segment random intercepts; no gene-wise random-structure switching",
    "default nlminb; identical-model optim/BFGS retry for invalid convergence, Hessian, or covariance",
    "6-df joint Wald chi-square for Early-vs-Goblet and TA-vs-Goblet condition-effect differences in each segment",
    "2-df Wald chi-square for the equal-segment mean of Early-vs-Goblet and TA-vs-Goblet condition-effect differences",
    "4-df Wald chi-square for segment differences in the two state DIDs, using cecum as the contrast basis",
    "nine segment-by-state SPF-minus-GF effects and six Goblet-reference state DIDs",
    "three 2-df within-segment Wald chi-square tests",
    "separate BH across 56 primary, 56 marginal, and 56 three-way tests; BH across all 504 effects, 336 DIDs, and 168 segment tests separately",
    "candidate-set FDR is conditional sensitivity analysis, not genome-wide or independent validation",
    as.character(workers), format(Sys.time(), tz = "UTC", usetz = TRUE)
  ),
  stringsAsFactors = FALSE
)

write_tsv_gz(
  primary,
  file.path(output_dir, "condition_state_nb2_primary_6df.tsv.gz")
)
write_tsv_gz(
  marginal,
  file.path(output_dir, "condition_state_nb2_marginal_2df.tsv.gz")
)
write_tsv_gz(
  triple,
  file.path(output_dir, "condition_segment_state_nb2_4df.tsv.gz")
)
write_tsv_gz(
  effects,
  file.path(output_dir, "condition_state_nb2_segment_state_effects.tsv.gz")
)
write_tsv_gz(
  dids,
  file.path(output_dir, "condition_state_nb2_reference_DIDs.tsv.gz")
)
write_tsv_gz(
  segment_tests,
  file.path(output_dir, "condition_state_nb2_segment_2df.tsv.gz")
)
write_tsv_gz(
  gene_qc,
  file.path(output_dir, "condition_state_nb2_gene_qc.tsv.gz")
)
write_tsv(
  model_qc,
  file.path(output_dir, "condition_state_nb2_model_qc.tsv")
)
write_tsv(
  analysis_metadata,
  file.path(output_dir, "condition_state_nb2_analysis_metadata.tsv")
)
capture.output(
  sessionInfo(),
  file = file.path(output_dir, "condition_state_nb2_sessionInfo.txt")
)
writeLines("complete", file.path(output_dir, "RUN_COMPLETE"))
message("[condition-state NB2] Complete: ", output_dir)
