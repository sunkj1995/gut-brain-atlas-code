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
if (length(args) < 2L) {
  stop("Usage: Rscript SCRIPT INPUT_RDS OUTPUT_DIR [WORKERS] [MAX_GENES] [CHUNK_SIZE]")
}

input_rds <- normalizePath(args[[1]], mustWork = TRUE)
output_dir <- args[[2]]
workers <- if (length(args) >= 3L) as.integer(args[[3]]) else 12L
max_genes <- if (length(args) >= 4L) as.integer(args[[4]]) else Inf
chunk_size <- if (length(args) >= 5L) as.integer(args[[5]]) else 400L
if (is.na(workers) || workers < 1L) workers <- 1L
if (is.na(max_genes) || max_genes < 1L) max_genes <- Inf
if (is.na(chunk_size) || chunk_size < 1L) chunk_size <- 400L
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

states <- c("Early_enterocyte", "Goblet", "TA")
segments <- c("cecum", "colon", "ileum")
conditions <- c("GF", "SPF")

write_tsv <- function(x, path) {
  write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}

write_tsv_gz <- function(x, path) {
  con <- gzfile(path, "wt")
  on.exit(close(con), add = TRUE)
  write.table(x, con, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}

adjust_bh <- function(p) p.adjust(p, method = "BH")

bundle <- readRDS(input_rds)
stopifnot(all(c("counts", "samples") %in% names(bundle)))
counts <- bundle$counts
samples <- as.data.frame(bundle$samples, stringsAsFactors = FALSE)
stopifnot(identical(colnames(counts), samples$pb_sample_id))

if (!"animal_id" %in% names(samples) && "canonical_animal_id" %in% names(samples)) {
  samples$animal_id <- samples$canonical_animal_id
}
if (!"celltype_final" %in% names(samples) && "analysis_label_v1_2_1" %in% names(samples)) {
  samples$celltype_final <- gsub(" ", "_", samples$analysis_label_v1_2_1, fixed = TRUE)
}

required_columns <- c(
  "pb_sample_id", "animal_id", "condition", "tissue_or_region",
  "celltype_final", "cell_count", "raw_library_size"
)
missing_columns <- setdiff(required_columns, colnames(samples))
if (length(missing_columns)) {
  stop("Missing sample columns: ", paste(missing_columns, collapse = ", "))
}

contrast_vectors <- function(coef_names) {
  expected <- c(
    "(Intercept)", "conditionSPF", "segmentcolon", "segmentileum",
    "conditionSPF:segmentcolon", "conditionSPF:segmentileum"
  )
  if (!identical(coef_names, expected)) {
    stop("Unexpected fixed-effect coefficients: ", paste(coef_names, collapse = ", "))
  }
  L <- matrix(0, nrow = 6L, ncol = length(coef_names), dimnames = list(
    c(
      "SPF_GF_cecum", "SPF_GF_colon", "SPF_GF_ileum",
      "DID_colon_vs_cecum", "DID_ileum_vs_cecum", "DID_ileum_vs_colon"
    ),
    coef_names
  ))
  L["SPF_GF_cecum", "conditionSPF"] <- 1
  L["SPF_GF_colon", c("conditionSPF", "conditionSPF:segmentcolon")] <- 1
  L["SPF_GF_ileum", c("conditionSPF", "conditionSPF:segmentileum")] <- 1
  L["DID_colon_vs_cecum", "conditionSPF:segmentcolon"] <- 1
  L["DID_ileum_vs_cecum", "conditionSPF:segmentileum"] <- 1
  L["DID_ileum_vs_colon", "conditionSPF:segmentileum"] <- 1
  L["DID_ileum_vs_colon", "conditionSPF:segmentcolon"] <- -1
  L
}

fit_gene <- function(count_vector, meta, state, gene) {
  warnings_seen <- character()
  result <- tryCatch(
    withCallingHandlers({
      dat <- meta
      dat$count <- as.numeric(count_vector)
      fit_once <- function(control = NULL) {
        if (is.null(control)) {
          glmmTMB(
            count ~ condition * segment + offset(log_tmm_offset) + (1 | animal),
            family = nbinom2(link = "log"), data = dat
          )
        } else {
          glmmTMB(
            count ~ condition * segment + offset(log_tmm_offset) + (1 | animal),
            family = nbinom2(link = "log"), data = dat, control = control
          )
        }
      }
      fit_invalid_reasons <- function(candidate) {
        if (is.null(candidate)) return("fit_error")
        tryCatch({
          beta_candidate <- fixef(candidate)$cond
          covariance_candidate <- as.matrix(vcov(candidate)$cond)
          se_candidate <- suppressWarnings(sqrt(diag(covariance_candidate)))
          reasons <- character()
          if (candidate$fit$convergence != 0L) reasons <- c(reasons, "nonzero_convergence")
          if (!isTRUE(candidate$sdr$pdHess)) reasons <- c(reasons, "nonpositive_hessian")
          if (any(!is.finite(beta_candidate))) reasons <- c(reasons, "nonfinite_beta")
          if (any(!is.finite(covariance_candidate))) reasons <- c(reasons, "nonfinite_covariance")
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
      default_invalid <- fit_invalid_reasons(fit)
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
      bfgs_invalid <- fit_invalid_reasons(fit)
      if (length(bfgs_invalid)) {
        stop(
          "model invalid after BFGS retry",
          " | default: ", paste(unique(c(default_invalid, default_error[nzchar(default_error)])), collapse = ";"),
          " | BFGS: ", paste(unique(c(bfgs_invalid, bfgs_error[nzchar(bfgs_error)])), collapse = ";")
        )
      }

      convergence <- fit$fit$convergence
      pd_hessian <- isTRUE(fit$sdr$pdHess)
      beta <- fixef(fit)$cond
      covariance <- as.matrix(vcov(fit)$cond)
      fixed_effect_se <- sqrt(diag(covariance))
      non_intercept <- names(beta) != "(Intercept)"

      L <- contrast_vectors(names(beta))
      estimates <- drop(L %*% beta)
      variances <- diag(L %*% covariance %*% t(L))
      if (any(!is.finite(variances)) || any(variances <= 0)) {
        stop("invalid contrast variance")
      }
      standard_errors <- sqrt(variances)
      z_values <- estimates / standard_errors
      p_values <- 2 * pnorm(abs(z_values), lower.tail = FALSE)
      scale_log2 <- log(2)
      effects <- data.frame(
        state = state,
        gene = gene,
        contrast = rownames(L),
        effect_kind = c(rep("segment_SPF_minus_GF", 3L), rep("difference_in_differences", 3L)),
        log2FC = estimates / scale_log2,
        SE_log2 = standard_errors / scale_log2,
        CI_low = (estimates - qnorm(0.975) * standard_errors) / scale_log2,
        CI_high = (estimates + qnorm(0.975) * standard_errors) / scale_log2,
        z = z_values,
        PValue = p_values,
        stringsAsFactors = FALSE
      )

      interaction_names <- c(
        "conditionSPF:segmentcolon", "conditionSPF:segmentileum"
      )
      interaction_beta <- beta[interaction_names]
      interaction_covariance <- covariance[interaction_names, interaction_names, drop = FALSE]
      wald_chisq <- drop(
        t(interaction_beta) %*% solve(interaction_covariance, interaction_beta)
      )
      omnibus <- data.frame(
        state = state,
        gene = gene,
        Wald_chisq = wald_chisq,
        df = 2L,
        PValue = pchisq(wald_chisq, df = 2L, lower.tail = FALSE),
        stringsAsFactors = FALSE
      )
      qc <- data.frame(
        state = state,
        gene = gene,
        fit_success = TRUE,
        convergence = convergence,
        pdHess = pd_hessian,
        optimizer = optimizer,
        dispersion_nbinom2 = as.numeric(sigma(fit)),
        random_intercept_sd = as.numeric(attr(VarCorr(fit)$cond$animal, "stddev")),
        max_abs_nonintercept_beta = max(abs(beta[non_intercept])),
        max_fixed_effect_se = max(fixed_effect_se),
        large_beta_diagnostic = max(abs(beta[non_intercept])) >= 10,
        large_se_diagnostic = max(fixed_effect_se) >= 10,
        warning = paste(unique(warnings_seen), collapse = " | "),
        error = "",
        stringsAsFactors = FALSE
      )
      list(omnibus = omnibus, effects = effects, qc = qc)
    }, warning = function(w) {
      warnings_seen <<- c(warnings_seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) {
      list(
        omnibus = data.frame(
          state = state, gene = gene, Wald_chisq = NA_real_, df = 2L,
          PValue = NA_real_, stringsAsFactors = FALSE
        ),
        effects = data.frame(
          state = state, gene = gene,
          contrast = c(
            "SPF_GF_cecum", "SPF_GF_colon", "SPF_GF_ileum",
            "DID_colon_vs_cecum", "DID_ileum_vs_cecum", "DID_ileum_vs_colon"
          ),
          effect_kind = c(rep("segment_SPF_minus_GF", 3L), rep("difference_in_differences", 3L)),
          log2FC = NA_real_, SE_log2 = NA_real_, CI_low = NA_real_,
          CI_high = NA_real_, z = NA_real_, PValue = NA_real_,
          stringsAsFactors = FALSE
        ),
        qc = data.frame(
          state = state, gene = gene, fit_success = FALSE,
          convergence = NA_integer_, pdHess = FALSE,
          optimizer = "failed",
          dispersion_nbinom2 = NA_real_, random_intercept_sd = NA_real_,
          max_abs_nonintercept_beta = NA_real_, max_fixed_effect_se = NA_real_,
          large_beta_diagnostic = NA, large_se_diagnostic = NA,
          warning = paste(unique(warnings_seen), collapse = " | "),
          error = conditionMessage(e), stringsAsFactors = FALSE
        )
      )
    }
  )
  result
}

all_omnibus <- list()
all_effects <- list()
all_gene_qc <- list()
state_qc <- list()

for (state in states) {
  message("[glmmTMB] Preparing state: ", state)
  keep_samples <-
    samples$celltype_final == state &
    samples$tissue_or_region %in% segments &
    samples$condition %in% conditions &
    samples$cell_count >= 10
  meta <- samples[keep_samples, , drop = FALSE]
  meta <- meta[order(meta$animal_id, meta$tissue_or_region), , drop = FALSE]

  if (nrow(meta) != 18L || length(unique(meta$animal_id)) != 6L) {
    stop(state, ": expected 18 samples from 6 animals")
  }
  balance <- table(meta$condition, meta$tissue_or_region)
  if (!identical(dim(balance), c(2L, 3L)) || any(balance != 3L)) {
    stop(state, ": unbalanced condition-by-segment design")
  }
  animal_segment_balance <- table(meta$animal_id, meta$tissue_or_region)
  if (!identical(dim(animal_segment_balance), c(6L, 3L)) || any(animal_segment_balance != 1L)) {
    stop(state, ": each animal must contribute exactly one pseudobulk sample per segment")
  }
  animal_condition_count <- vapply(
    split(meta$condition, meta$animal_id),
    function(x) length(unique(x)),
    integer(1)
  )
  if (any(animal_condition_count != 1L)) {
    stop(state, ": condition must be constant within each animal")
  }

  meta$condition <- factor(meta$condition, levels = conditions)
  meta$segment <- factor(meta$tissue_or_region, levels = segments)
  meta$animal <- factor(meta$animal_id)
  rownames(meta) <- meta$pb_sample_id
  state_counts <- counts[, meta$pb_sample_id, drop = FALSE]

  y <- DGEList(counts = state_counts)
  filter_group <- interaction(meta$condition, meta$segment, drop = TRUE)
  cpm_for_filter <- cpm(y, normalized.lib.sizes = FALSE, log = FALSE)
  keep_median_cpm <- apply(cpm_for_filter, 1L, median) >= 1
  detection_threshold <- ceiling(ncol(y) * 20 / 80)
  keep_detected <- rowSums(y$counts > 0) >= detection_threshold
  keep_filter_by_expr <- filterByExpr(y, group = filter_group, min.count = 10)
  keep_genes <- keep_median_cpm & keep_detected & keep_filter_by_expr
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  genes_after_filter <- nrow(y)
  effective_library_size <- y$samples$lib.size * y$samples$norm.factors
  if (is.finite(max_genes) && nrow(y) > max_genes) {
    y <- y[seq_len(max_genes), , keep.lib.sizes = TRUE]
  }
  meta$log_tmm_offset <- log(effective_library_size) - log(1e6)

  gene_names <- rownames(y$counts)
  fitted <- vector("list", length(gene_names))
  starts <- seq.int(1L, length(gene_names), by = chunk_size)
  for (start in starts) {
    index <- start:min(start + chunk_size - 1L, length(gene_names))
    chunk <- parallel::mclapply(
      index,
      function(i) fit_gene(y$counts[i, ], meta, state, gene_names[[i]]),
      mc.cores = workers,
      mc.preschedule = TRUE,
      mc.set.seed = FALSE
    )
    fitted[index] <- chunk
    message(
      "[glmmTMB] ", state, ": fitted ", max(index), "/", length(gene_names),
      " genes"
    )
  }

  all_omnibus[[state]] <- do.call(rbind, lapply(fitted, `[[`, "omnibus"))
  all_effects[[state]] <- do.call(rbind, lapply(fitted, `[[`, "effects"))
  all_gene_qc[[state]] <- do.call(rbind, lapply(fitted, `[[`, "qc"))
  state_qc[[state]] <- data.frame(
    state = state,
    n_samples = nrow(meta),
    n_animals = length(unique(meta$animal)),
    n_GF_animals = length(unique(meta$animal[meta$condition == "GF"])),
    n_SPF_animals = length(unique(meta$animal[meta$condition == "SPF"])),
    n_segments = length(unique(meta$segment)),
    min_cell_count = min(meta$cell_count),
    median_cell_count = median(meta$cell_count),
    genes_before_filter = nrow(state_counts),
    genes_median_cpm_at_least_1 = sum(keep_median_cpm),
    genes_detected_in_at_least_25pct_samples = sum(keep_detected),
    genes_passing_filterByExpr = sum(keep_filter_by_expr),
    minimum_detected_samples = detection_threshold,
    genes_after_filter = genes_after_filter,
    genes_modeled = nrow(y),
    stringsAsFactors = FALSE
  )
}

omnibus <- do.call(rbind, all_omnibus)
effects <- do.call(rbind, all_effects)
gene_qc <- do.call(rbind, all_gene_qc)
model_qc <- do.call(rbind, state_qc)
rownames(omnibus) <- rownames(effects) <- rownames(gene_qc) <- rownames(model_qc) <- NULL

omnibus$FDR_global <- adjust_bh(omnibus$PValue)
omnibus$FDR_within_state <- ave(omnibus$PValue, omnibus$state, FUN = adjust_bh)
effects$FDR_global_by_contrast <- ave(effects$PValue, effects$contrast, FUN = adjust_bh)
effects$FDR_within_state_contrast <- ave(
  effects$PValue,
  interaction(effects$state, effects$contrast, drop = TRUE),
  FUN = adjust_bh
)

model_qc$fit_successes <- vapply(
  model_qc$state,
  function(state) sum(gene_qc$state == state & gene_qc$fit_success),
  integer(1)
)
model_qc$fit_failures <- model_qc$genes_modeled - model_qc$fit_successes
model_qc$formula <- "raw counts ~ condition * segment + offset(log(TMM effective library size)-log(1e6)) + (1|animal)"
model_qc$family <- "glmmTMB nbinom2(link=log)"
model_qc$optimizer <- "default nlminb; identical-model optim/BFGS retry for errors, invalid Hessian, convergence, or covariance"
model_qc$test <- "two-sided Wald tests; 2-df joint Wald chi-square for condition-by-segment interaction"
model_qc$multiple_testing <- "Benjamini-Hochberg within state/test family; global BH also reported"

segment_effects <- effects[effects$effect_kind == "segment_SPF_minus_GF", , drop = FALSE]
did_effects <- effects[effects$effect_kind == "difference_in_differences", , drop = FALSE]

positive_keys <- omnibus[
  is.finite(omnibus$FDR_within_state) & omnibus$FDR_within_state < 0.05,
  c("state", "gene"),
  drop = FALSE
]
animal_expression <- list()
for (state in unique(positive_keys$state)) {
  keep_samples <-
    samples$celltype_final == state &
    samples$tissue_or_region %in% segments &
    samples$condition %in% conditions
  meta <- samples[keep_samples, , drop = FALSE]
  meta <- meta[order(meta$animal_id, meta$tissue_or_region), , drop = FALSE]
  state_counts <- counts[, meta$pb_sample_id, drop = FALSE]
  y <- DGEList(counts = state_counts)
  filter_group <- interaction(meta$condition, meta$tissue_or_region, drop = TRUE)
  cpm_for_filter <- cpm(y, normalized.lib.sizes = FALSE, log = FALSE)
  keep_median_cpm <- apply(cpm_for_filter, 1L, median) >= 1
  detection_threshold <- ceiling(ncol(y) * 20 / 80)
  keep_detected <- rowSums(y$counts > 0) >= detection_threshold
  keep_filter_by_expr <- filterByExpr(y, group = filter_group, min.count = 10)
  y <- y[
    keep_median_cpm & keep_detected & keep_filter_by_expr,
    ,
    keep.lib.sizes = FALSE
  ]
  y <- calcNormFactors(y, method = "TMM")
  genes <- intersect(positive_keys$gene[positive_keys$state == state], rownames(y))
  normalized_cpm <- cpm(y, normalized.lib.sizes = TRUE, log = FALSE)[genes, , drop = FALSE]
  log2_cpm <- cpm(
    y, normalized.lib.sizes = TRUE, log = TRUE, prior.count = 0.5
  )[genes, , drop = FALSE]
  animal_expression[[state]] <- do.call(rbind, lapply(genes, function(gene) {
    data.frame(
      state = state,
      gene = gene,
      pb_sample_id = meta$pb_sample_id,
      animal_id = meta$animal_id,
      condition = meta$condition,
      segment = meta$tissue_or_region,
      cell_count = meta$cell_count,
      raw_count = as.numeric(state_counts[gene, meta$pb_sample_id]),
      TMM_CPM = as.numeric(normalized_cpm[gene, meta$pb_sample_id]),
      log2_TMM_CPM = as.numeric(log2_cpm[gene, meta$pb_sample_id]),
      stringsAsFactors = FALSE
    )
  }))
}
if (length(animal_expression)) {
  animal_expression <- do.call(rbind, animal_expression)
  rownames(animal_expression) <- NULL
} else {
  animal_expression <- data.frame(
    state = character(), gene = character(), pb_sample_id = character(),
    animal_id = character(), condition = character(), segment = character(),
    cell_count = integer(), raw_count = numeric(), TMM_CPM = numeric(),
    log2_TMM_CPM = numeric(), stringsAsFactors = FALSE
  )
}

write_tsv_gz(omnibus, file.path(output_dir, "Figure4C_all_gene_omnibus_interaction_tests.tsv.gz"))
write_tsv_gz(segment_effects, file.path(output_dir, "Figure4C_all_gene_segment_SPF_GF_effects.tsv.gz"))
write_tsv_gz(did_effects, file.path(output_dir, "Figure4C_all_gene_difference_in_differences.tsv.gz"))
write_tsv_gz(gene_qc, file.path(output_dir, "Figure4C_gene_model_qc.tsv.gz"))
write_tsv_gz(
  animal_expression,
  file.path(output_dir, "Figure4C_interaction_positive_animal_expression.tsv.gz")
)
write_tsv(model_qc, file.path(output_dir, "Figure4C_model_qc.tsv"))

analysis_metadata <- data.frame(
  field = c(
    "analysis_id", "reference_method", "input_rds", "states", "segments",
    "condition_reference", "condition_effect", "pseudobulk_unit",
    "sample_filter", "expression_filter", "threshold_adaptation", "normalization",
    "offset", "model", "optimizer", "interaction_test", "numerical_diagnostics",
    "multiple_testing", "workers", "max_genes", "timestamp_utc"
  ),
  value = c(
    "Figure4C_glmmTMB_nbinom2_published_method_v2",
    "Gaur et al., Nature Communications 2025, doi:10.1038/s41467-025-65350-6",
    input_rds,
    paste(states, collapse = ";"),
    paste(segments, collapse = ";"),
    "GF",
    "SPF minus GF",
    "animal x segment x epithelial state raw UMI sum",
    "retain pseudobulk samples with >=10 cells; require one sample per animal and segment",
    "median CPM >= 1; detected in >= 25% samples (20/80 reference scaled to 5/18); edgeR filterByExpr(group=condition:segment, min.count=10)",
    "the paper's absolute >=20/80-sample detection criterion was proportionally adapted to >=5/18 samples",
    "edgeR TMM",
    "log(TMM effective library size)-log(1e6)",
    "glmmTMB nbinom2: raw counts ~ condition * segment + offset + (1|animal)",
    "default nlminb; identical-model optim/BFGS retry for errors or invalid convergence, Hessian, or covariance",
    "two-sided Wald; 2-df joint Wald chi-square as the standard three-segment extension of the published two-region interaction",
    "large fixed-effect coefficients or SEs are flagged in QC but are not used as custom exclusion criteria",
    "Benjamini-Hochberg within state/test family; global BH also reported",
    as.character(workers),
    ifelse(is.finite(max_genes), as.character(max_genes), "all filtered genes"),
    format(Sys.time(), tz = "UTC", usetz = TRUE)
  ),
  stringsAsFactors = FALSE
)
write_tsv(analysis_metadata, file.path(output_dir, "Figure4C_analysis_metadata.tsv"))
capture.output(sessionInfo(), file = file.path(output_dir, "Figure4C_sessionInfo.txt"))
writeLines("complete", file.path(output_dir, "RUN_COMPLETE"))
message("[glmmTMB] Complete: ", output_dir)
