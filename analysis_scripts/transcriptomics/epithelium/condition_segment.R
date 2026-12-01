#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(variancePartition)
  library(BiocParallel)
})

# variancePartition 1.36.3 expects the lme4 deviance function's first argument
# to be named "theta". lme4 2.0.1 renamed it to "par" without changing its
# role. Keep variancePartition's environment-resolution logic and remove only
# that obsolete name check; this patch is scoped to the current R process.
vp_as_lmerModLmerTest2_compat <- function(model, tol = 1e-8) {
  if (!inherits(model, "lmerMod")) {
    stop("model not of class 'lmerMod'")
  }
  mc <- getCall(model)
  call_args <- c(as.list(mc), devFunOnly = TRUE)
  if (!"control" %in% names(as.list(mc))) {
    call_args$control <- lme4::lmerControl(check.rankX = "silent.drop.cols")
  }
  model_call <- as.call(c(list(quote(lme4::lmer)), call_args[-1]))
  formula_env <- environment(formula(model))
  parent_env <- parent.frame(n = 2)
  system_env <- sys.frames()[[1]]
  model_env <- environment(model)
  devfun <- tryCatch(eval(model_call, envir = parent_env), error = function(e) {
    tryCatch(eval(model_call, envir = formula_env), error = function(e) {
      tryCatch(eval(model_call, envir = model_env), error = function(e) {
        tryCatch(eval(model_call, envir = system_env), error = function(e) NULL)
      })
    })
  })
  if (!is.function(devfun)) {
    stop("Unable to extract deviance function from model fit")
  }
  lmerTest:::as_lmerModLT(model, devfun, tol = tol)
}
assignInNamespace(
  "as_lmerModLmerTest2",
  vp_as_lmerModLmerTest2_compat,
  ns = "variancePartition"
)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("Usage: Rscript condition_segment.R INPUT_RDS OUTPUT_DIR [WORKERS] [MAX_GENES]")
}

input_rds <- normalizePath(args[[1]], mustWork = TRUE)
output_dir <- args[[2]]
workers <- if (length(args) >= 3L) as.integer(args[[3]]) else 4L
if (is.na(workers) || workers < 1L) workers <- 1L
max_genes <- if (length(args) >= 4L) as.integer(args[[4]]) else Inf
if (is.na(max_genes) || max_genes < 1L) max_genes <- Inf
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

states <- c("Early_enterocyte", "Goblet", "TA")
segments <- c("cecum", "colon", "ileum")
conditions <- c("GF", "SPF")
formula_full <- ~ condition * segment + (1 | animal)

write_tsv <- function(x, path) {
  write.table(
    x,
    file = path,
    sep = "\t",
    row.names = FALSE,
    col.names = TRUE,
    quote = FALSE,
    na = "NA"
  )
}

write_tsv_gz <- function(x, path) {
  con <- gzfile(path, open = "wt")
  on.exit(close(con), add = TRUE)
  write.table(
    x,
    file = con,
    sep = "\t",
    row.names = FALSE,
    col.names = TRUE,
    quote = FALSE,
    na = "NA"
  )
  close(con)
  on.exit(NULL, add = FALSE)
}

bundle <- readRDS(input_rds)
stopifnot(all(c("counts", "samples") %in% names(bundle)))
counts <- bundle$counts
samples <- as.data.frame(bundle$samples, stringsAsFactors = FALSE)
stopifnot(identical(colnames(counts), samples$pb_sample_id))

required_columns <- c(
  "pb_sample_id", "animal_id", "condition", "tissue_or_region",
  "celltype_final", "cell_count", "raw_library_size"
)
missing_columns <- setdiff(required_columns, colnames(samples))
if (length(missing_columns) > 0L) {
  stop("Missing sample columns: ", paste(missing_columns, collapse = ", "))
}

bp <- if (.Platform$OS.type == "unix" && workers > 1L) {
  MulticoreParam(workers = workers, progressbar = FALSE)
} else {
  SerialParam(progressbar = FALSE)
}

segment_results <- list()
did_results <- list()
omnibus_results <- list()
qc_rows <- list()

for (state in states) {
  message("[condition-segment] Fitting state: ", state)
  keep_samples <-
    samples$celltype_final == state &
    samples$tissue_or_region %in% segments &
    samples$condition %in% conditions
  meta <- samples[keep_samples, , drop = FALSE]
  meta <- meta[order(meta$animal_id, meta$tissue_or_region), , drop = FALSE]

  if (nrow(meta) != 18L) {
    stop(state, ": expected 18 animal x segment pseudobulk samples, found ", nrow(meta))
  }
  if (length(unique(meta$animal_id)) != 6L) {
    stop(state, ": expected 6 animals, found ", length(unique(meta$animal_id)))
  }
  balance <- table(meta$condition, meta$tissue_or_region)
  if (!identical(dim(balance), c(2L, 3L)) || any(balance != 3L)) {
    stop(state, ": unbalanced condition x segment design: ", paste(balance, collapse = ","))
  }
  if (any(meta$raw_library_size <= 0) || any(meta$cell_count <= 0)) {
    stop(state, ": non-positive pseudobulk library or cell count")
  }

  meta$condition <- factor(meta$condition, levels = conditions)
  meta$segment <- factor(meta$tissue_or_region, levels = segments)
  meta$animal <- factor(meta$animal_id)
  rownames(meta) <- meta$pb_sample_id

  state_counts <- counts[, meta$pb_sample_id, drop = FALSE]
  stopifnot(identical(colnames(state_counts), rownames(meta)))
  y <- DGEList(counts = state_counts)
  filter_group <- interaction(meta$condition, meta$segment, drop = TRUE)
  keep_genes <- filterByExpr(y, group = filter_group, min.count = 10)
  if (sum(keep_genes) < 100L) {
    stop(state, ": fewer than 100 genes passed expression filtering")
  }
  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  genes_after_expression_filter <- nrow(y)
  if (is.finite(max_genes) && nrow(y) > max_genes) {
    y <- y[seq_len(max_genes), , keep.lib.sizes = FALSE]
  }

  fixed_design <- model.matrix(~ condition * segment, data = meta)
  if (qr(fixed_design)$rank != ncol(fixed_design)) {
    stop(state, ": fixed-effect design matrix is not full rank")
  }

  contrast_definitions <- c(
    SPF_GF_cecum = "conditionSPF",
    SPF_GF_colon = "conditionSPF + conditionSPF.segmentcolon",
    SPF_GF_ileum = "conditionSPF + conditionSPF.segmentileum",
    DID_colon_vs_cecum = "conditionSPF.segmentcolon",
    DID_ileum_vs_cecum = "conditionSPF.segmentileum",
    DID_ileum_vs_colon = "conditionSPF.segmentileum - conditionSPF.segmentcolon"
  )
  L <- makeContrastsDream(
    formula_full,
    meta,
    contrasts = contrast_definitions,
    nullOnError = FALSE
  )

  vobj <- voomWithDreamWeights(
    y,
    formula_full,
    meta,
    plot = FALSE,
    BPPARAM = bp
  )
  fit <- dream(
    vobj,
    formula_full,
    meta,
    L = L,
    BPPARAM = bp
  )
  fit <- eBayes(fit, robust = TRUE)

  segment_coefs <- c("SPF_GF_cecum", "SPF_GF_colon", "SPF_GF_ileum")
  did_coefs <- c(
    "DID_colon_vs_cecum", "DID_ileum_vs_cecum", "DID_ileum_vs_colon"
  )
  if (!all(c(segment_coefs, did_coefs) %in% colnames(fit$coefficients))) {
    stop(state, ": fitted coefficient names do not match requested contrasts: ",
         paste(colnames(fit$coefficients), collapse = ", "))
  }

  genes <- rownames(fit$coefficients)

  coefficient_df <- function(coef_name) {
    if (is.matrix(fit$df.total)) {
      return(fit$df.total[, coef_name])
    }
    if (length(fit$df.total) == 1L) {
      return(rep(fit$df.total, length(genes)))
    }
    if (length(fit$df.total) == length(genes)) {
      return(fit$df.total)
    }
    stop(state, ": unexpected df.total structure")
  }

  make_effect_table <- function(coefs, kind) {
    out <- lapply(coefs, function(coef_name) {
      beta <- fit$coefficients[, coef_name]
      se <- fit$stdev.unscaled[, coef_name] * sqrt(fit$s2.post)
      df_total <- coefficient_df(coef_name)
      ci_multiplier <- qt(0.975, df = df_total)
      data.frame(
        state = state,
        gene = genes,
        contrast = coef_name,
        effect_kind = kind,
        log2FC = beta,
        SE = se,
        CI_low = beta - ci_multiplier * se,
        CI_high = beta + ci_multiplier * se,
        t = fit$t[, coef_name],
        df_total = df_total,
        PValue = fit$p.value[, coef_name],
        stringsAsFactors = FALSE
      )
    })
    out <- do.call(rbind, out)
    out$FDR_within_state_contrast <- ave(
      out$PValue,
      out$contrast,
      FUN = function(z) p.adjust(z, method = "BH")
    )
    rownames(out) <- NULL
    out
  }

  segment_results[[state]] <- make_effect_table(segment_coefs, "segment_SPF_minus_GF")
  did_results[[state]] <- make_effect_table(did_coefs, "difference_in_differences")

  omnibus <- topTable(
    fit,
    coef = c("DID_colon_vs_cecum", "DID_ileum_vs_cecum"),
    number = Inf,
    sort.by = "none"
  )
  omnibus$gene <- rownames(omnibus)
  omnibus$state <- state
  omnibus$omnibus_FDR_within_state <- p.adjust(omnibus$P.Value, method = "BH")
  omnibus <- omnibus[, c(
    "state", "gene", "AveExpr", "F", "P.Value", "omnibus_FDR_within_state"
  )]
  rownames(omnibus) <- NULL
  omnibus_results[[state]] <- omnibus

  qc_rows[[state]] <- data.frame(
    state = state,
    n_samples = nrow(meta),
    n_animals = length(unique(meta$animal)),
    n_GF_animals = length(unique(meta$animal[meta$condition == "GF"])),
    n_SPF_animals = length(unique(meta$animal[meta$condition == "SPF"])),
    n_segments = length(unique(meta$segment)),
    min_cell_count = min(meta$cell_count),
    median_cell_count = median(meta$cell_count),
    min_raw_library_size = min(meta$raw_library_size),
    genes_before_filter = nrow(state_counts),
    genes_after_expression_filter = genes_after_expression_filter,
    genes_modeled = nrow(y),
    fixed_design_rank = qr(fixed_design)$rank,
    fixed_design_columns = ncol(fixed_design),
    formula = "expression ~ condition * segment + (1 | animal)",
    normalization = "edgeR TMM",
    expression_filter = "edgeR filterByExpr(group=condition:segment, min.count=10)",
    model = "variancePartition voomWithDreamWeights + dream; limma eBayes robust",
    compatibility_patch = "runtime removal of obsolete variancePartition theta-name check for lme4 2.0.1",
    stringsAsFactors = FALSE
  )
}

segment_results <- do.call(rbind, segment_results)
did_results <- do.call(rbind, did_results)
omnibus_results <- do.call(rbind, omnibus_results)
qc_rows <- do.call(rbind, qc_rows)
rownames(segment_results) <- NULL
rownames(did_results) <- NULL
rownames(omnibus_results) <- NULL
rownames(qc_rows) <- NULL

omnibus_results$omnibus_FDR_global <- p.adjust(omnibus_results$P.Value, method = "BH")
segment_results$FDR_global_by_contrast <- ave(
  segment_results$PValue,
  segment_results$contrast,
  FUN = function(z) p.adjust(z, method = "BH")
)
did_results$FDR_global_by_contrast <- ave(
  did_results$PValue,
  did_results$contrast,
  FUN = function(z) p.adjust(z, method = "BH")
)

state_labels <- c(
  Early_enterocyte = "Early enterocyte",
  Goblet = "Goblet",
  TA = "TA"
)
segment_results$state_label <- unname(state_labels[segment_results$state])
did_results$state_label <- unname(state_labels[did_results$state])
omnibus_results$state_label <- unname(state_labels[omnibus_results$state])
qc_rows$state_label <- unname(state_labels[qc_rows$state])

analysis_metadata <- data.frame(
  field = c(
    "analysis_id", "input_rds", "source_object", "source_annotation",
    "analysis_version", "states", "segments", "condition_reference",
    "condition_effect", "omnibus_test", "primary_multiple_testing",
    "workers", "max_genes", "timestamp_utc"
  ),
  value = c(
    "Figure4C_condition_segment_interaction_v1_0",
    input_rds,
    ifelse(is.null(bundle$source_object), NA_character_, as.character(bundle$source_object)),
    ifelse(is.null(bundle$source_annotation), NA_character_, as.character(bundle$source_annotation)),
    ifelse(is.null(bundle$analysis_version), NA_character_, as.character(bundle$analysis_version)),
    paste(states, collapse = ";"),
    paste(segments, collapse = ";"),
    "GF",
    "SPF minus GF",
    "2-df joint test: DID_colon_vs_cecum and DID_ileum_vs_cecum",
    "BH across all tested state-gene omnibus P values",
    as.character(workers),
    ifelse(is.finite(max_genes), as.character(max_genes), "all filtered genes"),
    format(Sys.time(), tz = "UTC", usetz = TRUE)
  ),
  stringsAsFactors = FALSE
)

write_tsv_gz(
  omnibus_results,
  file.path(output_dir, "Figure4C_all_gene_omnibus_interaction_tests.tsv.gz")
)
write_tsv_gz(
  segment_results,
  file.path(output_dir, "Figure4C_all_gene_segment_SPF_GF_effects.tsv.gz")
)
write_tsv_gz(
  did_results,
  file.path(output_dir, "Figure4C_all_gene_difference_in_differences.tsv.gz")
)
write_tsv(qc_rows, file.path(output_dir, "Figure4C_model_qc.tsv"))
write_tsv(analysis_metadata, file.path(output_dir, "Figure4C_analysis_metadata.tsv"))
capture.output(sessionInfo(), file = file.path(output_dir, "Figure4C_sessionInfo.txt"))
writeLines("complete", con = file.path(output_dir, "RUN_COMPLETE"))
message("[condition-segment] Complete: ", output_dir)
