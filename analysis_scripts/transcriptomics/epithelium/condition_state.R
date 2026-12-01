#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(variancePartition)
  library(BiocParallel)
})

# Compatibility bridge for the epithelial and oligodendroglial dream models.
vp_as_lmerModLmerTest2_compat <- function(model, tol = 1e-8) {
  if (!inherits(model, "lmerMod")) stop("model not of class 'lmerMod'")
  mc <- getCall(model)
  call_args <- c(as.list(mc), devFunOnly = TRUE)
  if (!"control" %in% names(as.list(mc))) {
    call_args$control <- lme4::lmerControl(check.rankX = "silent.drop.cols")
  }
  model_call <- as.call(c(list(quote(lme4::lmer)), call_args[-1]))
  candidates <- list(
    parent.frame(n = 2), environment(formula(model)), environment(model), sys.frames()[[1]]
  )
  devfun <- NULL
  for (where in candidates) {
    devfun <- tryCatch(eval(model_call, envir = where), error = function(e) NULL)
    if (is.function(devfun)) break
  }
  if (!is.function(devfun)) stop("Unable to extract deviance function from model fit")
  lmerTest:::as_lmerModLT(model, devfun, tol = tol)
}
assignInNamespace(
  "as_lmerModLmerTest2", vp_as_lmerModLmerTest2_compat, ns = "variancePartition"
)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) {
  stop("Usage: Rscript condition_state.R INPUT_RDS OUTPUT_DIR GENE_UNIVERSE [WORKERS] [MAX_GENES]")
}

input_rds <- normalizePath(args[[1]], mustWork = TRUE)
output_dir <- args[[2]]
gene_file <- normalizePath(args[[3]], mustWork = TRUE)
workers <- if (length(args) >= 4L) as.integer(args[[4]]) else 8L
max_genes <- if (length(args) >= 5L) as.integer(args[[5]]) else Inf
if (is.na(workers) || workers < 1L) workers <- 1L
if (is.na(max_genes) || max_genes < 1L) max_genes <- Inf
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

write_tsv <- function(x, path) {
  write.table(x, path, sep = "\t", row.names = FALSE, col.names = TRUE,
              quote = FALSE, na = "NA")
}

write_tsv_gz <- function(x, path) {
  con <- gzfile(path, open = "wt")
  on.exit(close(con), add = TRUE)
  write.table(x, con, sep = "\t", row.names = FALSE, col.names = TRUE,
              quote = FALSE, na = "NA")
  close(con)
  on.exit(NULL, add = FALSE)
}

bundle <- readRDS(input_rds)
stopifnot(all(c("counts", "samples") %in% names(bundle)))
counts <- bundle$counts
samples <- as.data.frame(bundle$samples, stringsAsFactors = FALSE)
stopifnot(identical(colnames(counts), samples$pb_sample_id))

states <- c("Early_enterocyte", "Goblet", "TA")
segments <- c("cecum", "colon", "ileum")
conditions <- c("GF", "SPF")
required <- c(
  "pb_sample_id", "condition", "tissue_or_region", "cell_count",
  "raw_library_size", "assay_modality"
)
missing_columns <- setdiff(required, names(samples))
if (length(missing_columns)) stop("Missing sample columns: ", paste(missing_columns, collapse = ", "))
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
meta <- meta[order(meta$analysis_animal, meta$tissue_or_region, meta$analysis_state), , drop = FALSE]
if (nrow(meta) != 54L) stop("Expected 54 pseudobulk samples; found ", nrow(meta))
if (length(unique(meta$analysis_animal)) != 6L) stop("Expected 6 animals")
balance <- table(meta$condition, meta$tissue_or_region, meta$analysis_state)
if (any(balance != 3L)) stop("Expected exactly 3 animals per condition x segment x state")
if (any(meta$cell_count <= 0) || any(meta$raw_library_size <= 0)) {
  stop("Non-positive cell count or library size")
}

meta$condition <- factor(meta$condition, levels = conditions)
meta$segment <- factor(meta$tissue_or_region, levels = segments)
meta$state <- factor(meta$analysis_state, levels = states)
meta$animal <- factor(meta$analysis_animal)
meta$animal_segment <- factor(paste(meta$analysis_animal, meta$tissue_or_region, sep = "__"))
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
if (any(table(meta$animal) != 9L)) stop("Each animal must contribute 9 pseudobulk samples")

gene_registry <- read.delim(gene_file, stringsAsFactors = FALSE, check.names = FALSE)
if (!"gene" %in% names(gene_registry)) stop("Gene universe must contain a gene column")
requested_genes <- unique(gene_registry$gene)
missing_genes <- setdiff(requested_genes, rownames(counts))
if (length(missing_genes)) stop("Genes absent from count matrix: ", length(missing_genes))

# Reproduce the existing state-wise expression filtering and TMM normalization,
# then use only genes estimable in all three states for the formal state test.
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
    norm.factors = state_y$samples$norm.factors,
    stringsAsFactors = FALSE
  )
}
common_expression_genes <- Reduce(
  intersect,
  lapply(state_filters, function(x) names(x)[x])
)
genes <- requested_genes[requested_genes %in% common_expression_genes]
if (length(genes) < 100L) stop("Fewer than 100 requested genes pass filtering in all states")
genes_before_max <- length(genes)
if (is.finite(max_genes)) genes <- head(genes, max_genes)

filter_audit <- data.frame(
  set = c(paste0("pass_filter_", states), "pass_all_three_states", "requested_universe", "requested_and_pass_all"),
  n_genes = c(
    vapply(state_filters, sum, integer(1)), length(common_expression_genes),
    length(requested_genes), genes_before_max
  ),
  stringsAsFactors = FALSE
)

target_counts <- counts[genes, meta$pb_sample_id, drop = FALSE]
stopifnot(identical(colnames(target_counts), rownames(meta)))
y <- DGEList(counts = target_counts)
for (state in states) {
  index <- meta$state == state
  info <- state_sample_info[[state]]
  match_index <- match(colnames(y)[index], info$pb_sample_id)
  if (anyNA(match_index)) stop("Failed to match normalization metadata for ", state)
  y$samples$lib.size[index] <- info$lib.size[match_index]
  y$samples$norm.factors[index] <- info$norm.factors[match_index]
}

formula_full <- ~ 0 + group + (1 | animal) + (1 | animal_segment)
fixed_design <- model.matrix(~ 0 + group, data = meta)
if (qr(fixed_design)$rank != 18L || ncol(fixed_design) != 18L) {
  stop("The 18-level fixed design is not full rank")
}

bp <- if (.Platform$OS.type == "unix" && workers > 1L) {
  MulticoreParam(workers = workers, progressbar = FALSE)
} else {
  SerialParam(progressbar = FALSE)
}

group_name <- function(condition, segment, state) {
  paste0("group", condition, "_", segment, "_", state)
}
delta <- function(segment, state) {
  paste0(group_name("SPF", segment, state), " - ", group_name("GF", segment, state))
}
did <- function(segment, state, reference = "Goblet") {
  paste0("(", delta(segment, state), ") - (", delta(segment, reference), ")")
}
average_expression <- function(expressions) {
  paste0("((", paste(expressions, collapse = ") + ("), ")) / ", length(expressions))
}

marginal_early <- average_expression(vapply(segments, did, character(1), state = "Early_enterocyte"))
marginal_ta <- average_expression(vapply(segments, did, character(1), state = "TA"))

basis_contrasts <- c(
  EFFECT_Goblet_cecum = delta("cecum", "Goblet"),
  EFFECT_Goblet_colon = delta("colon", "Goblet"),
  EFFECT_Goblet_ileum = delta("ileum", "Goblet"),
  MARGINAL_Early_vs_Goblet = marginal_early,
  MARGINAL_TA_vs_Goblet = marginal_ta,
  TRIPLE_Early_vs_Goblet_colon_vs_cecum = paste0("(", did("colon", "Early_enterocyte"), ") - (", did("cecum", "Early_enterocyte"), ")"),
  TRIPLE_Early_vs_Goblet_ileum_vs_cecum = paste0("(", did("ileum", "Early_enterocyte"), ") - (", did("cecum", "Early_enterocyte"), ")"),
  TRIPLE_TA_vs_Goblet_colon_vs_cecum = paste0("(", did("colon", "TA"), ") - (", did("cecum", "TA"), ")"),
  TRIPLE_TA_vs_Goblet_ileum_vs_cecum = paste0("(", did("ileum", "TA"), ") - (", did("cecum", "TA"), ")")
)

effect_contrasts <- unlist(lapply(segments, function(segment) {
  setNames(
    vapply(states, function(state) delta(segment, state), character(1)),
    paste("SPF_GF", segment, states, sep = "_")
  )
}))

did_contrasts <- unlist(lapply(segments, function(segment) {
  setNames(
    c(did(segment, "Early_enterocyte"), did(segment, "TA")),
    c(
      paste("DID_Early_vs_Goblet", segment, sep = "_"),
      paste("DID_TA_vs_Goblet", segment, sep = "_")
    )
  )
}))

L_basis <- makeContrastsDream(formula_full, meta, contrasts = basis_contrasts, nullOnError = FALSE)
L_effect <- makeContrastsDream(formula_full, meta, contrasts = effect_contrasts, nullOnError = FALSE)
L_did <- makeContrastsDream(formula_full, meta, contrasts = did_contrasts, nullOnError = FALSE)
if (qr(L_basis)$rank != ncol(L_basis)) stop("Basis contrast matrix is rank deficient")
if (qr(L_effect)$rank != ncol(L_effect)) stop("Effect contrast matrix is rank deficient")
if (qr(L_did)$rank != ncol(L_did)) stop("DID contrast matrix is rank deficient")

message("[condition-state] voomWithDreamWeights: ", length(genes), " genes, 54 samples")
vobj <- voomWithDreamWeights(y, formula_full, meta, plot = FALSE, BPPARAM = bp)

fit_dream <- function(L) {
  fit <- dream(vobj, formula_full, meta, L = L, ddf = "Kenward-Roger", BPPARAM = bp)
  variancePartition::eBayes(fit, robust = TRUE)
}

message("[condition-state] fitting primary decomposition")
fit_basis <- fit_dream(L_basis)
message("[condition-state] fitting segment-state effects")
fit_effect <- fit_dream(L_effect)
message("[condition-state] fitting within-segment state differences")
fit_did <- fit_dream(L_did)

top_table <- function(fit, coefs, test_name) {
  out <- variancePartition::topTable(fit, coef = coefs, number = Inf, sort.by = "none")
  out$gene <- rownames(out)
  out$test <- test_name
  rownames(out) <- NULL
  out
}

marginal_coefs <- c("MARGINAL_Early_vs_Goblet", "MARGINAL_TA_vs_Goblet")
triple_coefs <- c(
  "TRIPLE_Early_vs_Goblet_colon_vs_cecum",
  "TRIPLE_Early_vs_Goblet_ileum_vs_cecum",
  "TRIPLE_TA_vs_Goblet_colon_vs_cecum",
  "TRIPLE_TA_vs_Goblet_ileum_vs_cecum"
)
primary_coefs <- c(marginal_coefs, triple_coefs)

primary <- top_table(fit_basis, primary_coefs, "6-df condition x state across all segments")
primary$FDR_global <- p.adjust(primary$P.Value, method = "BH")
marginal <- top_table(fit_basis, marginal_coefs, "2-df marginal condition x state")
marginal$FDR_global <- p.adjust(marginal$P.Value, method = "BH")
triple <- top_table(fit_basis, triple_coefs, "4-df condition x segment x state")
triple$FDR_global <- p.adjust(triple$P.Value, method = "BH")

segment_omnibus <- do.call(rbind, lapply(segments, function(segment) {
  coefs <- c(
    paste("DID_Early_vs_Goblet", segment, sep = "_"),
    paste("DID_TA_vs_Goblet", segment, sep = "_")
  )
  out <- top_table(fit_did, coefs, "2-df condition x state within segment")
  # Multi-coefficient topTable includes coefficient columns whose names differ
  # by segment; the separate DID table retains those estimates.
  out <- out[, setdiff(names(out), coefs), drop = FALSE]
  out$segment <- segment
  out$FDR_within_segment <- p.adjust(out$P.Value, method = "BH")
  out
}))
segment_omnibus$FDR_global_gene_segment <- p.adjust(segment_omnibus$P.Value, method = "BH")
rownames(segment_omnibus) <- NULL

coefficient_df <- function(fit, coef_name, n) {
  if (is.matrix(fit$df.total)) return(fit$df.total[, coef_name])
  if (length(fit$df.total) == 1L) return(rep(fit$df.total, n))
  if (length(fit$df.total) == n) return(fit$df.total)
  stop("Unexpected df.total structure")
}

effect_table <- function(fit, coefs, kind) {
  genes_fit <- rownames(fit$coefficients)
  out <- lapply(coefs, function(coef_name) {
    beta <- fit$coefficients[, coef_name]
    se <- fit$stdev.unscaled[, coef_name] * sqrt(fit$s2.post)
    df_total <- coefficient_df(fit, coef_name, length(genes_fit))
    ci_multiplier <- qt(0.975, df = df_total)
    data.frame(
      gene = genes_fit, contrast = coef_name, effect_kind = kind,
      log2FC = beta, SE = se,
      CI_low = beta - ci_multiplier * se,
      CI_high = beta + ci_multiplier * se,
      t = fit$t[, coef_name], df_total = df_total,
      PValue = fit$p.value[, coef_name], stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, out)
  out$FDR_by_contrast <- ave(
    out$PValue, out$contrast,
    FUN = function(z) p.adjust(z, method = "BH")
  )
  out$FDR_global_all_contrasts <- p.adjust(out$PValue, method = "BH")
  rownames(out) <- NULL
  out
}

effects <- effect_table(fit_effect, names(effect_contrasts), "segment_state_SPF_minus_GF")
dids <- effect_table(fit_did, names(did_contrasts), "state_difference_in_condition_effect")

selection <- Reduce(
  function(x, y) merge(x, y, by = "gene", all = TRUE),
  list(
    primary[, c("gene", "P.Value", "FDR_global")],
    setNames(marginal[, c("gene", "P.Value", "FDR_global")], c("gene", "marginal_PValue", "marginal_FDR_global")),
    setNames(triple[, c("gene", "P.Value", "FDR_global")], c("gene", "triple_PValue", "triple_FDR_global")),
    aggregate(FDR_global_gene_segment ~ gene, segment_omnibus, min),
    aggregate(FDR_global_all_contrasts ~ gene, dids, min)
  )
)
names(selection)[names(selection) == "P.Value"] <- "primary_PValue"
names(selection)[names(selection) == "FDR_global"] <- "primary_FDR_global"
names(selection)[names(selection) == "FDR_global_gene_segment"] <- "minimum_segment_omnibus_FDR_global"
names(selection)[names(selection) == "FDR_global_all_contrasts"] <- "minimum_DID_FDR_global"
selection$primary_FDR05 <- selection$primary_FDR_global < 0.05
selection$localized_FDR05 <- selection$minimum_segment_omnibus_FDR_global < 0.05 &
  selection$minimum_DID_FDR_global < 0.05
selection$main_figure_candidate <- selection$primary_FDR05 & selection$localized_FDR05
selection <- selection[order(selection$primary_FDR_global, selection$primary_PValue), ]

qc <- data.frame(
  check = c(
    "assay_modality", "n_pseudobulk_samples", "n_animals", "samples_per_animal",
    "condition_segment_state_cell_min", "minimum_cell_count", "minimum_raw_library_size",
    "fixed_design_rank", "fixed_design_columns", "frozen_gene_universe",
    "genes_modeled", "basis_contrast_rank", "effect_contrast_rank", "did_contrast_rank",
    "primary_FDR05_genes", "marginal_FDR05_genes", "triple_FDR05_genes",
    "segment_omnibus_global_FDR05_events", "DID_global_FDR05_events",
    "main_figure_candidate_genes", "primary_missing_P", "minimum_KR_df"
  ),
  value = c(
    paste(unique(samples$assay_modality[keep]), collapse = ";"), nrow(meta),
    length(unique(meta$animal)), paste(unique(as.integer(table(meta$animal))), collapse = ";"),
    min(balance), min(meta$cell_count), min(meta$raw_library_size),
    qr(fixed_design)$rank, ncol(fixed_design), nrow(gene_registry), length(genes),
    qr(L_basis)$rank, qr(L_effect)$rank, qr(L_did)$rank,
    sum(primary$FDR_global < 0.05, na.rm = TRUE),
    sum(marginal$FDR_global < 0.05, na.rm = TRUE),
    sum(triple$FDR_global < 0.05, na.rm = TRUE),
    sum(segment_omnibus$FDR_global_gene_segment < 0.05, na.rm = TRUE),
    sum(dids$FDR_global_all_contrasts < 0.05, na.rm = TRUE),
    sum(selection$main_figure_candidate, na.rm = TRUE),
    sum(is.na(primary$P.Value)),
    min(fit_basis$df.total, fit_effect$df.total, fit_did$df.total, na.rm = TRUE)
  ),
  stringsAsFactors = FALSE
)

metadata <- data.frame(
  field = c(
    "analysis_id", "input_rds", "gene_universe", "analysis_version",
    "animal_column", "state_column",
    "states", "segments", "condition_reference", "effect_direction",
    "formula", "normalization", "primary_test", "marginal_test",
    "threeway_test", "segment_followup", "primary_multiple_testing",
    "workers", "max_genes", "timestamp_utc"
  ),
  value = c(
    "Figure4_condition_state_interaction_v1_0", input_rds, gene_file,
    ifelse(is.null(bundle$analysis_version), NA_character_, as.character(bundle$analysis_version)),
    animal_column, state_column,
    paste(states, collapse = ";"), paste(segments, collapse = ";"), "GF", "SPF minus GF",
    "expression ~ 0 + condition:segment:state + (1|animal) + (1|animal:segment)",
    "edgeR TMM within state; voomWithDreamWeights",
    "6-df: condition x state across all three segments",
    "2-df: equal-segment marginal condition x state",
    "4-df: condition x segment x state",
    "2-df condition x state within each segment",
    "BH across all genes for primary; separate pre-defined BH families for secondary tests",
    workers, ifelse(is.finite(max_genes), max_genes, "all"),
    format(Sys.time(), tz = "UTC", usetz = TRUE)
  ),
  stringsAsFactors = FALSE
)

write_tsv_gz(primary, file.path(output_dir, "condition_state_primary_6df_omnibus.tsv.gz"))
write_tsv_gz(marginal, file.path(output_dir, "condition_state_marginal_2df_omnibus.tsv.gz"))
write_tsv_gz(triple, file.path(output_dir, "condition_segment_state_4df_omnibus.tsv.gz"))
write_tsv_gz(segment_omnibus, file.path(output_dir, "condition_state_segment_2df_omnibus.tsv.gz"))
write_tsv_gz(effects, file.path(output_dir, "condition_state_segment_effects.tsv.gz"))
write_tsv_gz(dids, file.path(output_dir, "condition_state_pairwise_DID.tsv.gz"))
write_tsv(selection, file.path(output_dir, "condition_state_selection_audit.tsv"))
write_tsv(filter_audit, file.path(output_dir, "condition_state_expression_filter_audit.tsv"))
write_tsv(qc, file.path(output_dir, "condition_state_model_qc.tsv"))
write_tsv(metadata, file.path(output_dir, "condition_state_analysis_metadata.tsv"))
capture.output(sessionInfo(), file = file.path(output_dir, "condition_state_sessionInfo.txt"))
writeLines("complete", file.path(output_dir, "RUN_COMPLETE"))
message("[condition-state] complete: ", output_dir)
