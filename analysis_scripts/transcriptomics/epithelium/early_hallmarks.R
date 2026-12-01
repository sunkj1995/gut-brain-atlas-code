#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(fgsea)
  library(limma)
  library(msigdbr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript SCRIPT EARLY_DREAM_EFFECTS PSEUDOBULK_BUNDLE OUTPUT_DIR")
}
effects_file <- normalizePath(args[[1L]], mustWork = TRUE)
bundle_file <- normalizePath(args[[2L]], mustWork = TRUE)
output_dir <- args[[3L]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

write_tsv <- function(x, filename) {
  fwrite(x, file.path(output_dir, filename), sep = "\t", quote = FALSE, na = "NA")
}

is_technical <- function(gene) {
  grepl("^(mt-|Rpl|Rps|Hba-|Hbb-)", gene)
}

hallmark <- as.data.table(msigdbr(
  db_species = "MM", species = "Mus musculus", collection = "MH"
))
if (!all(c("gs_name", "gene_symbol") %in% names(hallmark))) {
  stop("Unexpected msigdbr columns")
}
hallmark <- unique(hallmark[, .(pathway = gs_name, gene = gene_symbol)])
pathways <- split(hallmark$gene, hallmark$pathway)
registry <- hallmark[, .(n_genes = uniqueN(gene)), by = pathway]
setorder(registry, pathway)
registry[, display_order := .I]
if (nrow(registry) != 50L) stop("Expected 50 native-mouse Hallmark sets")
write_tsv(hallmark, "Figure4E3_Hallmark_MSigDB_2026_1_Mm_membership.tsv")
write_tsv(registry, "Figure4E3_Hallmark_MSigDB_2026_1_Mm_registry.tsv")

effects <- fread(effects_file)
contrasts <- c("SPF_GF_cecum", "SPF_GF_colon", "SPF_GF_ileum")
rankings <- effects[
  state == "Early_enterocyte" & contrast %chin% contrasts &
    is.finite(t) & !is_technical(gene)
]
if (uniqueN(rankings$contrast) != 3L || any(rankings[, .N, by = contrast]$N < 15000L)) {
  stop("Unexpected Early-enterocyte dream rankings")
}
gsea_rows <- vector("list", length(contrasts))
for (i in seq_along(contrasts)) {
  contrast_name <- contrasts[[i]]
  ranked <- rankings[contrast == contrast_name]
  stats <- ranked$t
  names(stats) <- ranked$gene
  stats <- sort(stats, decreasing = TRUE)
  set.seed(20260913L + i)
  fg <- as.data.table(fgseaMultilevel(
    pathways = pathways,
    stats = stats,
    minSize = 15L,
    maxSize = 500L,
    eps = 1e-10,
    scoreType = "std",
    nproc = 4L
  ))
  fg[, leadingEdge := vapply(
    leadingEdge, paste, collapse = ";", FUN.VALUE = character(1L)
  )]
  fg[, `:=`(
    contrast = contrast_name,
    segment = sub("SPF_GF_", "", contrast_name, fixed = TRUE)
  )]
  gsea_rows[[i]] <- fg
}
gsea <- rbindlist(gsea_rows)
gsea <- merge(registry, gsea, by = "pathway", all.y = TRUE)
gsea[, FDR_global_150 := p.adjust(pval, "BH")]
gsea[, FDR_within_segment := p.adjust(pval, "BH"), by = segment]
gsea[, `:=`(
  direction = fifelse(NES > 0, "SPF higher", "GF higher"),
  segment_order = match(segment, c("cecum", "colon", "ileum")),
  abs_NES = abs(NES)
)]
setorder(gsea, segment_order, FDR_global_150, -abs_NES)
gsea[, c("segment_order", "abs_NES") := NULL]
write_tsv(gsea, "Figure4E3_Early_Hallmark_ranked_GSEA_all_segments.tsv")
write_tsv(gsea[segment == "cecum"], "Figure4E3_cecum_Early_Hallmark_ranked_GSEA.tsv")
ranked_cecum <- rankings[contrast == "SPF_GF_cecum"][order(-t, gene)]
ranked_cecum[, rank := .I]
write_tsv(
  ranked_cecum[, .(gene, log2FC, SE, CI_low, CI_high, t, df_total, PValue,
                    FDR_within_state_contrast, FDR_global_by_contrast, rank)],
  "Figure4E3_cecum_Early_full_dream_ranking.tsv.gz"
)

bundle <- readRDS(bundle_file)
if (!all(c("counts", "samples") %in% names(bundle))) stop("Bundle lacks counts/samples")
counts <- bundle$counts
samples <- as.data.table(bundle$samples)
sample_col <- intersect(c("pb_sample_id", "sample_id"), names(samples))[[1L]]
animal_col <- intersect(c("canonical_animal_id", "animal_id"), names(samples))[[1L]]
state_col <- intersect(c("analysis_label_v1_2_1", "celltype_final"), names(samples))[[1L]]
segment_col <- intersect(c("tissue_or_region", "segment"), names(samples))[[1L]]
samples[, `:=`(
  pb_sample = as.character(get(sample_col)),
  animal = as.character(get(animal_col)),
  state = gsub(" ", "_", get(state_col), fixed = TRUE),
  segment = tolower(get(segment_col)),
  condition = factor(condition, levels = c("GF", "SPF"))
)]
if (!identical(colnames(counts), samples$pb_sample)) stop("Count/sample order mismatch")
meta <- copy(samples[state == "Early_enterocyte" & segment %chin% c("cecum", "colon", "ileum")])
setorder(meta, segment, condition, animal)
if (nrow(meta) != 18L || uniqueN(meta$animal) != 6L ||
    any(meta[, .N, by = .(segment, condition)]$N != 3L)) {
  stop("Expected balanced 18-sample Early-enterocyte design")
}

state_counts <- counts[, match(meta$pb_sample, colnames(counts)), drop = FALSE]
colnames(state_counts) <- meta$pb_sample
y <- DGEList(counts = state_counts)
keep <- filterByExpr(y, group = interaction(meta$condition, meta$segment), min.count = 10)
keep <- keep & !is_technical(rownames(y))
y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
log_cpm <- cpm(y, log = TRUE, prior.count = 0.5)

scores <- matrix(
  NA_real_, nrow = nrow(registry), ncol = nrow(meta),
  dimnames = list(registry$pathway, meta$pb_sample)
)
score_audit <- vector("list", nrow(registry))
for (i in seq_len(nrow(registry))) {
  pathway <- registry$pathway[[i]]
  genes <- intersect(pathways[[pathway]], rownames(log_cpm))
  z <- log_cpm[genes, , drop = FALSE]
  gene_sd <- apply(z, 1L, sd)
  z <- z[is.finite(gene_sd) & gene_sd > 0, , drop = FALSE]
  if (nrow(z) < 15L) next
  scores[pathway, ] <- colMeans(t(scale(t(z))))
  score_audit[[i]] <- data.table(
    pathway = pathway,
    requested_gene_n = length(pathways[[pathway]]),
    scored_gene_n = nrow(z),
    scored_genes = paste(rownames(z), collapse = ";")
  )
}
scores <- scores[rowSums(is.finite(scores)) == ncol(scores), , drop = FALSE]
if (nrow(scores) != 50L) stop("Not all 50 Hallmark sets were scoreable")

model_meta <- as.data.frame(meta[, .(animal, condition, segment)])
model_meta$segment <- factor(model_meta$segment, levels = c("cecum", "colon", "ileum"))
design <- model.matrix(~ condition * segment, model_meta)
colnames(design) <- make.names(colnames(design))
corfit <- duplicateCorrelation(scores, design, block = model_meta$animal)
fit <- lmFit(scores, design, block = model_meta$animal, correlation = corfit$consensus)
contrasts <- makeContrasts(
  SPF_GF_cecum = conditionSPF,
  SPF_GF_colon = conditionSPF + conditionSPF.segmentcolon,
  SPF_GF_ileum = conditionSPF + conditionSPF.segmentileum,
  levels = design
)
cfit <- eBayes(contrasts.fit(fit, contrasts), robust = TRUE)
effect_rows <- lapply(colnames(contrasts), function(contrast_name) {
  tab <- as.data.table(topTable(
    cfit, coef = contrast_name, number = Inf, sort.by = "none", confint = TRUE
  ), keep.rownames = "pathway")
  tab[, .(
    pathway,
    contrast = contrast_name,
    segment = sub("SPF_GF_", "", contrast_name, fixed = TRUE),
    effect_SPF_minus_GF = logFC,
    CI_low = CI.L,
    CI_high = CI.R,
    t,
    PValue = P.Value
  )]
})
score_effects <- rbindlist(effect_rows)
score_effects[, FDR_global_150 := p.adjust(PValue, "BH")]
score_effects[, FDR_within_segment := p.adjust(PValue, "BH"), by = segment]

score_long <- as.data.table(as.table(scores))
setnames(score_long, c("pathway", "pb_sample", "program_score"))
score_long <- merge(
  score_long,
  meta[, .(pb_sample, animal, condition, segment)],
  by = "pb_sample",
  all.x = TRUE
)
cecum_gsea <- gsea[segment == "cecum", .(
  pathway, GSEA_NES = NES, GSEA_FDR_global_150 = FDR_global_150
)]
score_effects <- merge(score_effects, cecum_gsea, by = "pathway", all.x = TRUE)
score_effects[, formal_animal_program_support :=
  segment == "cecum" & GSEA_FDR_global_150 < 0.05 &
  FDR_global_150 < 0.05 & sign(effect_SPF_minus_GF) == sign(GSEA_NES)
]

write_tsv(score_long, "Figure4E4_Early_Hallmark_animal_program_scores.tsv.gz")
write_tsv(score_effects, "Figure4E4_Early_Hallmark_program_effects.tsv")
write_tsv(rbindlist(score_audit), "Figure4E4_Early_Hallmark_score_audit.tsv")
write_tsv(data.table(
  field = c(
    "ranking_source", "ranking_model", "ranked_genes_cecum", "gene_sets",
    "GSEA_test", "GSEA_multiple_testing", "program_score",
    "score_model", "score_multiple_testing", "technical_gene_exclusion",
    "animals", "duplicate_correlation"
  ),
  value = c(
    effects_file,
    "Early-only animal pseudobulk dream: expression ~ condition * segment + (1 | animal)",
    rankings[contrast == "SPF_GF_cecum", .N],
    "50 native-mouse Hallmark sets; MSigDB 2026.1.Mm via msigdbr 26.1.0",
    "fgseaMultilevel; minSize=15; maxSize=500; eps=1e-10",
    "BH across 50 Hallmarks x 3 Early-enterocyte segments (150 tests)",
    "mean gene-wise z score across all expressed genes in each fixed Hallmark",
    "limma score ~ condition * segment; block=animal; duplicateCorrelation",
    "BH across 50 Hallmarks x 3 segments (150 tests)",
    "^(mt-|Rpl|Rps|Hba-|Hbb-)",
    "3 GF and 3 SPF animals; each contributes all three segments",
    corfit$consensus
  )
), "Figure4E_Hallmark_analysis_metadata.tsv")
capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo.txt"))
writeLines("complete", file.path(output_dir, "RUN_COMPLETE"))
