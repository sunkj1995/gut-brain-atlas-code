#!/usr/bin/env Rscript
# Reuses the frozen v1.2.1 MAST ranking, contrast, seeds and fgsea settings.
options(stringsAsFactors = FALSE, warn = 1)
suppressPackageStartupMessages({library(data.table); library(fgsea); library(digest)})
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
setDTthreads(1L)
args <- commandArgs(TRUE)
if (length(args)!=3L) stop("Usage: GENESET_RDS OUTPUT_DIR BASELINE_PROJECT_ROOT")
geneset_file <- normalizePath(args[1], mustWork = TRUE)
out <- args[2]
project <- normalizePath(args[3],mustWork=TRUE)
all_file <- file.path(project, "31_mast_de/mast_primary_v1_2_1/02_primary_results/mast_primary_all_gene_results_v1_2_1.tsv.gz")
old_gsea <- file.path(project, "40_gsea_enrichment/mast_gsea_ora_v1_2_1/tables/MAST_ranked_GSEA_all_results_v1_2_1.tsv.gz")
dir.create(file.path(out, "checkpoints"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "tables"), recursive = TRUE, showWarnings = FALSE)
hashes <- data.table(role = c("frozen_MAST", "corrected_resource", "old_GSEA"), path = c(all_file, geneset_file, old_gsea))
hashes[, sha256 := vapply(path, digest, character(1), algo = "sha256", file = TRUE)]
fwrite(hashes, file.path(out, "input_hashes.tsv"), sep = "\t")
results <- fread(all_file)
bundle <- readRDS(geneset_file)
stopifnot(setequal(names(bundle$pathways), c("Hallmark", "Reactome", "GO_BP")))
stopifnot(bundle$minSize == 15L, bundle$maxSize == 500L,
          length(unique(unlist(bundle$pathways$Reactome))) > 5000L,
          length(unique(unlist(bundle$pathways$GO_BP))) > 10000L)
registry <- unique(results[, .(mast_unit_id, analysis_unit_v1_2_1, compartment, tissue_or_region,
                               assay_modality, celltype_major_v1_2_1, analysis_label_v1_2_1)])
setorder(registry, mast_unit_id)
registry[, unit_index := seq_len(.N)]
stopifnot(nrow(registry) == 184L, !anyDuplicated(results, by = c("mast_unit_id", "gene")))
fwrite(registry, file.path(out, "frozen_184_unit_registry.tsv"), sep = "\t")
resource_hash <- hashes[role == "corrected_resource", sha256]
run_unit <- function(uid) {
  cp <- file.path(out, "checkpoints", paste0(uid, ".rds"))
  if (file.exists(cp)) {
    saved <- readRDS(cp)
    if (identical(saved$resource_hash, resource_hash) && identical(saved$status, "complete")) return(saved)
  }
  tryCatch({
    z <- results[mast_unit_id == uid]
    meta <- registry[mast_unit_id == uid]
    raw_rank <- sign(z$mast_effect_log2_GF_vs_SPF) * (-log10(pmax(z$p_value, 1e-300)))
    rank_stat <- raw_rank + z$mast_effect_log2_GF_vs_SPF * 1e-7
    names(rank_stat) <- z$gene
    rank_stat <- sort(rank_stat, decreasing = TRUE)
    stopifnot(all(is.finite(rank_stat)), !anyDuplicated(names(rank_stat)))
    res <- lapply(seq_along(bundle$pathways), function(di) {
      db <- names(bundle$pathways)[di]
      # Explicit original order is essential for seed equivalence.
      di <- match(db, c("Hallmark", "Reactome", "GO_BP"))
      set.seed(20260820L + meta$unit_index[[1L]] * 10L + di)
      fg <- as.data.table(fgseaMultilevel(bundle$pathways[[db]], rank_stat,
            minSize = 15L, maxSize = 500L, eps = 0, nPermSimple = 10000L, nproc = 1L))
      fg[, leadingEdge := vapply(leadingEdge, paste, collapse = ";", FUN.VALUE = character(1L))]
      fg[, `:=`(mast_unit_id = uid, database = db,
        enrichment_direction = fifelse(NES > 0, "GF_enriched", "SPF_enriched"),
        GSEA_FDR_lt_0_10 = !is.na(padj) & padj < .10,
        GSEA_FDR_lt_0_05 = !is.na(padj) & padj < .05,
        rank_seed = 20260820L + meta$unit_index[[1L]] * 10L + di)]
      fg
    })
    payload <- list(status = "complete", mast_unit_id = uid, resource_hash = resource_hash,
       rank_hash = digest(rank_stat, algo = "sha256"), rank_genes = length(rank_stat),
       gsea = rbindlist(res, fill = TRUE))
    saveRDS(payload, cp, compress = "gzip")
    cat(format(Sys.time()), uid, "complete", nrow(payload$gsea), "tests\n")
    payload
  }, error = function(e) list(status = "failed", mast_unit_id = uid, error = conditionMessage(e)))
}
workers <- as.integer(Sys.getenv("ATLAS_WORKERS", "4"))
cat(format(Sys.time()), "starting", nrow(registry), "units", workers, "workers\n")
payloads <- parallel::mclapply(registry$mast_unit_id, run_unit, mc.cores = workers,
                              mc.preschedule = FALSE, mc.set.seed = FALSE)
status <- rbindlist(lapply(payloads, function(x) data.table(mast_unit_id = x$mast_unit_id,
  status = x$status, error = if (is.null(x$error)) "" else x$error)))
fwrite(status, file.path(out, "unit_run_status.tsv"), sep = "\t")
stopifnot(all(status$status == "complete"))
gsea <- rbindlist(lapply(payloads, `[[`, "gsea"))
gsea <- registry[gsea, on = "mast_unit_id"]
gsea[, p_adj_BH_global := p.adjust(pval, "BH")]
gsea[, abs_nes := abs(NES)]
setorder(gsea, mast_unit_id, database, padj, -abs_nes)
gsea[, abs_nes := NULL]
fwrite(gsea, file.path(out, "tables/MAST_ranked_GSEA_all184_corrected.tsv.gz"), sep = "\t")
fwrite(gsea[GSEA_FDR_lt_0_10 == TRUE], file.path(out, "tables/MAST_ranked_GSEA_significant184_corrected.tsv.gz"), sep = "\t")
fwrite(rbindlist(lapply(payloads, function(x) data.table(mast_unit_id=x$mast_unit_id,
   rank_genes=x$rank_genes, rank_sha256=x$rank_hash))), file.path(out, "rank_vector_hashes.tsv"), sep="\t")
old <- fread(old_gsea)
cmp <- merge(old[, .(mast_unit_id, database, pathway, old_NES=NES, old_padj=padj, old_size=size)],
             gsea[, .(mast_unit_id, database, pathway, new_NES=NES, new_padj=padj, new_size=size)],
             by=c("mast_unit_id","database","pathway"), all=TRUE)
fwrite(cmp, file.path(out, "tables/old_vs_corrected_GSEA184.tsv.gz"), sep="\t")
fwrite(gsea[, .(tests=.N, significant=sum(GSEA_FDR_lt_0_10), units=uniqueN(mast_unit_id),
      missing_pval=sum(is.na(pval))), by=database], file.path(out,"tables/database_summary.tsv"), sep="\t")
fwrite(gsea[!is.finite(NES)], file.path(out,"tables/unestimable_pathway_tests.tsv"),sep="\t")
checks <- data.table(check=c("all184", "size15_500", "unique_unit_db_pathway", "finite_NES_or_explicit_unestimable", "FDR10_exact"),
  pass=c(uniqueN(gsea$mast_unit_id)==184L, all(gsea$size>=15 & gsea$size<=500),
      !anyDuplicated(gsea,by=c("mast_unit_id","database","pathway")), all(is.finite(gsea$NES) | (is.na(gsea$NES)&is.na(gsea$pval)&is.na(gsea$padj)&!gsea$GSEA_FDR_lt_0_10)),
      all(gsea$GSEA_FDR_lt_0_10==(!is.na(gsea$padj)&gsea$padj<.1))))
fwrite(checks,file.path(out,"validation.tsv"),sep="\t")
stopifnot(all(checks$pass))
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
writeLines(format(Sys.time()),file.path(out,"COMPLETE"))
cat(format(Sys.time()),"COMPLETE",nrow(gsea),"pathway-unit tests\n")
