# Reuse the actual corrected v16 gene-set resource and original 184-unit index.
# This file defines the function; the Python entrypoint supplies inputs in memory.
suppressPackageStartupMessages({library(data.table);library(fgsea);library(digest)})
setDTthreads(1L)
run_M239_gsea <- function(z,bundle,label) {
  stopifnot(!anyDuplicated(z$gene),bundle$minSize==15L,bundle$maxSize==500L)
  rank_stat <- sign(z$mast_effect_log2_GF_vs_SPF)*(-log10(pmax(z$p_value,1e-300))) + z$mast_effect_log2_GF_vs_SPF*1e-7
  names(rank_stat) <- z$gene
  rank_stat <- sort(rank_stat,decreasing=TRUE)
  stopifnot(all(is.finite(rank_stat)),!anyDuplicated(names(rank_stat)))
  fwrite(data.table(gene=names(rank_stat),rank_stat=unname(rank_stat)),paste0(label,"_rank_vector.tsv"),sep="\t")
  message(label," GSEA start: ",length(rank_stat)," genes")
  outputs <- lapply(c("Hallmark","Reactome","GO_BP"),function(db) {
    di <- match(db,c("Hallmark","Reactome","GO_BP"))
    seed <- 20260820L+108L*10L+di
    set.seed(seed)
    fg <- as.data.table(fgseaMultilevel(bundle$pathways[[db]],rank_stat,minSize=15L,maxSize=500L,
                                      eps=0,nPermSimple=10000L,nproc=1L))
    fg[,leadingEdge:=vapply(leadingEdge,paste,collapse=";",FUN.VALUE=character(1))]
    fg[,`:=`(mast_unit_id="M239",database=db,analysis_revision=label,rank_seed=seed,
             enrichment_direction=fifelse(NES>0,"GF_enriched","SPF_enriched"),
             NES_SPF_minus_GF=-NES,GSEA_FDR_lt_0_10=!is.na(padj)&padj<0.10,
             GSEA_FDR_lt_0_05=!is.na(padj)&padj<0.05)]
    fg
  })
  x <- rbindlist(outputs,fill=TRUE)
  fwrite(x,paste0(label,"_all_pathway_results.tsv.gz"),sep="\t",na="NA")
  fwrite(x[,.(tests=.N,finite=sum(is.finite(NES)&is.finite(pval)&is.finite(padj)),significant_FDR10=sum(GSEA_FDR_lt_0_10)),by=database],
         paste0(label,"_GSEA_summary.tsv"),sep="\t")
  message(label," GSEA complete: ",sum(x$GSEA_FDR_lt_0_10)," supported pathways")
  invisible(x)
}

if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  if (length(args)!=3L) stop("Usage: MAST_GENE_RESULTS_TSV GENE_SET_RDS OUTPUT_DIR")
  z <- fread(args[1]); bundle <- readRDS(args[2])
  dir.create(args[3], recursive=TRUE,showWarnings=FALSE)
  setwd(args[3]); run_M239_gsea(z,bundle,"revised_exclude_Cga84")
}
