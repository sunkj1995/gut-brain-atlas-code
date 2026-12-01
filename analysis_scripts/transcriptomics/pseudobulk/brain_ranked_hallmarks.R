library(data.table)
library(fgsea)
args_root <- commandArgs(TRUE)
if (length(args_root) != 1L) stop("Supply the prepared analysis project root")
root <- normalizePath(args_root[1], mustWork=TRUE)
data <- file.path(root, "data")
setDTthreads(4)
set.seed(20260926)
files <- file.path(data, paste0("pseudobulk_all_gene_", c("scRNA_brain_non_neuronal", "snRNA_brain_neuronal"), "_v1_2_2.tsv.gz"))
x <- rbindlist(lapply(files, fread))
cat("INPUT", nrow(x), "rows\n"); print(names(x))
stopifnot(nrow(x)==1178855L, uniqueN(x$mast_unit_id)==119L,
          !anyDuplicated(x[, .(mast_unit_id,gene)]), all(is.finite(x$p_value)))
coverage <- fread(file.path(data, "current_v8_frozen157_analysis_coverage.tsv"))
brain_ids <- coverage[compartment=="brain", mast_unit_id]
stopifnot(setequal(x$mast_unit_id, brain_ids))
x[, log2FC_SPF_vs_GF := -log2FC_GF_vs_SPF]
x[, rank_SPF_vs_GF := -signed_rank_statistic]
x[, q_arm := p.adjust(p_value, "BH"), by=analysis_arm]
x[, q_all_brain := p.adjust(p_value, "BH")]
stopifnot(max(abs(x$rank_SPF_vs_GF + sign(x$log2FC_GF_vs_SPF)*sqrt(x$QLF)),na.rm=TRUE)<1e-7)
summ <- x[, .(n_tested=.N, n_FDR10=sum(FDR<.1), n_FDR05=sum(FDR<.05),
              n_arm_FDR10=sum(q_arm<.1), n_allbrain_FDR10=sum(q_all_brain<.1),
              n_GF_FDR10=sum(FDR<.1 & log2FC_SPF_vs_GF<0),
              n_SPF_FDR10=sum(FDR<.1 & log2FC_SPF_vs_GF>0),
              n_FDR10_absFC05=sum(FDR<.1 & abs(log2FC_SPF_vs_GF)>.5)),
          by=.(mast_unit_id, analysis_arm, tissue_or_region, assay_modality,
               celltype_major_v1_2_1, analysis_label_v1_2_1)]
fwrite(summ, file.path(data, "brain_PB_119_context_summary.tsv"), sep="\t")
fwrite(x[FDR<.1 | q_arm<.1], file.path(data, "brain_PB_supported_gene_contexts.tsv"), sep="\t")
fwrite(x[, .(mast_unit_id,gene,p_value,FDR,q_arm,q_all_brain,log2FC_SPF_vs_GF,rank_SPF_vs_GF)],
       file.path(data, "brain_PB_complete_reanalysis.tsv.gz"), sep="\t")
genes <- x[FDR<.1, .(n_contexts=.N, n_regions=uniqueN(tissue_or_region),
                   regions=paste(sort(unique(tissue_or_region)),collapse=";"),
                   n_SPF=sum(log2FC_SPF_vs_GF>0),n_GF=sum(log2FC_SPF_vs_GF<0),
                   min_q_arm=min(q_arm)),by=.(analysis_arm,gene)]
fwrite(genes, file.path(data,"brain_PB_gene_recurrence.tsv"),sep="\t")
targets <- c("Ahr","Arnt","Ahrr","Cyp1a1","Cyp1b1","Socs2","Slc22a8","Slc22a6","Slc22a4","Ptpn1")
fwrite(x[gene %in% targets], file.path(data,"brain_literature_target_gene_estimates.tsv"),sep="\t")
mh <- as.data.table(readRDS(file.path(data,"msigdb.2026.1.Mm.MH.rds")))
members <- unique(mh[,.(pathway=gs_name,gene=db_gene_symbol,db_version)])
stopifnot(uniqueN(members$pathway)==50L)
fwrite(members,file.path(data,"Hallmark_50_mouse_gene_membership.tsv"),sep="\t")
pathways <- split(members$gene, members$pathway)
units <- sort(unique(x$mast_unit_id))
out <- vector("list",length(units))
diagnostics <- vector("list",length(units))
for(i in seq_along(units)) {
  unit <- units[i]
  d <- x[mast_unit_id==unit][order(-rank_SPF_vs_GF,gene)]
  ranks <- setNames(d$rank_SPF_vs_GF,d$gene)
  warnings <- character()
  g <- withCallingHandlers(fgseaMultilevel(pathways, ranks, minSize=15,maxSize=500,
                 eps=1e-10,nPermSimple=10000,nproc=1),warning=function(w) {
                   warnings <<- c(warnings,conditionMessage(w)); invokeRestart("muffleWarning")
                 })
  g[, mast_unit_id:=unit]
  g[, leadingEdge:=vapply(leadingEdge,paste,collapse=";",FUN.VALUE=character(1))]
  out[[i]] <- g
  diagnostics[[i]] <- data.table(mast_unit_id=unit,n_ranked=length(ranks),
        n_ties=sum(duplicated(ranks)),n_pathways=nrow(g),warnings=paste(unique(warnings),collapse=" | "))
  if(i %% 10==0) {cat(i,"/",length(units),"\n");flush.console()}
}
g <- merge(rbindlist(out),summ[,.(mast_unit_id,analysis_arm,tissue_or_region,
             assay_modality,celltype_major_v1_2_1,analysis_label_v1_2_1)],by="mast_unit_id")
setnames(g,"padj","q_within_context")
g[, q_arm:=p.adjust(pval,"BH"),by=analysis_arm]
g[, q_all_brain:=p.adjust(pval,"BH")]
fwrite(g,file.path(data,"brain_PB_Hallmark_all_tests.tsv"),sep="\t")
fwrite(rbindlist(diagnostics),file.path(root,"audit","GSEA_diagnostics.tsv"),sep="\t")
fwrite(g[,.(n_tested=.N,n_arm_FDR10=sum(q_arm<.1,na.rm=TRUE),
             n_allbrain_FDR10=sum(q_all_brain<.1,na.rm=TRUE),
             n_SPF=sum(q_arm<.1 & NES>0,na.rm=TRUE),n_GF=sum(q_arm<.1 & NES<0,na.rm=TRUE)),
         by=.(analysis_arm,pathway)],file.path(data,"brain_PB_Hallmark_recurrence.tsv"),sep="\t")
capture.output(sessionInfo(),file=file.path(root,"audit","brain_R_sessionInfo.txt"))
cat("COMPLETE\n")
