#!/usr/bin/env Rscript
# Refit the submitted 119 brain-state KEGG analysis from the released mouse MAST table.
suppressPackageStartupMessages({library(data.table); library(fgsea)})
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L) stop("Usage: Rscript rna_pathways.R WORK_DIR")
root <- file.path(normalizePath(args[1],mustWork=TRUE),"transcriptome_rerun")
ref <- file.path(root,"reference")
out <- file.path(root,"refit")
dir.create(out,showWarnings=FALSE)
emit <- function(x,name) fwrite(x,file.path(out,name),sep="\t",na="NA")
units <- fread(file.path(root,"results/frozen_brain_units.tsv"))
mast <- fread(file.path(root,"results/frozen_MAST_SPF_minus_GF_ranks.tsv.gz"))
pathmeta <- fread(file.path(ref,"kegg_mouse_metabolic_pathways.tsv"))
members <- fread(file.path(ref,"kegg_mouse_metabolic_gene_membership.tsv"))
stopifnot(nrow(units)==119L, nrow(pathmeta)==86L, !anyDuplicated(mast,by=c("mast_unit_id","gene")))
mast[,effect_SPF_minus_GF:=-mast_effect_log2_GF_vs_SPF]
published_rank <- mast$rank_stat
mast[,rank_stat:=sign(effect_SPF_minus_GF)*qnorm(pmax(pmin(p_value/2,.499999),1e-300),lower.tail=FALSE)+1e-5*effect_SPF_minus_GF]
stopifnot(max(abs(published_rank-mast$rank_stat))<1e-8)
gene_sets<-lapply(split(members$gene,members$pathway_id),unique)
cov<-merge(units,mast[,.(ranked_genes=.N,kegg_metabolic_genes=sum(gene%chin%members$gene)),by=mast_unit_id],by="mast_unit_id")
emit(cov,"unit_gene_coverage.tsv")
overlap<-rbindlist(lapply(units$mast_unit_id,function(id) data.table(mast_unit_id=id,pathway_id=names(gene_sets),overlap=vapply(gene_sets,function(g)sum(g%chin%mast[mast_unit_id==id,gene]),integer(1)))))
overlap[,eligible:=overlap>=10L & overlap<=500L]
emit(merge(overlap,pathmeta,by="pathway_id"),"unit_pathway_gene_coverage.tsv")
setorder(units,mast_unit_id)
parts<-vector("list",nrow(units))
warning_records<-list()
for(i in seq_len(nrow(units))) {
 id<-units$mast_unit_id[i]
 x<-mast[mast_unit_id==id]
 setorder(x,-rank_stat,gene)
 ranks<-setNames(x$rank_stat,x$gene)
 set.seed(20260928L+i)
 captured<-character()
 z<-withCallingHandlers(fgseaMultilevel(pathways=gene_sets,stats=ranks,minSize=10L,maxSize=500L,
  eps=1e-10,nPermSimple=2000L,scoreType="std",nproc=1L),warning=function(w) {
   captured<<-c(captured,conditionMessage(w));invokeRestart("muffleWarning")
  })
 z[,mast_unit_id:=id]
 z[,leadingEdge:=vapply(leadingEdge,paste,collapse=";",FUN.VALUE=character(1))]
 z[,padj_within_unit:=p.adjust(pval,method="BH")]
 attr(z,"captured_warnings")<-captured
 warning_records[[i]]<-data.table(mast_unit_id=rep(id,length(captured)),warning=captured)
 parts[[i]]<-z
 message(i,"/",nrow(units)," ",id," tests=",nrow(z)," FDR05=",sum(z$padj_within_unit<.05,na.rm=TRUE))
}
emit(rbindlist(warning_records,fill=TRUE),"fgsea_warnings.tsv")
res<-rbindlist(parts,fill=TRUE)
setnames(res,"pathway","pathway_id")
res[,padj_global:=p.adjust(pval,method="BH")]
res[,direction:=fifelse(NES>0,"SPF_higher","GF_higher")]
res<-merge(merge(res,pathmeta,by="pathway_id"),units,by="mast_unit_id")
stopifnot(uniqueN(res,by=c("mast_unit_id","pathway_id"))==nrow(res),all(is.finite(res$NES)),all(is.finite(res$pval)))
emit(res,"KEGG_metabolic_fgsea_all119units.tsv.gz")
emit(res[padj_within_unit<.05],"KEGG_metabolic_fgsea_within_unit_FDR05.tsv")
emit(res[padj_global<.05],"KEGG_metabolic_fgsea_global_FDR05.tsv")
emit(res[,.(tests=.N,FDR05_within_unit=sum(padj_within_unit<.05),FDR05_global=sum(padj_global<.05)),by=.(tissue_or_region,assay_modality)],"fgsea_summary_by_region_modality.tsv")
