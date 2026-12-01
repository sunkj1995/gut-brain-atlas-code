#!/usr/bin/env Rscript
# Reuses the original scope157 Ward.D2 algorithm; no new biological model.
suppressPackageStartupMessages(library(data.table))
options(warn=1)
args <- commandArgs(TRUE)
if (length(args)!=3L) stop("Usage: FULL_GSEA_TSV REGISTRY157_TSV OUTPUT_DIR")
gsea_input <- args[1]; u <- fread(args[2]); out <- args[3]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
stopifnot(nrow(u)==157L, uniqueN(u$mast_unit_id)==157L,
          all(u[celltype_major_v1_2_1=="Neuron",assay_modality]=="snRNA"),
          all(u[celltype_major_v1_2_1!="Neuron",assay_modality]=="scRNA"))
g <- fread(gsea_input)[mast_unit_id %chin% u$mast_unit_id]
stopifnot(uniqueN(g$mast_unit_id)==157L)
g[, signed_NES_SPF_minus_GF := -NES]
g[, p_adj_BH_scope157 := p.adjust(pval,"BH")]
fwrite(g,file.path(out,"MAST_ranked_GSEA_scope157_corrected.tsv.gz"),sep="\t")
ps <- g[, .(significant_pathways_FDR10=sum(GSEA_FDR_lt_0_10),
             significant_pathways_FDR05=sum(GSEA_FDR_lt_0_05),
             GF_enriched_pathways_FDR10=sum(GSEA_FDR_lt_0_10 & NES>0),
             SPF_enriched_pathways_FDR10=sum(GSEA_FDR_lt_0_10 & NES<0),
             maximum_abs_NES=max(abs(NES),na.rm=TRUE),median_abs_NES=median(abs(NES),na.rm=TRUE)),by=mast_unit_id]
for (v in setdiff(names(ps),"mast_unit_id")) u[, (v):=ps[[v]][match(mast_unit_id,ps$mast_unit_id)]]
zsafe <- function(x) {if (sd(x)==0) rep(0,length(x)) else as.numeric(scale(x))}
u[, DEG_fraction:=DE_genes/genes_tested]
u[, transcriptomic_response_priority_score:=.35*zsafe(log1p(DE_genes))+.15*zsafe(DEG_fraction)+
     .30*zsafe(log1p(significant_pathways_FDR10))+.20*zsafe(maximum_abs_NES)]
setorder(u,-transcriptomic_response_priority_score,-DE_genes,mast_unit_id)
u[, transcriptomic_priority_rank:=seq_len(.N)]
rec <- g[GSEA_FDR_lt_0_10==TRUE,.(units=uniqueN(mast_unit_id)),by=.(database,pathway)]
selected <- rec[units>=2L][order(database,-units,pathway)][,head(.SD,250L),by=database]
ms <- merge(g,selected[,.(database,pathway)],by=c("database","pathway"))
ms[, `:=`(feature=paste(database,pathway,sep="::"),value=fifelse(GSEA_FDR_lt_0_10,NES,0))]
matdt <- dcast(ms,mast_unit_id~feature,value.var="value",fill=0)
matdt <- matdt[match(u$mast_unit_id,mast_unit_id)]
stopifnot(!anyNA(matdt$mast_unit_id))
mat <- as.matrix(matdt[,!"mast_unit_id"])
rownames(mat)<-matdt$mast_unit_id
active<-rowSums(abs(mat))>0
scaled<-t(scale(t(mat[active,,drop=FALSE])))
scaled[!is.finite(scaled)]<-0
hc<-hclust(dist(scaled),method="ward.D2")
k<-max(2L,min(12L,round(sqrt(sum(active)/2))))
cluster<-cutree(hc,k=k)
u[, old_CRM:=CRM]
u[, CRM:=NA_character_]
u[match(names(cluster),mast_unit_id),CRM:=sprintf("CRM%02d",cluster)]
u[, response_module:=fifelse(is.na(CRM),"No recurrent signal",CRM)]
u[, lineage_group:=fcase(
 celltype_major_v1_2_1=="Neuron","Neuron",
 celltype_major_v1_2_1=="OPC/Oligodendrocyte","Oligodendroglial",
 celltype_major_v1_2_1 %chin% c("Astrocyte","Ependymal"),"Astro/Epend",
 celltype_major_v1_2_1 %chin% c("Microglia","Monocyte/Macrophage/DC","Neutrophil"),"Microglia/Myeloid",
 celltype_major_v1_2_1 %chin% c("Endothelial","Fibroblast"),"Vascular/Stromal",
 celltype_major_v1_2_1 %chin% c("NK/T","B/Plasma","HSPC"),"Lymphoid/HSPC",
 celltype_major_v1_2_1=="Epithelial","Epithelial",default=NA_character_)]
u[, analysis_arm:=fcase(compartment=="brain" & assay_modality=="scRNA","Brain scRNA non-neuronal",
 compartment=="brain" & assay_modality=="snRNA","Brain snRNA neuronal",default="Peripheral scRNA")]
regions<-c("brainstem","cerebellum","hippocampus","hypothalamus","prefrontal_cortex","striatum",
 "cecum","colon","ileum","PBMC","skull_bone_marrow")
lineages<-c("Oligodendroglial","Astro/Epend","Microglia/Myeloid","Vascular/Stromal","Neuron","Epithelial","Lymphoid/HSPC")
u[, `:=`(module_index=match(CRM,sprintf("CRM%02d",1:k)),
 compartment_index=match(compartment,c("brain","gut","blood","skull_bone_marrow")),
 region_index=match(tissue_or_region,regions),lineage_index=match(lineage_group,lineages))]
u[is.na(module_index),module_index:=k+1L]
setorder(u,module_index,compartment_index,region_index,lineage_index,analysis_label_v1_2_1,assay_modality,mast_unit_id)
u[, context_index:=seq_len(.N)]
u[, context_label:=paste(region_short,analysis_label_v1_2_1,sep=" | ")]
setnames(u,c("transcriptomic_response_priority_score","transcriptomic_priority_rank"),
 c("clustering_order_priority_score","clustering_order_priority_rank"))
keep<-c("mast_unit_id","analysis_unit_v1_2_1","compartment","tissue_or_region","region_short",
 "assay_modality","celltype_major_v1_2_1","analysis_label_v1_2_1","genes_tested","DE_genes","GF_up_genes","SPF_up_genes","minimum_FDR",
 "significant_pathways_FDR10","significant_pathways_FDR05","GF_enriched_pathways_FDR10","SPF_enriched_pathways_FDR10",
 "maximum_abs_NES","median_abs_NES","clustering_order_priority_score","clustering_order_priority_rank",
 "CRM","response_module","old_CRM","lineage_group","analysis_arm","module_index","compartment_index","region_index","lineage_index","context_index","context_label")
u<-u[,..keep]
fwrite(u,file.path(out,"corrected157_CRM_membership.tsv"),sep="\t",na="NA")
fwrite(u[,.(mast_unit_id,old_CRM,new_CRM=CRM,old_unassigned=is.na(old_CRM),new_unassigned=is.na(CRM))],
 file.path(out,"old_vs_corrected_CRM_assignment.tsv"),sep="\t")
fwrite(selected,file.path(out,"corrected157_CRM_recurrent_features.tsv"),sep="\t")
fwrite(matdt,file.path(out,"corrected157_CRM_feature_matrix.tsv.gz"),sep="\t")
saveRDS(list(hc=hc,k=k,scaled=scaled,active=active),file.path(out,"corrected157_CRM_clustering.rds"))
msize<-u[,.(module_members=.N),by=.(CRM=response_module)]
fwrite(msize,file.path(out,"Fig2F_module_sizes.tsv"),sep="\t")
mp<-u[!is.na(CRM),.(mast_unit_id,CRM)][g[GSEA_FDR_lt_0_10==TRUE],on="mast_unit_id",nomatch=0]
mp<-mp[,.(supporting_members=uniqueN(mast_unit_id),maximum_abs_NES=max(abs(NES)),
 median_signed_NES_SPF_minus_GF=median(signed_NES_SPF_minus_GF)),by=.(CRM,database,pathway)]
setorder(mp,CRM,-supporting_members,-maximum_abs_NES,pathway)
mp[, module_pathway_rank:=seq_len(.N),by=CRM]
fwrite(mp,file.path(out,"corrected157_CRM_all_ranked_pathways.tsv.gz"),sep="\t")
# Original upstream ordering, two rows per module for the compact display.
# Global duplicate pathways are shown once; the full ranked lists remain above.
anchors<-mp[module_pathway_rank<=2L]
anchors[, selected_by_CRM:=CRM]
anchors<-anchors[,.(selected_by_CRM=paste(CRM,collapse=";")),by=.(database,pathway)]
main_keys<-mp[module_pathway_rank<=2L,paste(database,pathway,sep="::")]
anchors[,main_display:=paste(database,pathway,sep="::") %chin% main_keys]
anchors[, pathway_order:=seq_len(.N)]
anchors[, pathway_label:=tools::toTitleCase(tolower(gsub("_"," ",sub("^(HALLMARK|REACTOME|GOBP)_","",pathway))))]
fwrite(anchors,file.path(out,"Fig2G_pathway_selection_registry.tsv"),sep="\t")
heat<-merge(CJ(mast_unit_id=u$mast_unit_id,pathway=anchors$pathway,unique=TRUE),
 g[pathway %chin% anchors$pathway,.(mast_unit_id,pathway,database,NES,padj,signed_NES_SPF_minus_GF,GSEA_FDR_lt_0_10)],
 by=c("mast_unit_id","pathway"),all.x=TRUE)
heat[, pathway_tested:=!is.na(NES)]
heat[is.na(GSEA_FDR_lt_0_10),GSEA_FDR_lt_0_10:=FALSE]
heat<-merge(heat,u[,.(mast_unit_id,context_index,context_label,CRM,response_module,analysis_arm)],by="mast_unit_id")
heat<-merge(heat,anchors[,.(pathway,pathway_label,pathway_order)],by="pathway")
heat[, NES_display:=fifelse(GSEA_FDR_lt_0_10,signed_NES_SPF_minus_GF,NA_real_)]
fwrite(heat,file.path(out,"Fig2G_context_pathway_source.tsv"),sep="\t")
fs<-heat[!is.na(CRM)&GSEA_FDR_lt_0_10==TRUE,.(supporting_members=uniqueN(mast_unit_id),
 median_signed_NES_SPF_minus_GF=median(signed_NES_SPF_minus_GF)),by=.(CRM,pathway)]
fs<-merge(CJ(CRM=sprintf("CRM%02d",1:k),pathway=anchors$pathway,unique=TRUE),fs,by=c("CRM","pathway"),all.x=TRUE)
fs[is.na(supporting_members),supporting_members:=0L]
fs<-merge(fs,msize,by="CRM")
fs[, support_fraction:=supporting_members/module_members]
fs<-merge(fs,anchors[,.(pathway,pathway_label,pathway_order)],by="pathway")
fs[,main_display:=pathway %chin% anchors[main_display==TRUE,pathway]]
fwrite(fs,file.path(out,"Fig2G_module_pathway_summary.tsv"),sep="\t")
sumdt<-data.table(metric=c("formal_contexts","active_contexts","unassigned","modules","features","representative_pathways"),
 value=c(nrow(u),sum(active),sum(!active),k,nrow(selected),nrow(anchors)))
fwrite(sumdt,file.path(out,"CRM_repair_summary.tsv"),sep="\t")
stopifnot(sum(msize$module_members)==157L,!anyNA(u$lineage_group),
 nrow(heat)==157L*nrow(anchors),nrow(fs)==k*nrow(anchors),
 all(fs$support_fraction>=0 & fs$support_fraction<=1))
print(sumdt)
print(msize)
