suppressPackageStartupMessages({library(data.table);library(Matrix);library(DESeq2);library(edgeR);library(fgsea)})
# Run from06_Analysis_Code/Broad54. Positive effects indicateSPF.
args <- commandArgs(TRUE)
if(length(args)!=2L)stop("Usage: BROAD_DATA_DIR OUTPUT_DIR")
root <- normalizePath(args[1],mustWork=TRUE)
dir.create(args[2],recursive=TRUE,showWarnings=FALSE)
setwd(args[2])
b <- readRDS(file.path(root,"broad_pseudobulk_counts.rds")); sm <- as.data.table(b$samples)
protein <- fread(file.path(root,"protein_coding_gene_universe.tsv"))$gene
pathways <- readRDS(file.path(root,"corrected_gene_sets.rds"))$pathways[c("Hallmark","Reactome","GO_BP")]
dir.create("results",showWarnings=FALSE)
for(id in sort(unique(sm$broad_id))){
 z<-copy(sm[broad_id==id]);setorder(z,condition,canonical_animal_id)
 mat<-as.matrix(b$counts[rownames(b$counts)%in%protein,match(z$pb_sample_id,colnames(b$counts)),drop=FALSE]);storage.mode(mat)<-"integer";mat<-mat[rowSums(mat)>=10,,drop=FALSE]
 cd<-data.frame(condition=factor(z$condition,levels=c("GF","SPF")),row.names=z$pb_sample_id)
 dds<-DESeqDataSetFromMatrix(mat,cd,~condition)
 dds<-tryCatch(DESeq(dds,quiet=TRUE),error=function(e){if(!grepl("every gene contains at least one zero|geometric means",conditionMessage(e),ignore.case=TRUE))stop(e);DESeq(dds,quiet=TRUE,sfType="poscounts")})
 de<-as.data.table(as.data.frame(results(dds,contrast=c("condition","SPF","GF"),independentFiltering=FALSE,cooksCutoff=TRUE,alpha=.05)),keep.rownames="gene")
 de[,FDR:=p.adjust(pvalue,"BH")];de[,primary_DE:=is.finite(FDR)&FDR<.05&abs(log2FoldChange)>.5];de[,broad_id:=id]
 fwrite(de,file.path("results",paste0(id,"_DESeq2.tsv.gz")),sep="\t")
 rank<-de[is.finite(stat)&is.finite(pvalue),.(gene,stat)];setorder(rank,-stat,gene)
 gs<-rbindlist(lapply(seq_along(pathways),function(i){set.seed(20260928L+as.integer(sub("BL","",id))*10L+i);v<-fgseaMultilevel(pathways[[i]],setNames(rank$stat,rank$gene),minSize=15,maxSize=500,eps=0,nPermSimple=10000,nproc=1);v[,padj:=p.adjust(pval,"BH")];v[,leadingEdge:=vapply(leadingEdge,paste,collapse=";",FUN.VALUE=character(1))];v[,`:=`(broad_id=id,database=names(pathways)[i])];v}))
 fwrite(gs,file.path("results",paste0(id,"_GSEA.tsv.gz")),sep="\t")
}
out<-list()
for(mod in unique(sm$assay_modality)){
 z<-sm[assay_modality==mod];ids<-sort(unique(z$broad_id));a<-unique(z[,.(canonical_animal_id,condition)]);setorder(a,condition,canonical_animal_id)
 cm<-om<-matrix(NA_real_,length(ids),6,dimnames=list(ids,a$canonical_animal_id))
 for(j in seq_len(6)){v<-z[canonical_animal_id==a$canonical_animal_id[j]];ix<-match(ids,v$broad_id);cm[,j]<-v$n_cells[ix];om[,j]<-log(v$denominator_all_QC_profiles[ix])}
 a[,condition:=factor(condition,levels=c("GF","SPF"))];design<-model.matrix(~condition,a);y<-DGEList(cm);y$offset<-om;y<-estimateDisp(y,design,robust=TRUE);fit<-glmQLFit(y,design,robust=TRUE)
 v<-as.data.table(topTags(glmQLFTest(fit,coef="conditionSPF"),n=Inf,sort.by="none")$table,keep.rownames="broad_id");v[,assay_modality:=mod];out[[mod]]<-v
}
out<-rbindlist(out);out[,q_global54:=p.adjust(PValue,"BH",n=54L)];fwrite(out,"results/composition54.tsv",sep="\t")
