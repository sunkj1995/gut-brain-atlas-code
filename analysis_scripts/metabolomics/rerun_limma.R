#!/usr/bin/env Rscript
# Fit the six brain-region contrasts and the fecal and plasma contrasts.
options(stringsAsFactors=FALSE, warn=1, scipen=999)
suppressPackageStartupMessages({library(data.table); library(limma)})
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
root <- normalizePath(args[1], mustWork=TRUE)
input <- file.path(root, 'inputs')
out <- file.path(root, 'results')
dir.create(out, showWarnings=FALSE)
groups <- fread(file.path(input, 'sample_metadata.tsv'))
processed <- fread(file.path(input, 'processed_log2_abundance.tsv'))
raw_matrix <- fread(file.path(input, 'exported_linear_abundance.tsv'))
full_annotation <- fread(file.path(input, 'feature_annotation_QC.tsv'))
feature_key <- processed$feature_key
if (!identical(raw_matrix$feature_key, feature_key)) {
 stop('exported_linear_abundance.tsv must contain the same feature_key values in the same order as processed_log2_abundance.tsv')
}
sample_cols <- groups$sample
x <- as.matrix(processed[, ..sample_cols]); storage.mode(x) <- 'numeric'
raw_x <- as.matrix(raw_matrix[, ..sample_cols]); storage.mode(raw_x) <- 'numeric'
rownames(x) <- feature_key
stopifnot(!anyDuplicated(feature_key), identical(feature_key, full_annotation$feature_key))
annotation_cols <- c('feature_key','ID','ion_mode','mz','retention_time_min','metabolite','metabolite_cn',
 'level','Score','HMDB','KEGG','KEGG_pathway_ids','KEGG_pathway_names','superclass','class','subclass',
 'qc_cv_raw_linear','qc_cv_processed_backtransformed','qc_cv_within_batch_max_raw_linear',
 'annotation_level1','annotation_level1_2','qc_within_batch_pass30')
annotation <- full_annotation[, ..annotation_cols]
annotation[, ID := as.character(ID)]
codes <- c('cortex','ellum','hippo','hypo','stem','stria','feces','plasma')
detection <- rbindlist(lapply(codes, function(code) {
 gf <- groups[region_code==code & condition=='GF',sample]
 spf <- groups[region_code==code & condition=='SPF',sample]
 data.table(feature_key=feature_key,comparison=paste0('GF_',code,'-vs-SPF_',code),
 GF_detection_fraction=rowMeans(is.finite(raw_x[,gf,drop=FALSE]) & raw_x[,gf,drop=FALSE]>0),
 SPF_detection_fraction=rowMeans(is.finite(raw_x[,spf,drop=FALSE]) & raw_x[,spf,drop=FALSE]>0))
}))
detection[, `:=`(minimum_group_detection_fraction=pmin(GF_detection_fraction,SPF_detection_fraction),
 well_detected_both_groups=GF_detection_fraction>=5/6 & SPF_detection_fraction>=5/6)]
decorate <- function(tab,comparison,tissue,model) {
 z <- as.data.table(tab,keep.rownames='feature_key')
 setnames(z,c('logFC','AveExpr','t','P.Value','adj.P.Val','B'),
 c('log2FC_GF_minus_SPF','average_log2_abundance','moderated_t','p_value','BH_FDR','B_statistic'))
 z[, `:=`(comparison=comparison,tissue=tissue,model=model)]
 z <- merge(z,annotation,by='feature_key',all.x=TRUE,sort=FALSE)
 z <- merge(z,detection,by=c('feature_key','comparison'),all.x=TRUE,sort=FALSE)
 z[, `:=`(abs_log2FC=abs(log2FC_GF_minus_SPF),direction=fifelse(log2FC_GF_minus_SPF>0,'GF_up',
 fifelse(log2FC_GF_minus_SPF<0,'SPF_up','no_change')))]
 z[, `:=`(discovery_FDR10_effect1p2=BH_FDR<.10 & abs_log2FC>=log2(1.2),
 strict_FDR05_effect0p5_level1_QC=BH_FDR<.05 & abs_log2FC>=.5 & annotation_level1 & qc_within_batch_pass30 & well_detected_both_groups,
 supported_FDR10_effect1p2_level1_2_QC=BH_FDR<.10 & abs_log2FC>=log2(1.2) & annotation_level1_2 & qc_within_batch_pass30 & well_detected_both_groups,
 presence_sensitive_FDR10_effect1p2_level1_2_QC=BH_FDR<.10 & abs_log2FC>=log2(1.2) & annotation_level1_2 & qc_within_batch_pass30 & !well_detected_both_groups)]
 setorder(z,BH_FDR,-abs_log2FC)
 z
}
brain_codes <- codes[1:6]
brain_meta <- groups[region_code %chin% brain_codes]
brain_x <- x[,brain_meta$sample,drop=FALSE]
brain_group <- factor(brain_meta$group,levels=c(paste0('GF_',brain_codes),paste0('SPF_',brain_codes)))
brain_design <- model.matrix(~0+brain_group); colnames(brain_design) <- levels(brain_group)
brain_block <- factor(brain_meta$animal_id)
dupcor <- duplicateCorrelation(brain_x,brain_design,block=brain_block)
brain_fit <- lmFit(brain_x,brain_design,block=brain_block,correlation=dupcor$consensus.correlation)
brain_contrasts <- makeContrasts(contrasts=paste0('GF_',brain_codes,'-SPF_',brain_codes),levels=brain_design)
brain_fit2 <- eBayes(contrasts.fit(brain_fit,brain_contrasts),trend=TRUE,robust=TRUE)
all_results <- list()
for(j in seq_along(brain_codes)) {
 code <- brain_codes[j]
 all_results[[code]] <- decorate(topTable(brain_fit2,coef=j,number=Inf,sort.by='none'),
 paste0('GF_',code,'-vs-SPF_',code),brain_meta[region_code==code,unique(region)][1],
 'limma_blocked_repeated_brain_regions')
}
for(code in c('feces','plasma')) {
 m <- groups[region_code==code]
 condition <- factor(m$condition,levels=c('SPF','GF'))
 design <- model.matrix(~condition)
 fit <- eBayes(lmFit(x[,m$sample,drop=FALSE],design),trend=TRUE,robust=TRUE)
 all_results[[code]] <- decorate(topTable(fit,coef='conditionGF',number=Inf,sort.by='none'),
 paste0('GF_',code,'-vs-SPF_',code),code,'limma_unpaired')
}
all_results <- rbindlist(all_results)
all_results[, global_BH_FDR_all_8_contrasts:=p.adjust(p_value,method='BH')]
setorder(all_results,comparison,BH_FDR,-abs_log2FC)
stopifnot(nrow(all_results)==17560L,ncol(all_results)==42L)
fwrite(all_results,file.path(out,'all_limma_results_8_comparisons.tsv.gz'),sep='\t',quote=TRUE,compress='gzip')
summary <- all_results[,.(tested_features=.N,supported=sum(supported_FDR10_effect1p2_level1_2_QC),
 supported_GF_higher=sum(supported_FDR10_effect1p2_level1_2_QC & direction=='GF_up'),
 supported_SPF_higher=sum(supported_FDR10_effect1p2_level1_2_QC & direction=='SPF_up')),by=.(comparison,tissue,model)]
fwrite(summary,file.path(out,'comparison_summary.tsv'),sep='\t')
fwrite(detection,file.path(out,'groupwise_detection_fractions.tsv.gz'),sep='\t',compress='gzip')
writeLines(paste0('brain_duplicateCorrelation=',format(dupcor$consensus.correlation,digits=17)),file.path(out,'model_parameters.txt'))
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
print(summary)
