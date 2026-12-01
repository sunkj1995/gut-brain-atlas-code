#!/usr/bin/env Rscript
# Sensitivity only: exact primary inputs and rules; independent compartment fits.
# Uses the same inputs as rerun_limma.R.
options(stringsAsFactors=FALSE, warn=1, scipen=999)
suppressPackageStartupMessages({library(data.table); library(limma)})
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
root <- normalizePath(args[1], mustWork=TRUE)
input <- file.path(root, 'inputs')
out <- normalizePath(args[2], mustWork=TRUE)
candidates <- normalizePath(args[3], mustWork=TRUE)
primary_path <- file.path(root,'results','all_limma_results_8_comparisons.tsv.gz')
primary <- fread(primary_path)
groups <- fread(file.path(input, 'sample_metadata.tsv'))
processed <- fread(file.path(input, 'processed_log2_abundance.tsv'))
raw_matrix <- fread(file.path(input, 'exported_linear_abundance.tsv'))
full_annotation <- fread(file.path(input, 'feature_annotation_QC.tsv'))
feature_key <- processed$feature_key
sample_cols <- groups$sample
x <- as.matrix(processed[, ..sample_cols]); storage.mode(x) <- 'numeric'
raw_x <- as.matrix(raw_matrix[, ..sample_cols]); storage.mode(raw_x) <- 'numeric'
rownames(x) <- feature_key
stopifnot(!anyDuplicated(feature_key), identical(feature_key, full_annotation$feature_key))
stopifnot(length(feature_key)==2195L,nrow(groups)==96L,!anyDuplicated(groups$sample),
          identical(feature_key,raw_matrix$feature_key),all(is.finite(x)),
          setequal(feature_key,primary$feature_key),nrow(primary)==17560L)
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
 det_one <- detection[detection$comparison==comparison]
 z <- merge(z,det_one,by=c('feature_key','comparison'),all.x=TRUE,sort=FALSE)
 z[, `:=`(abs_log2FC=abs(log2FC_GF_minus_SPF),direction=fifelse(log2FC_GF_minus_SPF>0,'GF_up',
 fifelse(log2FC_GF_minus_SPF<0,'SPF_up','no_change')))]
 z[, `:=`(discovery_FDR10_effect1p2=BH_FDR<.10 & abs_log2FC>=log2(1.2),
 strict_FDR05_effect0p5_level1_QC=BH_FDR<.05 & abs_log2FC>=.5 & annotation_level1 & qc_within_batch_pass30 & well_detected_both_groups,
 supported_FDR10_effect1p2_level1_2_QC=BH_FDR<.10 & abs_log2FC>=log2(1.2) & annotation_level1_2 & qc_within_batch_pass30 & well_detected_both_groups,
 presence_sensitive_FDR10_effect1p2_level1_2_QC=BH_FDR<.10 & abs_log2FC>=log2(1.2) & annotation_level1_2 & qc_within_batch_pass30 & !well_detected_both_groups)]
 setorder(z,BH_FDR,-abs_log2FC)
 z
}
all_results <- list()
design_audit <- list()
for(code in codes) {
 m <- groups[region_code==code]
 stopifnot(nrow(m)==12L,all(table(m$condition)==6L))
 condition <- factor(m$condition,levels=c('SPF','GF'))
 design <- model.matrix(~condition)
 fit <- eBayes(lmFit(x[,m$sample,drop=FALSE],design),trend=TRUE,robust=TRUE)
 all_results[[code]] <- decorate(topTable(fit,coef='conditionGF',number=Inf,sort.by='none'),
 paste0('GF_',code,'-vs-SPF_',code),m$region[1],'limma_independent_compartment')
 design_audit[[code]] <- data.table(region_code=code,GF_n=sum(m$condition=='GF'),
 SPF_n=sum(m$condition=='SPF'),design_rank=qr(design)$rank,
 residual_df_min=min(fit$df.residual),residual_df_max=max(fit$df.residual),
 trend=TRUE,robust=TRUE,animal_block_used=FALSE)
}
all_results <- rbindlist(all_results)
all_results[, global_BH_FDR_all_8_contrasts:=p.adjust(p_value,method='BH')]
setorder(all_results,comparison,BH_FDR,-abs_log2FC)
stopifnot(nrow(all_results)==17560L,ncol(all_results)==42L)
fwrite(all_results,file.path(out,'all_limma_results_independent_compartments.tsv.gz'),sep='\t',quote=TRUE,compress='gzip')
summary <- all_results[,.(tested_features=.N,supported=sum(supported_FDR10_effect1p2_level1_2_QC),
 supported_GF_higher=sum(supported_FDR10_effect1p2_level1_2_QC & direction=='GF_up'),
 supported_SPF_higher=sum(supported_FDR10_effect1p2_level1_2_QC & direction=='SPF_up')),by=.(comparison,tissue,model)]
fwrite(summary,file.path(out,'independent_compartment_counts.tsv'),sep='\t')
fwrite(detection,file.path(out,'groupwise_detection_fractions.tsv.gz'),sep='\t',compress='gzip')
fwrite(rbindlist(design_audit),file.path(out,'model_design_audit.tsv'),sep='\t')
fwrite(groups,file.path(out,'input_sample_metadata.tsv'),sep='\t')
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
print(summary)

# Compare in the displayed SPF-minus-GF direction. All original flags remain explicit.
pair <- merge(primary[,.(feature_key,comparison,tissue,metabolite,level,
 primary_effect_SPF_minus_GF=-log2FC_GF_minus_SPF,primary_p=p_value,primary_q=BH_FDR,
 primary_global_q=global_BH_FDR_all_8_contrasts,
 primary_support=supported_FDR10_effect1p2_level1_2_QC)],
 all_results[,.(feature_key,comparison,independent_effect_SPF_minus_GF=-log2FC_GF_minus_SPF,
 independent_p=p_value,independent_q=BH_FDR,independent_global_q=global_BH_FDR_all_8_contrasts,
 independent_support=supported_FDR10_effect1p2_level1_2_QC)],
 by=c('feature_key','comparison'),sort=FALSE)
stopifnot(nrow(pair)==17560L,!anyDuplicated(pair[,.(feature_key,comparison)]),
          !anyNA(pair$independent_q))
pair[,`:=`(effect_change=independent_effect_SPF_minus_GF-primary_effect_SPF_minus_GF,
 support_status=fcase(primary_support & independent_support,'retained',
 primary_support & !independent_support,'lost',!primary_support & independent_support,'gained',
 default='neither'))]
pair[,direction_same:=sign(primary_effect_SPF_minus_GF)==sign(independent_effect_SPF_minus_GF)]
fwrite(pair,file.path(out,'full_feature_primary_vs_independent.tsv.gz'),sep='\t',compress='gzip',quote=TRUE)
counts <- pair[,.(tested=.N,primary_support=sum(primary_support),
 independent_support=sum(independent_support),retained=sum(support_status=='retained'),
 lost=sum(support_status=='lost'),gained=sum(support_status=='gained'),
 primary_SPF=sum(primary_support & primary_effect_SPF_minus_GF>0),
 primary_GF=sum(primary_support & primary_effect_SPF_minus_GF<0),
 independent_SPF=sum(independent_support & independent_effect_SPF_minus_GF>0),
 independent_GF=sum(independent_support & independent_effect_SPF_minus_GF<0),
 supported_union_direction_agreement=mean(direction_same[primary_support | independent_support]),
 max_absolute_effect_change=max(abs(effect_change)),
 effect_spearman=cor(primary_effect_SPF_minus_GF,independent_effect_SPF_minus_GF,method='spearman'),
 max_absolute_q_change=max(abs(primary_q-independent_q))),by=.(comparison,tissue)]
fwrite(counts,file.path(out,'counts_primary_vs_independent.tsv'),sep='\t')

# Original feces/plasma models were already independent, so they must reproduce.
control <- pair[comparison %chin% paste0('GF_',c('feces','plasma'),'-vs-SPF_',c('feces','plasma'))]
stopifnot(max(abs(control$effect_change))<1e-10,
 max(abs(control$primary_p-control$independent_p))<1e-10,
 max(abs(control$primary_q-control$independent_q))<1e-10,
 all(control$primary_support==control$independent_support))

candidate_audits <- list()
candidate_changes <- list()
for(panel in c('B','C')) {
 filename <- if(panel=='B') 'metabolite_effect_landscape.tsv' else 'level1_candidate_effect_profiles.tsv'
 z <- fread(file.path(candidates,filename))
 stopifnot(nrow(z)==if(panel=='B') 192L else 64L)
 check <- merge(z[,.(feature_key,comparison,plotted_effect=-log2FC_GF_minus_SPF,
 plotted_q=BH_FDR,plotted_support=supported_FDR10_effect1p2_level1_2_QC)],
 pair,by=c('feature_key','comparison'))
 stopifnot(nrow(check)==nrow(z),max(abs(check$plotted_effect-check$primary_effect_SPF_minus_GF))<1e-10,
 max(abs(check$plotted_q-check$primary_q))<1e-10,all(check$plotted_support==check$primary_support))
 labels <- if(panel=='B') c('landscape_class','metabolite_label','row_order') else c('facet_label','facet_order','response_direction')
 z <- merge(z[,c('feature_key','comparison',labels),with=FALSE],pair,by=c('feature_key','comparison'))
 z[,panel:=panel]
 z[,annotation_unresolved:=feature_key %chin% 'FT14143PR||LCMS-pos||447.31031||9.542']
 fwrite(z,file.path(out,paste0('Figure6',panel,'_candidate_primary_vs_independent.tsv')),sep='\t',quote=TRUE)
 candidate_audits[[panel]] <- z[,.(features=uniqueN(feature_key),tests=.N,
 primary_support=sum(primary_support),independent_support=sum(independent_support),
 retained=sum(support_status=='retained'),lost=sum(support_status=='lost'),gained=sum(support_status=='gained'),
 max_absolute_effect_change=max(abs(effect_change))),by=panel]
 candidate_changes[[panel]] <- z[support_status %chin% c('lost','gained'),
 .(panel,feature_key,metabolite,tissue,comparison,primary_effect_SPF_minus_GF,
 independent_effect_SPF_minus_GF,primary_q,independent_q,primary_support,independent_support,
 support_status,annotation_unresolved)]
}
fwrite(rbindlist(candidate_audits),file.path(out,'candidate_summary.tsv'),sep='\t')

capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
