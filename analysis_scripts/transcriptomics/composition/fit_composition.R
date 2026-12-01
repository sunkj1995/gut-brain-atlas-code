#!/usr/bin/env Rscript
# Rscript fit_composition.R <Source_Data/Composition> <output> [--check-inputs]
options(stringsAsFactors=FALSE,warn=1)
suppressPackageStartupMessages(library(data.table))
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)>=2L)
input<-args[1];output<-args[2];dir.create(output,recursive=TRUE,showWarnings=FALSE)
d<-fread(file.path(input,'animal_composition_final.tsv'))
setnames(d,c('n_profiles','fraction'),c('new_cell_count','new_fraction'))
registry<-fread(file.path(input,'model_unit_registry.tsv'))
stopifnot(nrow(d)==942L,uniqueN(d$mast_unit_id)==157L,nrow(registry)==157L,
          setequal(d$mast_unit_id,registry$mast_unit_id),
          all(d$new_cell_count>=0),all(d$new_cell_count==round(d$new_cell_count)),
          all(d$denominator_all_retained_profiles>=d$new_cell_count),
          max(abs(d$new_fraction-d$new_cell_count/d$denominator_all_retained_profiles))<1e-12)
balance<-d[,.(n_GF=sum(condition=='GF'),n_SPF=sum(condition=='SPF'),n_ids=uniqueN(canonical_animal_id)),by=mast_unit_id]
stopifnot(all(balance$n_GF==3L),all(balance$n_SPF==3L),all(balance$n_ids==6L))
if('--check-inputs' %in% args){cat('INPUT PASS: 157 units, 942 animal-by-unit observations, 3 GF and 3 SPF animals per unit, explicit denominators\n');quit(status=0)}
suppressPackageStartupMessages(library(edgeR))
stopifnot(getRversion()=='4.4.1',as.character(packageVersion('edgeR'))=='4.4.2')
write_tab<-function(x,n)fwrite(x,file.path(output,n),sep='\t',quote=FALSE,na='NA')
write_fit<-function(x,n)saveRDS(x,file.path(output,n))
run_composition157 <- function(d,registry) {
 stopifnot(nrow(d)==942L,uniqueN(d$mast_unit_id)==157L)
 tab_list<-list(); diagnostics<-list();warning_rows<-list()
 for(mod in c('scRNA','snRNA')) {
  z<-d[assay_modality==mod]; info<-unique(z[,.(canonical_animal_id,condition)])
  setorder(info,canonical_animal_id); stopifnot(nrow(info)==6L,all(table(info$condition)==3L))
  ids<-sort(unique(z$mast_unit_id));animals<-info$canonical_animal_id
  counts<-offsets<-matrix(NA_real_,length(ids),6,dimnames=list(ids,animals))
  for(j in seq_along(animals)) {zz<-z[canonical_animal_id==animals[j]];idx<-match(ids,zz$mast_unit_id);stopifnot(!anyNA(idx));counts[,j]<-zz$new_cell_count[idx];offsets[,j]<-log(zz$denominator_all_retained_profiles[idx])}
  stopifnot(all(is.finite(offsets)),all(counts>=0),all(counts==round(counts)))
  info[,condition:=factor(condition,levels=c('GF','SPF'))];design<-model.matrix(~condition,info)
  stopifnot(qr(design)$rank==2L)
  write_tab(cbind(info,as.data.table(design)),paste0('design_',mod,'.tsv'))
  write_tab(data.table(mast_unit_id=ids,counts),paste0('counts_',mod,'.tsv'))
  write_tab(data.table(mast_unit_id=ids,offsets),paste0('log_offsets_',mod,'.tsv'))
  warnings<-character();error<-NA_character_
  result<-tryCatch(withCallingHandlers({
   y<-DGEList(counts=counts);y$offset<-offsets
   y<-estimateDisp(y,design,trend.method='none',robust=TRUE)
   fit<-glmQLFit(y,design,robust=TRUE,abundance.trend=FALSE)
   test<-glmQLFTest(fit,coef='conditionSPF')
   tab<-as.data.table(topTags(test,n=Inf,sort.by='none')$table,keep.rownames='mast_unit_id')
   setnames(tab,c('logFC','logCPM','F','PValue','FDR'),c('log2FC_SPF_vs_GF','logCPM','QL_F','P_value','BH_within_modality'))
   tab[,`:=`(NB_dispersion=y$tagwise.dispersion,QL_posterior_variance=fit$s2.post,residual_df=fit$df.residual,model_status=ifelse(is.finite(P_value),'tested','failed_nonfinite_P'))]
   mu<-fit$fitted.values
   tab[,Pearson_dispersion:=rowSums((counts-mu)^2/(mu+mu^2*y$tagwise.dispersion))/fit$df.residual]
   write_fit(list(y=y,fit=fit,test=test,design=design,samples=info,counts=counts,log_offsets=offsets),paste0('fit_',mod,'.rds'))
   diagnostics[[mod]]<-data.table(assay_modality=mod,n_features=length(ids),n_animals=6L,n_GF=3L,n_SPF=3L,design_rank=qr(design)$rank,common_dispersion=y$common.dispersion,min_residual_df=min(fit$df.residual),max_residual_df=max(fit$df.residual),finite_P=sum(is.finite(tab$P_value)),median_Pearson_dispersion=median(tab$Pearson_dispersion),max_Pearson_dispersion=max(tab$Pearson_dispersion),warnings=length(warnings),status='fitted')
   tab
  },warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e){error<<-conditionMessage(e);NULL})
  if(is.null(result)) {result<-data.table(mast_unit_id=ids,log2FC_SPF_vs_GF=NA_real_,logCPM=NA_real_,QL_F=NA_real_,P_value=NA_real_,BH_within_modality=NA_real_,model_status='failed_pool',model_error=error);diagnostics[[mod]]<-data.table(assay_modality=mod,n_features=length(ids),n_animals=6L,n_GF=3L,n_SPF=3L,finite_P=0L,status='failed_pool',error=error)}
  result[,BH_within_modality:=p.adjust(P_value,'BH',n=length(ids))]
  result[,assay_modality:=mod];tab_list[[mod]]<-result
  warning_rows[[mod]]<-data.table(assay_modality=mod,message=if(length(warnings))warnings else 'NONE')
 }
 r<-rbindlist(tab_list,fill=TRUE);r[,BH_global157:=p.adjust(P_value,'BH',n=157L)]
 r[,`:=`(supported_global_q10=!is.na(BH_global157)&BH_global157<.10,auxiliary_within_modality_q10=!is.na(BH_within_modality)&BH_within_modality<.10,nominal_P05=!is.na(P_value)&P_value<.05)]
 meta<-registry[,.(mast_unit_id,analysis_unit_v1_2_1,analysis_arm,tissue_or_region,compatible_analysis_display_name,new_n_profiles)]
 r<-merge(meta,r,by='mast_unit_id',all.x=TRUE,sort=FALSE)
 means<-d[,.(n_GF=uniqueN(canonical_animal_id[condition=='GF']),n_SPF=uniqueN(canonical_animal_id[condition=='SPF']),GF_mean_fraction=mean(new_fraction[condition=='GF']),SPF_mean_fraction=mean(new_fraction[condition=='SPF']),GF_total_profiles=sum(new_cell_count[condition=='GF']),SPF_total_profiles=sum(new_cell_count[condition=='SPF'])),by=mast_unit_id]
 r<-merge(r,means,by='mast_unit_id');r[,percentage_point_change:=100*(SPF_mean_fraction-GF_mean_fraction)]
 write_tab(r,'composition157_complete_results.tsv');write_tab(rbindlist(diagnostics,fill=TRUE),'model_diagnostics.tsv');write_tab(rbindlist(warning_rows),'model_warnings.tsv')
 write_tab(r[,.(tests=.N,finite_P=sum(is.finite(P_value)),failed=sum(model_status!='tested'),nominal_P05=sum(nominal_P05),global_q10=sum(supported_global_q10),auxiliary_modality_q10=sum(auxiliary_within_modality_q10),min_global_q=if(any(is.finite(BH_global157))) min(BH_global157,na.rm=TRUE) else NA_real_),by=assay_modality],'family_summary.tsv')
 write_tab(data.table(session=capture.output(sessionInfo())),'sessionInfo.tsv')
 stopifnot(nrow(r)==157L,uniqueN(r$mast_unit_id)==157L)
 if(anyNA(r$model_status) || any(r$model_status!='tested')) {
  stop('One or more composition fits failed. See model_diagnostics.tsv and composition157_complete_results.tsv.',call.=FALSE)
 }
}

run_composition157(d,registry)
