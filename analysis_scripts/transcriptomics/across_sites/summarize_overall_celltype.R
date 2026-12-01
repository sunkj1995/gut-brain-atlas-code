#!/usr/bin/env Rscript
options(stringsAsFactors=FALSE,warn=1)
suppressPackageStartupMessages({library(data.table);library(limma)})
root<-commandArgs(trailingOnly=TRUE)[1]
reg<-fread(file.path(root,'input_audit/celltype_registry.tsv'))
samples<-fread(file.path(root,'inputs/samples.tsv'))
all_genes<-fread(file.path(root,'inputs/genes.tsv'))$gene
write_tsv<-function(x,path)fwrite(x,file.path(root,path),sep='\t',na='NA')
read_gz<-function(path)fread(path)
safe_min<-function(x)if(any(is.finite(x)))min(x,na.rm=TRUE) else NA_real_
overall_list<-regional_list<-het_list<-model_rows<-diagnostic_rows<-list()
for(id in reg$celltype_id) {
  f<-file.path(root,'models',paste0(id,'.rds'))
  if(!file.exists(f))stop('Missing completed model ',id,'; record its failed attempted family before summarizing.')
  m<-readRDS(f)
  z<-read_gz(file.path(root,'tables',paste0(id,'_overall.tsv.gz')))
  stopifnot(nrow(z)==length(all_genes),setequal(z$gene,all_genes))
  z[,`:=`(df_residual=NA_real_,df_total=NA_real_,animal_variance=NA_real_,residual_variance=NA_real_)]
  for(field in c('df.residual','df.total')) {
    x<-m$fit[[field]]
    if(is.matrix(x)) {
      v<-x[,'overall']; names(v)<-rownames(x)
    } else {
      v<-rep(x,length.out=nrow(m$fit$coefficients));names(v)<-rownames(m$fit$coefficients)
    }
    dest<-if(field=='df.residual')'df_residual' else 'df_total'
    z[, (dest):=as.numeric(v[gene])]
  }
  vc<-attr(m$fit,'varComp')
  if(!is.null(vc)) {
    vc<-as.data.frame(vc)
    if('animal'%in%names(vc))z[,animal_variance:=vc[match(gene,rownames(vc)),'animal']]
    resid_col<-intersect(c('resid','Residual','residual','Residuals'),names(vc))
    if(length(resid_col))z[,residual_variance:=vc[match(gene,rownames(vc)),resid_col[1]]]
  }
  z[,random_effect_boundary_exact_zero:=ifelse(is.finite(animal_variance),animal_variance==0,NA)]
  overall_list[[id]]<-z
  rr<-read_gz(file.path(root,'tables',paste0(id,'_regional.tsv.gz')))
  regional_list[[id]]<-rr
  hp<-file.path(root,'tables',paste0(id,'_heterogeneity.tsv.gz'))
  if(file.exists(hp)) {
    hh<-read_gz(hp)
    hh[,F_statistic:=if('F'%in%names(hh))F else t^2]
    hh<-hh[,.(celltype_id,gene,F_statistic,p_heterogeneity=p_value,test_status)]
    het_list[[id]]<-hh
  }
  nsites<-reg[celltype_id==id,n_sites]
  model_rows[[id]]<-data.table(celltype_id=id,status=if(all(is.finite(z[filter_pass==TRUE,p_value])))'PASS' else 'PARTIAL_GENE_FAILURE',
    n_attempted=sum(z$filter_pass),n_tested=sum(is.finite(z$p_value)),n_gene_failed=sum(z$filter_pass & !is.finite(z$p_value)),
    n_low_expression=sum(!z$filter_pass),n_pseudobulks=nrow(m$metadata),n_animals=uniqueN(m$metadata$canonical_animal_id),
    n_GF_animals=uniqueN(m$metadata[m$metadata$condition=='GF','canonical_animal_id']),
    n_SPF_animals=uniqueN(m$metadata[m$metadata$condition=='SPF','canonical_animal_id']),
    n_warnings=length(m$warnings),n_backend_errors=length(m$errors),n_voom_errors=length(attr(m$voom,'errors')),
    n_random_boundary_zero=sum(z$random_effect_boundary_exact_zero,na.rm=TRUE),
    n_random_near_boundary=sum(z$animal_variance>0 & z$animal_variance/z$residual_variance<1e-8,na.rm=TRUE),
    min_residual_df=safe_min(z$df_residual),median_total_df=median(z$df_total,na.rm=TRUE),
    formula=paste(m$formula,collapse=' '),ddf_requested=if(nsites>1)'Kenward-Roger' else 'limma moderated',
    ddf_fallback_status=if(nsites>1)'Package internal fallback possible; per-gene method flag not exposed' else 'Not applicable',
    model_rds=paste0('models/',id,'.rds'))
  co<-m$fit$coefficients
  sites<-sprintf('site_%02d',seq_len(nsites))
  delta<-max(abs(co[,'overall']-rowMeans(co[,sites,drop=FALSE])),na.rm=TRUE)
  diagnostic_rows[[id]]<-data.table(celltype_id=id,max_equal_site_contrast_error=delta,
    fixed_design_rank=qr(m$fit$design)$rank,n_fixed_columns=ncol(m$fit$design),
    n_contrast_columns=ncol(m$contrast),max_contrast_column_sum=max(abs(colSums(m$contrast))))
  rm(m);gc(FALSE)
}
de<-rbindlist(overall_list,fill=TRUE)
rm(overall_list)
model_summary<-rbindlist(model_rows)
attempted<-sum(de$filter_pass)
de[,`:=`(q_primary=NA_real_,q_within_label=NA_real_)]
de[is.finite(p_value),q_primary:=p.adjust(p_value,method='BH',n=attempted)]
for(id in reg$celltype_id)de[celltype_id==id & is.finite(p_value),q_within_label:=p.adjust(p_value,method='BH',n=model_summary[celltype_id==id,n_attempted])]
de[,`:=`(significant_primary=q_primary<.10,significant_within_label=q_within_label<.10,
         direction=fifelse(effect_SPF_minus_GF>0,'SPF_higher',fifelse(effect_SPF_minus_GF<0,'GF_higher','zero')))]
de<-merge(de,reg[,.(celltype_id,analysis_arm,assay_modality,label,major,n_sites,sites)],by='celltype_id',all.x=TRUE,sort=FALSE)
regional<-rbindlist(regional_list,fill=TRUE)
rm(regional_list)
regional<-merge(regional,de[,.(celltype_id,gene,overall_effect=effect_SPF_minus_GF,q_primary)],by=c('celltype_id','gene'),all.x=TRUE,sort=FALSE)
direction<-regional[,.(n_site_finite=sum(is.finite(effect_SPF_minus_GF)),
  n_same_direction=sum(is.finite(effect_SPF_minus_GF)&effect_SPF_minus_GF*overall_effect>0,na.rm=TRUE),
  n_opposite_direction=sum(is.finite(effect_SPF_minus_GF)&effect_SPF_minus_GF*overall_effect<0,na.rm=TRUE),
  n_site_zero=sum(effect_SPF_minus_GF==0,na.rm=TRUE)),by=.(celltype_id,gene)]
de<-merge(de,direction,by=c('celltype_id','gene'),all.x=TRUE,sort=FALSE)
heter<-rbindlist(het_list,fill=TRUE)
het_attempts<-sum(model_summary[celltype_id %in%reg[n_sites>1,celltype_id],n_attempted])
heter[,q_heterogeneity:=NA_real_]
heter[is.finite(p_heterogeneity),q_heterogeneity:=p.adjust(p_heterogeneity,'BH',n=het_attempts)]
de<-merge(de,heter[,.(celltype_id,gene,F_heterogeneity=F_statistic,p_heterogeneity,q_heterogeneity)],by=c('celltype_id','gene'),all.x=TRUE,sort=FALSE)
counts<-de[,.(n_primary=sum(q_primary<.10,na.rm=TRUE),SPF_higher=sum(q_primary<.10&effect_SPF_minus_GF>0,na.rm=TRUE),
  GF_higher=sum(q_primary<.10&effect_SPF_minus_GF<0,na.rm=TRUE),n_within=sum(q_within_label<.10,na.rm=TRUE),
  min_p=safe_min(p_value),min_q=safe_min(q_primary),
  n_primary_with_opposite_sites=sum(q_primary<.10&n_opposite_direction>0,na.rm=TRUE),
  n_primary_all_sites_same=sum(q_primary<.10&n_same_direction==n_sites,na.rm=TRUE),
  n_heterogeneity=sum(q_heterogeneity<.10,na.rm=TRUE)),by=celltype_id]
checked<-merge(reg[,.(celltype_id,n_GF_animals,n_SPF_animals,n_pseudobulks)],
  model_summary[,.(celltype_id,n_GF_animals,n_SPF_animals,n_pseudobulks)],by='celltype_id',suffixes=c('_registry','_model'))
stopifnot(all(checked$n_GF_animals_registry==checked$n_GF_animals_model),
          all(checked$n_SPF_animals_registry==checked$n_SPF_animals_model),
          all(checked$n_pseudobulks_registry==checked$n_pseudobulks_model))
model_details<-copy(model_summary)
model_details[,c('n_GF_animals','n_SPF_animals','n_pseudobulks'):=NULL]
summary<-merge(reg,merge(model_details,counts,by='celltype_id'),by='celltype_id',sort=FALSE)
setorder(summary,celltype_id)
arm_summary<-de[is.finite(p_value),.(n_finite_tests=.N,n_primary_pairs=sum(q_primary<.10),
  n_primary_unique_genes=uniqueN(gene[q_primary<.10]),n_positive_labels=uniqueN(celltype_id[q_primary<.10]),
  SPF_higher=sum(q_primary<.10 & effect_SPF_minus_GF>0),GF_higher=sum(q_primary<.10 & effect_SPF_minus_GF<0)),by=analysis_arm]
hits<-de[q_primary<.10]
union<-hits[,.(n_celltypes=uniqueN(celltype_id),celltypes=paste(sort(unique(label)),collapse=' | '),
    arms=paste(sort(unique(analysis_arm)),collapse=' | '),n_SPF_higher=sum(effect_SPF_minus_GF>0),
    n_GF_higher=sum(effect_SPF_minus_GF<0),min_q=min(q_primary),min_p=min(p_value)),by=gene]
setorder(union,min_q,min_p,gene)
write_tsv(de,'tables/overall_all_genes.tsv.gz')
write_tsv(hits,'tables/overall_primary_significant.tsv')
write_tsv(union,'tables/overall_primary_gene_union.tsv')
write_tsv(de[q_within_label<.10],'tables/overall_secondary_within_label.tsv')
write_tsv(regional,'tables/regional_effects_all_genes.tsv.gz')
write_tsv(heter,'tables/heterogeneity_all_genes.tsv.gz')
write_tsv(summary,'tables/celltype_summary.tsv')
write_tsv(arm_summary,'tables/arm_summary.tsv')
write_tsv(rbindlist(diagnostic_rows),'qa/model_contrast_identity.tsv')
write_tsv(data.table(family=c('Overall primary','Regional heterogeneity'),n_attempted=c(attempted,het_attempts),
  n_finite=c(sum(is.finite(de$p_value)),sum(is.finite(heter$p_heterogeneity))),threshold=.10,
  correction='BH; failed attempts included in n and retain NA in output'),'tables/testing_families.tsv')

# Prespecified example selection: one multisite cell label per arm, including a null example if needed.
examples<-list();animals<-list();region_examples<-list();site_animals<-list()
arm_order<-c('scRNA_brain_non_neuronal','snRNA_brain_neuronal','scRNA_peripheral')
for(arm in arm_order) {
  candidates<-copy(summary[analysis_arm==arm & n_sites>1])
  setorderv(candidates,c('n_primary','min_p','celltype_id'),c(-1,1,1),na.last=TRUE)
  id<-candidates$celltype_id[1]
  gz<-copy(de[celltype_id==id & is.finite(p_value)])
  setorder(gz,q_primary,p_value,gene,na.last=TRUE)
  ex<-gz[1]
  ex[,example_status:=ifelse(q_primary<.10,'PRIMARY_SUPPORTED','EXPLORATORY_NO_PRIMARY_HIT')]
  examples[[arm]]<-ex
  m<-readRDS(file.path(root,'models',paste0(id,'.rds')))
  s<-as.data.table(m$metadata)
  stopifnot(ex$gene%in%rownames(m$voom$E))
  s[,log2CPM:=as.numeric(m$voom$E[ex$gene,pb_sample_id])]
  s[,`:=`(gene=ex$gene,label=ex$label)]
  aa<-s[,.(mean_site_log2CPM=mean(log2CPM),n_sites=.N,profiles=sum(cell_count)),
    by=.(celltype_id,label,gene,condition,canonical_animal_id)]
  animals[[arm]]<-aa
  site_animals[[arm]]<-s[,.(celltype_id,label,gene,condition,canonical_animal_id,tissue_or_region,log2CPM,cell_count,pb_sample_id)]
  rr<-copy(regional[celltype_id==id & gene==ex$gene])
  rr[,`:=`(kind='region',label=ex$label,q_heterogeneity=ex$q_heterogeneity)]
  oo<-ex[,.(celltype_id,label,gene,tissue_or_region='Overall',effect_SPF_minus_GF,ci_low,ci_high,p_value,q_primary,q_heterogeneity,kind='overall')]
  region_examples[[arm]]<-rbindlist(list(rr[,names(oo),with=FALSE],oo),fill=TRUE)
}
write_tsv(rbindlist(examples,fill=TRUE),'tables/selected_examples.tsv')
write_tsv(rbindlist(animals),'tables/example_animal_expression.tsv')
write_tsv(rbindlist(site_animals),'tables/example_site_animal_expression.tsv')
write_tsv(rbindlist(region_examples,fill=TRUE),'tables/example_region_effects.tsv')
top10<-de[is.finite(p_value)][order(celltype_id,p_value,gene),head(.SD,10L),by=celltype_id]
write_tsv(top10,'tables/top10_all93_labels.tsv')
stopifnot(nrow(summary)==93L,sum(summary$n_sites)==157L,nrow(rbindlist(animals))==18L,
          sum(summary$n_pseudobulks)==942L,all(summary$n_animals==6L),nrow(de)==93L*31414L,
          max(rbindlist(diagnostic_rows)$max_equal_site_contrast_error)<1e-8)
cat('COMPLETE:',nrow(summary),'labels;',sum(reg$n_sites>1),'multisite;',attempted,'attempts;',nrow(hits),'primary pairs;',nrow(union),'unique genes.\n')
