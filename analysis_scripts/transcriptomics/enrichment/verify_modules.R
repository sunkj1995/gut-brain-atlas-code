#!/usr/bin/env Rscript
# Frozen input replay, descriptive source tables, and fixed-k feature sensitivity.
options(stringsAsFactors=FALSE,warn=1)
if(.Platform$OS.type=='windows') Sys.setlocale('LC_CTYPE','English_United States.utf8')
Sys.setlocale('LC_COLLATE','C')
suppressPackageStartupMessages({library(data.table);library(jsonlite)})
setDTthreads(1L)
root <- normalizePath(commandArgs(TRUE)[1],winslash='/',mustWork=TRUE)
args <- commandArgs(TRUE)
if (length(args)!=3L) stop('Usage: INPUT_DIR CONFIG_JSON OUTPUT_DIR')
inp <- root; out <- args[3]; dir.create(out,recursive=TRUE,showWarnings=FALSE)
sink(file.path(out,'crm_execution.log'),split=TRUE)
cat('Started',format(Sys.time()),'\n')
cfg <- fromJSON(args[2])
read <- function(name) fread(file.path(inp,name),na.strings=c('NA',''))
write <- function(x,name) fwrite(x,file.path(out,name),sep='\t',na='NA')
u <- read('corrected157_CRM_membership.tsv')
saved <- read('corrected157_CRM_feature_matrix.tsv.gz')
features <- read('corrected157_CRM_recurrent_features.tsv')
g <- read('MAST_ranked_GSEA_scope157_corrected.tsv.gz')
anchors <- read('Fig2G_pathway_selection_registry.tsv')
metadata <- read('geneset_metadata_all_databases.tsv')
bundle <- readRDS(file.path(inp,'ranked_gsea_genesets_v1_0.rds'))
old <- readRDS(file.path(inp,'corrected157_CRM_clustering.rds'))
stopifnot(nrow(u)==157L,uniqueN(u$mast_unit_id)==157L,!anyDuplicated(g,by=c('mast_unit_id','database','pathway')),
          setequal(u$mast_unit_id,saved$mast_unit_id),!anyDuplicated(metadata,by=c('database','pathway')))
cat('Frozen GSEA rows',nrow(g),'\n')

# Reproduce feature recurrence, construction, original priority order and Ward.D2.
rec <- g[GSEA_FDR_lt_0_10==TRUE,.(units=uniqueN(mast_unit_id)),by=.(database,pathway)]
selected <- rec[units>=2L][order(database,-units,pathway)][,head(.SD,250L),by=database]
cmp <- merge(selected,features,by=c('database','pathway'),all=TRUE,suffixes=c('_new','_saved'))
stopifnot(nrow(cmp)==548L,all(cmp$units_new==cmp$units_saved))
ms <- merge(g,selected[,.(database,pathway)],by=c('database','pathway'))
ms[,`:=`(feature=paste(database,pathway,sep='::'),value=fifelse(GSEA_FDR_lt_0_10,NES,0))]
matdt <- dcast(ms,mast_unit_id~feature,value.var='value',fill=0)
matdt <- matdt[match(saved$mast_unit_id,mast_unit_id)]
stopifnot(identical(names(matdt),names(saved)),identical(matdt$mast_unit_id,saved$mast_unit_id))
mat <- as.matrix(matdt[,!'mast_unit_id']);rownames(mat)<-matdt$mast_unit_id
savedmat <- as.matrix(saved[,!'mast_unit_id'])
matrix_error <- max(abs(mat-savedmat))
stopifnot(matrix_error<1e-12)
ps <- g[,.(n_sig=sum(GSEA_FDR_lt_0_10),max_nes=max(abs(NES),na.rm=TRUE)),by=mast_unit_id]
uu <- merge(u,ps,by='mast_unit_id',sort=FALSE)
zsafe <- function(x) if(sd(x)==0) rep(0,length(x)) else as.numeric(scale(x))
uu[,reproduced_priority:=.35*zsafe(log1p(DE_genes))+.15*zsafe(DE_genes/genes_tested)+.30*zsafe(log1p(n_sig))+.20*zsafe(max_nes)]
setorder(uu,-reproduced_priority,-DE_genes,mast_unit_id)
stopifnot(identical(uu$mast_unit_id,saved$mast_unit_id))
active <- rowSums(abs(mat))>0
scaled <- t(scale(t(mat[active,,drop=FALSE])));scaled[!is.finite(scaled)]<-0
hc <- hclust(dist(scaled),method='ward.D2')
k <- max(2L,min(12L,round(sqrt(sum(active)/2))))
cl <- cutree(hc,k=k)
newcrm <- sprintf('CRM%02d',cl);names(newcrm)<-names(cl)
membership_match <- all(newcrm[u[!is.na(CRM),mast_unit_id]]==u[!is.na(CRM),CRM])
scaled_error <- max(abs(scaled-old$scaled[rownames(scaled),colnames(scaled)]))
tree_merge_match <- identical(hc$merge,old$hc$merge)
tree_height_error <- max(abs(hc$height-old$hc$height))
stopifnot(sum(active)==141L,k==8L,membership_match,scaled_error<1e-10,tree_merge_match,tree_height_error<1e-8,
          setequal(rownames(mat)[!active],u[is.na(CRM),mast_unit_id]))
write(u,'crm_membership_frozen.tsv')
write(matdt,'construction_matrix_original_GF_NES_157x548.tsv.gz')
oriented <- copy(matdt);oriented[,(names(oriented)[-1]):=lapply(.SD,function(x)-x),.SDcols=-1L]
write(oriented,'construction_matrix_SPF_minus_GF_157x548.tsv.gz')
write(data.table(mast_unit_id=rownames(scaled),-scaled,check.names=FALSE),'construction_row_z_SPF_minus_GF_141x548.tsv.gz')
saveRDS(list(hc=hc,k=k,scaled=scaled,active=active),file.path(out,'crm_reproduced_clustering.rds'))

# Identity uses database/version/stable source ID, never an unqualified display name.
features <- merge(features,metadata,by=c('database','pathway'),all.x=TRUE,sort=FALSE)
features[,`:=`(feature=paste(database,pathway,sep='::'),identity_key=paste(database,db_version,pathway_id,sep='::'))]
features[,original_matrix_column:=match(feature,colnames(mat))]
setorder(features,original_matrix_column)
stopifnot(!anyNA(features$pathway_id),!anyDuplicated(features$identity_key))
write(features,'feature_registry_548.tsv')
gene_members <- rbindlist(lapply(seq_len(nrow(features)),function(i){
 f<-features[i];data.table(feature=f$feature,identity_key=f$identity_key,database=f$database,db_version=f$db_version,pathway_id=f$pathway_id,gene=bundle$pathways[[f$database]][[f$pathway]])
}))
write(gene_members,'all_feature_member_genes.tsv.gz')
long <- merge(CJ(mast_unit_id=u$mast_unit_id,feature=features$feature),
              ms[,.(mast_unit_id,feature,NES,pval,padj,size,leadingEdge,GSEA_FDR_lt_0_10,test_record_present=TRUE)],
              by=c('mast_unit_id','feature'),all.x=TRUE,sort=FALSE)
long[,status:=fcase(is.na(test_record_present),'NOT_TESTED',!is.finite(NES)|!is.finite(pval)|!is.finite(padj),'UNESTIMABLE',GSEA_FDR_lt_0_10==TRUE,'TESTED_SUPPORTED',default='TESTED_NOT_SUPPORTED')]
long[,`:=`(testable=status %chin% c('TESTED_SUPPORTED','TESTED_NOT_SUPPORTED'),supported=status=='TESTED_SUPPORTED',NES_SPF_minus_GF=-NES)]
long[,construction_SPF_minus_GF:=fifelse(supported,-NES,0)]
long[,heatmap_value_NA_masked:=fifelse(testable,construction_SPF_minus_GF,NA_real_)]
long <- merge(long,u[,.(mast_unit_id,CRM,response_module,context_index,context_label,compartment,tissue_or_region,region_short,assay_modality,lineage_group,analysis_arm)],by='mast_unit_id',sort=FALSE)
long <- merge(long,features[,.(feature,database,pathway,pathway_id,db_version,identity_key,original_matrix_column)],by='feature',sort=FALSE)
setorder(long,context_index,original_matrix_column)
write(long,'all157_by548_features_with_testability.tsv.gz')
wide <- function(value,name) {
 d<-dcast(long,mast_unit_id~feature,value.var=value)
 d<-d[match(u$mast_unit_id,mast_unit_id)]
 write(d,name)
}
wide('NES_SPF_minus_GF','raw_NES_SPF_minus_GF_157x548.tsv.gz')
wide('status','testability_status_mask_157x548.tsv.gz')
wide('testable','testability_boolean_mask_157x548.tsv.gz')
wide('heatmap_value_NA_masked','masked_construction_SPF_minus_GF_157x548.tsv.gz')
write(long[,.(n=.N),by=status],'construction_missingness_summary.tsv')
write(long[status %chin% c('NOT_TESTED','UNESTIMABLE')],'missing_or_unestimable_features.tsv.gz')
rowmeta <- merge(u,long[,.(N_features=.N,N_testable=sum(testable),N_supported=sum(supported),N_pos=sum(supported&NES_SPF_minus_GF>0,na.rm=TRUE),N_neg=sum(supported&NES_SPF_minus_GF<0,na.rm=TRUE),N_unestimable=sum(status=='UNESTIMABLE'),N_not_tested=sum(status=='NOT_TESTED')),by=mast_unit_id],by='mast_unit_id',sort=FALSE)
setorder(rowmeta,context_index);write(rowmeta,'all157_row_annotations.tsv')

# Preserve the original 14-anchor registry, including the one non-input pathway.
old_anchors <- merge(anchors,metadata[,.(database,pathway,pathway_id,db_version)],by=c('database','pathway'),all.x=TRUE,sort=FALSE)
old_anchors[,`:=`(feature=paste(database,pathway,sep='::'),identity_key=paste(database,db_version,pathway_id,sep='::'))]
old_anchors[,in_clustering_matrix:=feature %chin% features$feature]
setorder(old_anchors,pathway_order);write(old_anchors,'original14_anchor_identity_and_eligibility.tsv')
oldg<-merge(g,old_anchors[,.(database,pathway,feature)],by=c('database','pathway'),sort=FALSE)
old_detail<-merge(CJ(mast_unit_id=u$mast_unit_id,feature=old_anchors$feature),oldg[,.(mast_unit_id,feature,NES_SPF_minus_GF=-NES,pval,padj,leadingEdge,test_record_present=TRUE)],by=c('mast_unit_id','feature'),all.x=TRUE)
old_detail[,test_status:=fcase(is.na(test_record_present),'NOT_TESTED',!is.finite(NES_SPF_minus_GF)|!is.finite(pval)|!is.finite(padj),'UNESTIMABLE',padj<.1,'TESTED_SUPPORTED',default='TESTED_NOT_SUPPORTED')]
old_detail<-merge(old_detail,u[,.(mast_unit_id,CRM,response_module,context_index)],by='mast_unit_id',sort=FALSE)
old_detail<-merge(old_detail,old_anchors,by='feature',sort=FALSE)
setorder(old_detail,context_index,pathway_order);write(old_detail,'original14_anchor_member_evidence.tsv.gz')
write(old_detail[,.(N_members=.N,N_testable=sum(test_status %chin% c('TESTED_SUPPORTED','TESTED_NOT_SUPPORTED')),n_pos=sum(test_status=='TESTED_SUPPORTED'&NES_SPF_minus_GF>0,na.rm=TRUE),n_neg=sum(test_status=='TESTED_SUPPORTED'&NES_SPF_minus_GF<0,na.rm=TRUE),n_unavailable=sum(test_status %chin% c('NOT_TESTED','UNESTIMABLE'))),by=.(response_module,feature,database,pathway,pathway_id,db_version,in_clustering_matrix)],'original14_anchor_module_signed_support.tsv')
ranked <- read('corrected157_CRM_all_ranked_pathways.tsv.gz')
ranked <- merge(ranked,features[,.(database,pathway,feature,pathway_id,db_version,identity_key)],by=c('database','pathway'),sort=FALSE)
setorder(ranked,CRM,module_pathway_rank)
chosen <- ranked[,head(.SD,3L),by=CRM]
chosen[,module_eligible_selection_rank:=seq_len(.N),by=CRM]
write(chosen,'display_top3_per_module_selection_24anchors.tsv')
anchors <- chosen[,.(selected_by_CRM=paste(CRM,collapse=';'),selected_original_ranks=paste(paste0(CRM,':',module_pathway_rank),collapse=';')),by=.(database,pathway,feature,pathway_id,db_version,identity_key)]
anchors[,`:=`(pathway_order=seq_len(.N),main_display=TRUE,pathway_label=tools::toTitleCase(tolower(gsub('_',' ',sub('^(HALLMARK|REACTOME|GOBP)_','',pathway)))))]
stopifnot(!anyNA(anchors$feature),!anyDuplicated(anchors$identity_key),all(anchors$feature %chin% features$feature),uniqueN(chosen$CRM)==8L)
anchors[,selection_rule:='Original ranking restricted to actual548 features, top3 per CRM, exact database/version/ID duplicates collapsed; rule amended because one original14 anchor was not a clustering input']
write(anchors,'display_features.tsv')
display <- merge(long[feature %chin% anchors$feature],anchors[,.(feature,pathway_order,selected_by_CRM,pathway_label)],by='feature',sort=FALSE)
setorder(display,context_index,pathway_order)
stopifnot(nrow(display)==157L*nrow(anchors));write(display,'display_member_heatmap_long.tsv')
write(dcast(display,mast_unit_id~feature,value.var='construction_SPF_minus_GF')[match(u$mast_unit_id,mast_unit_id)],'display_member_heatmap_construction_SPF_minus_GF.tsv')
write(dcast(display,mast_unit_id~feature,value.var='heatmap_value_NA_masked')[match(u$mast_unit_id,mast_unit_id)],'display_member_heatmap_SPF_minus_GF_masked.tsv')

# Per-module signed support retains discordant members and the testable denominator.
support <- long[,.(N_members=.N,N_testable=sum(testable),n_pos=sum(supported&NES_SPF_minus_GF>0,na.rm=TRUE),n_neg=sum(supported&NES_SPF_minus_GF<0,na.rm=TRUE),n_supported_zero=sum(supported&NES_SPF_minus_GF==0,na.rm=TRUE),n_tested_not_supported=sum(status=='TESTED_NOT_SUPPORTED'),n_unestimable=sum(status=='UNESTIMABLE'),n_not_tested=sum(status=='NOT_TESTED'),median_supported_NES=if(any(supported))median(NES_SPF_minus_GF[supported])else NA_real_),by=.(response_module,feature,database,pathway,pathway_id,db_version)]
support[,`:=`(pos_fraction_of_testable=fifelse(N_testable>0,n_pos/N_testable,NA_real_),neg_fraction_of_testable=fifelse(N_testable>0,n_neg/N_testable,NA_real_),opposite_supported_directions=n_pos>0 & n_neg>0)]
stopifnot(all(support$n_pos+support$n_neg+support$n_supported_zero<=support$N_testable),all(support$N_testable+support$n_unestimable+support$n_not_tested==support$N_members))
write(support,'module_signed_support_all548.tsv.gz')
ss <- merge(support[feature %chin% anchors$feature],anchors[,.(feature,pathway_order,selected_by_CRM)],by='feature',sort=FALSE)
setorder(ss,response_module,pathway_order);write(ss,'module_signed_support_display.tsv')
scope <- u[,.(N_contexts=.N,N_brain=sum(compartment=='brain'),N_gut=sum(compartment=='gut'),N_blood=sum(compartment=='blood'),N_skull_marrow=sum(compartment=='skull_bone_marrow'),regions=paste(sort(unique(region_short)),collapse=';'),lineages=paste(sort(unique(lineage_group)),collapse=';'),modalities=paste(sort(unique(assay_modality)),collapse=';')),by=response_module]
scope[,scope_label:=fcase(N_brain==N_contexts,'brain only',N_brain>0 & N_gut>0 & (N_blood+N_skull_marrow)>0,'brain-gut-other peripheral',N_brain>0 & N_gut>0,'brain-gut',N_brain>0,'brain-other peripheral',default='peripheral only')]
write(scope,'module_tissue_scope.tsv')

# Leading-edge evidence and overlap, including original potentially misleading labels.
sig <- display[supported==TRUE]
drivers <- sig[,.(gene=unique(strsplit(leadingEdge,';',fixed=TRUE)[[1]])),by=.(feature,mast_unit_id,response_module,NES_SPF_minus_GF)]
drivers <- drivers[!is.na(gene)&nzchar(gene)]
drivers[,ribosomal_symbol_family:=grepl('^(Rpl|Rps)',gene)&!grepl('^Rps6k',gene)]
write(drivers,'display_leading_edge_members.tsv.gz')
driver_counts <- drivers[,.(supporting_contexts=uniqueN(mast_unit_id),n_pos_contexts=uniqueN(mast_unit_id[NES_SPF_minus_GF>0]),n_neg_contexts=uniqueN(mast_unit_id[NES_SPF_minus_GF<0]),ribosomal_symbol_family=any(ribosomal_symbol_family)),by=.(feature,gene)]
setorder(driver_counts,feature,-supporting_contexts,gene);write(driver_counts,'display_leading_edge_gene_recurrence.tsv')
module_drivers<-drivers[,.(supporting_contexts=uniqueN(mast_unit_id),n_pos_contexts=uniqueN(mast_unit_id[NES_SPF_minus_GF>0]),n_neg_contexts=uniqueN(mast_unit_id[NES_SPF_minus_GF<0]),ribosomal_symbol_family=any(ribosomal_symbol_family)),by=.(response_module,feature,gene)]
setorder(module_drivers,response_module,feature,-supporting_contexts,gene)
write(module_drivers,'module_feature_leading_edge_gene_recurrence.tsv.gz')
driver_summary <- drivers[,.(n_significant_contexts=uniqueN(mast_unit_id),n_union_leading_edge=uniqueN(gene),n_union_ribosomal=uniqueN(gene[ribosomal_symbol_family]),ribosomal_union_fraction=uniqueN(gene[ribosomal_symbol_family])/uniqueN(gene),n_gene_context_leading_edge=.N,n_ribosomal_gene_context=sum(ribosomal_symbol_family),ribosomal_gene_context_fraction=mean(ribosomal_symbol_family)),by=feature]
top <- driver_counts[,.(top_drivers=paste(head(gene,20L),collapse=';'),top_driver_context_counts=paste(head(paste0(gene,':',supporting_contexts),20L),collapse=';')),by=feature]
rename <- merge(anchors,driver_summary,by='feature',all.x=TRUE,sort=FALSE)
rename <- merge(rename,top,by='feature',all.x=TRUE,sort=FALSE)
rename[,`:=`(proposed_summary_label=pathway_label,rename_basis='Original functional label retained; interpret as transcriptomic gene-set enrichment, not activity or causality')]
label_map <- c(
 REACTOME_RIBOSOME_ASSOCIATED_QUALITY_CONTROL='Ribosome-associated quality-control genes',
 REACTOME_REGULATION_OF_EXPRESSION_OF_SLITS_AND_ROBOS='Translation-linked SLIT/ROBO expression gene set',
 REACTOME_SRP_DEPENDENT_COTRANSLATIONAL_PROTEIN_TARGETING_TO_MEMBRANE='SRP-dependent targeting and translation genes',
 REACTOME_EUKARYOTIC_TRANSLATION_ELONGATION='Translation-elongation genes',
 REACTOME_INFLUENZA_INFECTION='Translation-rich influenza-annotated gene set',
 HALLMARK_ALLOGRAFT_REJECTION='Allograft-associated immune-response genes')
rename[pathway %chin% names(label_map),proposed_summary_label:=unname(label_map[pathway])]
rename[pathway %chin% names(label_map)[1:5],rename_basis:='Interpretive label proposed from saved pathway membership and observed leading-edge recurrence; original pathway/ID retained; see overlap and ribosomal fractions; does not establish infection, antiviral response, or axon-guidance mechanism']
rename[pathway=='HALLMARK_ALLOGRAFT_REJECTION',rename_basis:='MSigDB Hallmark immune-response set; no graft experiment or rejection phenotype implied']
setorder(rename,pathway_order);write(rename,'pathway_identity_driver_rename_registry.tsv')
sets <- split(gene_members$gene,gene_members$feature)
edges <- split(drivers$gene,drivers$feature);edges<-lapply(edges,unique)
pairs <- combn(anchors$feature,2,simplify=FALSE)
overlap <- rbindlist(lapply(pairs,function(pair){
 x<-sets[[pair[1]]];y<-sets[[pair[2]]];lx<-edges[[pair[1]]];ly<-edges[[pair[2]]]
 both<-merge(sig[feature==pair[1],.(mast_unit_id,left_LE=leadingEdge,left_NES=NES_SPF_minus_GF)],sig[feature==pair[2],.(mast_unit_id,right_LE=leadingEdge,right_NES=NES_SPF_minus_GF)],by='mast_unit_id')
 same<-both[sign(left_NES)==sign(right_NES)]
 vals<-if(nrow(same))vapply(seq_len(nrow(same)),function(j){a<-strsplit(same$left_LE[j],';',fixed=TRUE)[[1]];b<-strsplit(same$right_LE[j],';',fixed=TRUE)[[1]];length(intersect(a,b))/min(length(a),length(b))},numeric(1))else numeric()
 data.table(left_feature=pair[1],right_feature=pair[2],left_member_genes=length(x),right_member_genes=length(y),shared_member_genes=length(intersect(x,y)),member_jaccard=length(intersect(x,y))/length(union(x,y)),member_overlap=length(intersect(x,y))/min(length(x),length(y)),left_LE_genes=length(lx),right_LE_genes=length(ly),shared_LE_genes=length(intersect(lx,ly)),LE_jaccard=length(intersect(lx,ly))/length(union(lx,ly)),LE_overlap=length(intersect(lx,ly))/min(length(lx),length(ly)),both_supported_contexts=nrow(both),same_direction_contexts=nrow(same),opposite_direction_contexts=nrow(both)-nrow(same),same_context_same_direction_median_LE_overlap=if(length(vals))median(vals)else NA_real_,shared_member_gene_list=paste(sort(intersect(x,y)),collapse=';'),shared_LE_gene_list=paste(sort(intersect(lx,ly)),collapse=';'))
}))
overlap[,redundancy_flag_080:=member_overlap>=.8 & LE_overlap>=.8]
write(overlap,'display_pathway_member_and_leading_edge_overlap.tsv')
# Descriptive connected overlap groups; individual IDs/tests/counts stay separate.
remaining<-anchors$feature;groups<-list();group_index<-0L
while(length(remaining)) {
 group_index<-group_index+1L;component<-remaining[1]
 repeat {
  links<-overlap[redundancy_flag_080==TRUE & (left_feature %chin% component | right_feature %chin% component)]
  added<-unique(c(component,links$left_feature,links$right_feature))
  if(length(added)==length(component))break
  component<-added
 }
 remaining<-setdiff(remaining,component)
 z<-rename[feature %chin% component];setorder(z,-n_significant_contexts,pathway_id,identity_key)
 label<-z$proposed_summary_label[1]
 if(nrow(z)>1L && all(z$ribosomal_gene_context_fraction>.5))label<-'Overlapping ribosomal and translation gene sets'
 if(all(grepl('STEROID_HORMONE|RESPONSE_TO_LIPID',z$pathway)))label<-'Overlapping steroid/lipid-response gene sets'
 if(nrow(z)>1L && all(grepl('SYNAPSE_ORGANIZATION',z$pathway)))label<-'Overlapping synapse-organization gene sets'
 z[,`:=`(descriptive_overlap_group=sprintf('FG%02d',group_index),overlap_group_label=label,group_representative_feature=z$feature[1],is_group_representative=feature==z$feature[1],group_member_features=.N,group_scope='Connected components of member-gene and pooled leading-edge overlap >=0.80; not new tests, mechanisms, or CRM assignments')]
 groups[[group_index]]<-z
}
group_table<-rbindlist(groups)
write(group_table,'display_feature_overlap_groups.tsv')
representatives<-group_table[is_group_representative==TRUE]
short_labels<-c(
 REACTOME_SRP_DEPENDENT_COTRANSLATIONAL_PROTEIN_TARGETING_TO_MEMBRANE='Ribosomal/translation genes',
 GOBP_RESPONSE_TO_STEROID_HORMONE='Steroid/lipid response',
 HALLMARK_OXIDATIVE_PHOSPHORYLATION='Oxidative phosphorylation',
 HALLMARK_ALLOGRAFT_REJECTION='Allograft-associated immune genes',
 HALLMARK_CHOLESTEROL_HOMEOSTASIS='Cholesterol homeostasis',
 HALLMARK_UNFOLDED_PROTEIN_RESPONSE='Unfolded-protein response (H)',
 REACTOME_UNFOLDED_PROTEIN_RESPONSE_UPR='Unfolded-protein response (R)',
 HALLMARK_MTORC1_SIGNALING='mTORC1-associated genes',
 GOBP_REGULATION_OF_TRANS_SYNAPTIC_SIGNALING='Trans-synaptic signaling genes',
 GOBP_SYNAPSE_ORGANIZATION='Synapse-organization genes',
 GOBP_SUBSTANTIA_NIGRA_DEVELOPMENT='Nigral-development gene set',
 HALLMARK_KRAS_SIGNALING_UP='KRAS-upregulated gene set')
representatives[,`:=`(display_order=seq_len(.N),display_label_short=unname(short_labels[pathway]),representative_rule='Most significant contexts in original157; tie stable pathway ID then database/version/ID; descriptive overlap group only; all statistics remain those of this exact representative pathway')]
stopifnot(!anyNA(representatives$display_label_short),all(nchar(representatives$display_label_short)<=34L))
mapping<-group_table[,.(all_group_identity_keys=paste(identity_key,collapse=';'),all_group_features=paste(feature,collapse=';'),all_group_pathways=paste(pathway,collapse=';')),by=descriptive_overlap_group]
representatives<-merge(representatives,mapping,by='descriptive_overlap_group',sort=FALSE)
setorder(representatives,display_order)
write(representatives,'display_functional_representatives.tsv')
rep_support<-merge(support,representatives[,.(feature,descriptive_overlap_group,display_order,display_label_short,group_member_features,all_group_identity_keys)],by='feature',sort=FALSE)
setorder(rep_support,response_module,display_order)
write(rep_support,'module_signed_support_functional_representatives.tsv')

# Twenty pre-fixed feature subsamples; no biological observation is resampled.
ari <- function(a,b) {
 tab<-table(a,b);choose2<-function(x)x*(x-1)/2
 obs<-sum(choose2(tab));sa<-sum(choose2(rowSums(tab)));sb<-sum(choose2(colSums(tab)));expected<-sa*sb/choose2(sum(tab))
 (obs-expected)/((sa+sb)/2-expected)
}
orig <- cl; db <- sub('::.*','',colnames(mat));ids<-names(orig)
runs<-list();modules<-list();assignments<-list();sampled_features<-list()
consensus<-matrix(0,length(ids),length(ids),dimnames=list(ids,ids))
for(seed in cfg$structural_sensitivity$seeds) {
 set.seed(seed)
 cols<-unlist(lapply(split(seq_len(ncol(mat)),db),function(ix)sort(sample(ix,max(1L,floor(.8*length(ix))),replace=FALSE))),use.names=FALSE)
 x<-mat[ids,cols,drop=FALSE];zero<-apply(x,1,sd)==0
 z<-t(scale(t(x)));z[!is.finite(z)]<-0
 fit<-cutree(hclust(dist(z),method='ward.D2'),k=8L)
 runs[[as.character(seed)]]<-data.table(seed=seed,n_features=length(cols),n_original_contexts=length(ids),n_zero_variance_rows=sum(zero),zero_variance_ids=paste(ids[zero],collapse=';'),fixed_k=8L,adjusted_rand=ari(orig,fit))
 modules[[as.character(seed)]]<-rbindlist(lapply(sort(unique(orig)),function(m){
  vals<-vapply(sort(unique(fit)),function(s){aa<-ids[orig==m];bb<-ids[fit==s];length(intersect(aa,bb))/length(union(aa,bb))},numeric(1));best<-which.max(vals);aa<-ids[orig==m];bb<-ids[fit==best]
  data.table(seed=seed,CRM=sprintf('CRM%02d',m),best_candidate_cluster=best,Jaccard=max(vals),original_n=length(aa),candidate_n=length(bb),intersection_n=length(intersect(aa,bb)),union_n=length(union(aa,bb)))
 }))
 assignments[[as.character(seed)]]<-data.table(seed=seed,mast_unit_id=ids,original_CRM=sprintf('CRM%02d',orig),candidate_cluster=as.integer(fit[ids]))
 sampled_features[[as.character(seed)]]<-data.table(seed=seed,feature=colnames(mat)[cols])
 consensus<-consensus+outer(fit[ids],fit[ids],'==')
}
consensus<-consensus/length(cfg$structural_sensitivity$seeds)
run_table<-rbindlist(runs);module_table<-rbindlist(modules)
write(run_table,'structural_sensitivity_runs.tsv');write(module_table,'structural_sensitivity_module_runs.tsv')
write(rbindlist(assignments),'structural_sensitivity_candidate_assignments_NOT_NEW_MEMBERSHIP.tsv')
write(rbindlist(sampled_features),'structural_sensitivity_sampled_features.tsv.gz')
write(module_table[,.(n_runs=.N,mean_Jaccard=mean(Jaccard),median_Jaccard=median(Jaccard),min_Jaccard=min(Jaccard),max_Jaccard=max(Jaccard)),by=CRM],'structural_sensitivity_module_summary.tsv')
context_stability<-rbindlist(lapply(ids,function(id){
 inside<-ids[orig==orig[id]&ids!=id];outside<-ids[orig!=orig[id]]
 data.table(mast_unit_id=id,CRM=sprintf('CRM%02d',orig[id]),N_original_peers=length(inside),mean_within_original_CRM_coassignment=if(length(inside))mean(consensus[id,inside])else NA_real_,max_outside_original_CRM_coassignment=max(consensus[id,outside]))
}))
write(context_stability,'structural_sensitivity_context_summary.tsv')
write(data.table(mast_unit_id=ids,consensus,check.names=FALSE),'structural_sensitivity_pairwise_consensus.tsv.gz')
# Separate missingness diagnostic: complete original feature columns only.
complete_features <- long[mast_unit_id %chin% ids,.(all_testable=all(testable),N_contexts=.N),by=feature][all_testable==TRUE & N_contexts==length(ids),feature]
complete_features <- colnames(mat)[colnames(mat) %chin% complete_features]
write(data.table(feature=complete_features),'missingness_sensitivity_complete_features.tsv')
mx<-mat[ids,complete_features,drop=FALSE]
mzero<-if(ncol(mx)>1L)apply(mx,1,sd)==0 else rep(TRUE,length(ids))
mz<-if(ncol(mx)>1L)t(scale(t(mx)))else mx;mz[!is.finite(mz)]<-0
distinct<-nrow(unique(mz))
if(length(complete_features)>=8L & distinct>=8L) {
 mfit<-cutree(hclust(dist(mz),method='ward.D2'),k=8L)
 mmodules<-rbindlist(lapply(sort(unique(orig)),function(m){
  vals<-vapply(sort(unique(mfit)),function(s){aa<-ids[orig==m];bb<-ids[mfit==s];length(intersect(aa,bb))/length(union(aa,bb))},numeric(1));best<-which.max(vals);aa<-ids[orig==m];bb<-ids[mfit==best]
  data.table(CRM=sprintf('CRM%02d',m),best_candidate_cluster=best,Jaccard=max(vals),original_n=length(aa),candidate_n=length(bb),intersection_n=length(intersect(aa,bb)),union_n=length(union(aa,bb)))
 }))
 write(mmodules,'missingness_sensitivity_module_Jaccard.tsv')
 write(data.table(mast_unit_id=ids,original_CRM=sprintf('CRM%02d',orig),complete_feature_candidate_cluster=as.integer(mfit[ids])),'missingness_sensitivity_candidate_assignments_NOT_NEW_MEMBERSHIP.tsv')
 misscheck<-data.table(status='EXECUTED_STRUCTURAL_SENSITIVITY',n_complete_features=length(complete_features),n_contexts=length(ids),n_distinct_row_patterns=distinct,n_zero_variance_rows=sum(mzero),zero_variance_ids=paste(ids[mzero],collapse=';'),fixed_k=8L,adjusted_rand=ari(orig,mfit),imputation_used=FALSE,original_membership_changed=FALSE)
} else misscheck<-data.table(status='BLOCKED_INSUFFICIENT_COMPLETE_FEATURES_OR_PATTERNS',n_complete_features=length(complete_features),n_contexts=length(ids),n_distinct_row_patterns=distinct,n_zero_variance_rows=sum(mzero),zero_variance_ids=paste(ids[mzero],collapse=';'),fixed_k=8L,adjusted_rand=NA_real_,imputation_used=FALSE,original_membership_changed=FALSE)
write(misscheck,'missingness_sensitivity_summary.tsv')
validation <- list(status='PASS',source_models_rerun=FALSE,MAST_or_fgsea_rerun=FALSE,
 original_matrix_shape=dim(mat),matrix_max_abs_error=matrix_error,original_priority_order_identical=TRUE,
 reproduced_k=k,active=sum(active),unassigned=sum(!active),all_frozen_membership_ids_identical=membership_match,
 row_scaled_max_abs_error=scaled_error,original_tree_merge_identical=tree_merge_match,tree_height_max_abs_error=tree_height_error,
 database_version=bundle$msigdb_version,library_schema=bundle$schema_version,
 original_exact_display_id_duplicates_removed=16-nrow(old_anchors),original_anchors_outside_clustering=sum(!old_anchors$in_clustering_matrix),
 revised_exact_display_id_duplicates_removed=nrow(chosen)-nrow(anchors),display_unique_features=nrow(anchors),display_records=nrow(display),
 original_selected_matrix_status=as.data.frame(long[,.(n=.N),by=status]),
 structural_runs=nrow(run_table),structural_ARI_range=range(run_table$adjusted_rand),structural_ARI_median=median(run_table$adjusted_rand),
 complete_feature_missingness_sensitivity=as.data.frame(misscheck),
 formal_membership_changed=FALSE,biological_resampling=FALSE)
write_json(validation,file.path(out,'validation.json'),pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
cat(toJSON(validation,pretty=TRUE,auto_unbox=TRUE),'\nCompleted',format(Sys.time()),'\n')
sink()
