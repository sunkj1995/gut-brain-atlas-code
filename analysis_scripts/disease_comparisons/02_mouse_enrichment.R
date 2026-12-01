options(warn=1)
suppressPackageStartupMessages({library(data.table);library(fgsea);library(jsonlite)})
setDTthreads(2L)
options(stringsAsFactors=FALSE,warn=1)
source("paths.R")
work <- output_dir('mouse_validation')
cfg <- fromJSON(ref('mouse_enrichment.json'))
out <- file.path(work,'results');dir.create(out,showWarnings=FALSE)
logdir <- file.path(work,'logs');dir.create(logdir,showWarnings=FALSE)
writeLines(character(),file.path(logdir,'warnings.txt'))
globalCallingHandlers(warning=function(w) cat(conditionMessage(w),'\n',file=file.path(logdir,'warnings.txt'),append=TRUE))
emit <- function(x,name) fwrite(x,file.path(out,paste0(name,'.tsv')),sep='\t',na='NA')
emitgz <- function(x,name) fwrite(x,file.path(out,paste0(name,'.tsv.gz')),sep='\t',na='NA',compress='gzip')
flag <- function(x) x %in% c(TRUE,'TRUE','True','1',1L)
zscore <- function(effect,p) sign(effect)*qnorm(pmax(pmin(p/2,0.499999),1e-300),lower.tail=FALSE)
rho <- function(x,y) if(length(x)>2L && sd(x)>0 && sd(y)>0) cor(x,y,method='spearman') else NA_real_
f <- list(
  pb=input('brain_PB_complete_reanalysis.tsv.gz'),
  mast=input('MAST_brain119.tsv.gz'),
  pb_summary=ref('brain_PB_119_context_summary.tsv'),
  samples=ref('samples.tsv'),
  matching=ref('human_cell_matching.tsv'),
  updated_M239=input('M239_updated_full_gene_table.tsv'),
  orthologues=ref('mouse_human_homologs.txt'),
  human=output('original_mast/source_data/human_published_gene_effects.tsv'),
  family=ref('directional_testing_family.tsv'),
  original_gsea=output('original_mast/source_data/human_direction_GSEA_primary.tsv')
)
message('Reading frozen input statistics, without fitting models')
pb0 <- fread(f$pb);mast0 <- fread(f$mast);ps <- fread(f$pb_summary)
samples <- fread(f$samples);matching <- fread(f$matching)
orth <- fread(f$orthologues)[,.(gene=MOUSE_GENE_SYM,human_gene=toupper(HUMAN_GENE_SYM))]
human <- fread(f$human)
family <- fread(f$family)[variant=='primary' & flag(original_family_member),.(disease,human_cell_type,pathway=signature,scope)]
stopifnot(nrow(family)==31L,!anyDuplicated(family[,.(disease,human_cell_type,pathway)]))
stopifnot(!anyDuplicated(orth$gene),!anyDuplicated(orth$human_gene),uniqueN(pb0$mast_unit_id)==119L)
stopifnot(!anyDuplicated(pb0[,.(mast_unit_id,gene)]),!anyDuplicated(mast0[,.(mast_unit_id,gene)]))
meta <- unique(mast0[,.(mast_unit_id,compartment,tissue_or_region,assay_modality,celltype_major_v1_2_1,analysis_label_v1_2_1)])
stopifnot(nrow(meta)==119L,setequal(meta$mast_unit_id,pb0$mast_unit_id),all(matching$mast_unit_id %chin% meta$mast_unit_id))
stopifnot(all(meta$compartment=='brain'),all(meta[celltype_major_v1_2_1=='Neuron',assay_modality]=='snRNA'),all(meta[celltype_major_v1_2_1!='Neuron',assay_modality]=='scRNA'))
counts <- samples[mast_unit_id %chin% meta$mast_unit_id,.(n_profiles=.N,n_animals=uniqueN(canonical_animal_id),animals=paste(sort(unique(canonical_animal_id)),collapse=';'),cells=sum(cell_count)),by=.(mast_unit_id,condition)]
stopifnot(nrow(counts)==238L,all(counts$n_profiles==3L),all(counts$n_animals==3L))
emit(merge(counts,meta,by='mast_unit_id'),'state_animal_registry')
u <- fread(f$updated_M239)
ucheck <- merge(pb0[mast_unit_id=='M239'],u,by=c('mast_unit_id','gene'))
stopifnot(nrow(ucheck)==nrow(u),all.equal(ucheck$p_value.x,ucheck$p_value.y)==TRUE,all.equal(ucheck$log2FC_SPF_vs_GF.x,ucheck$log2FC_SPF_vs_GF.y)==TRUE)
stopifnot(!('M239' %chin% matching$mast_unit_id))
tech <- mast0[,.(technical=any(flag(technical_gene_flag)),flag_variants=uniqueN(flag(technical_gene_flag))),by=gene]
stopifnot(all(tech$flag_variants==1L))
unknown <- setdiff(unique(pb0$gene),tech$gene)
emit(data.table(gene=unknown),'technical_flag_unknown_genes')
stopifnot(all(tech$technical==grepl('^(mt-|Rpl|Rps|Hb[ab])',tech$gene,ignore.case=TRUE)))
tech <- rbind(tech,data.table(gene=unknown,technical=grepl('^(mt-|Rpl|Rps|Hb[ab])',unknown,ignore.case=TRUE),flag_variants=1L))
emit(tech,'complete_technical_flag_registry')
pb <- merge(pb0[is.finite(p_value)&is.finite(log2FC_SPF_vs_GF)&p_value>=0&p_value<=1],tech[technical==FALSE,.(gene)],by='gene')
pb <- merge(pb,orth,by='gene')
pb[,`:=`(PB_effect=log2FC_SPF_vs_GF,PB_rank=zscore(log2FC_SPF_vs_GF,p_value),PB_p=p_value,PB_native_rank=rank_SPF_vs_GF)]
pb <- pb[,.(mast_unit_id,gene,human_gene,PB_effect,PB_rank,PB_p,PB_native_rank,FDR,q_arm,q_all_brain)]
mast <- merge(mast0[!flag(technical_gene_flag)&is.finite(p_value)&is.finite(mast_effect_log2_GF_vs_SPF)&n_detected_total>0&p_value>=0&p_value<=1],orth,by='gene')
mast[,`:=`(MAST_effect=-mast_effect_log2_GF_vs_SPF,MAST_rank=zscore(-mast_effect_log2_GF_vs_SPF,p_value),MAST_p=p_value)]
mast <- mast[,.(mast_unit_id,gene,human_gene,MAST_effect,MAST_rank,MAST_p)]
common <- merge(mast,pb,by=c('mast_unit_id','gene','human_gene'))
stopifnot(!anyDuplicated(common[,.(mast_unit_id,gene)]),uniqueN(common$mast_unit_id)==119L)
emitgz(pb,'PB_all_eligible_state_gene_ranks')
emitgz(common,'common_state_gene_effects_and_ranks')
state <- common[,.(common_genes=.N,effect_direction_same_n=sum(sign(MAST_effect)==sign(PB_effect)),effect_direction_agreement=mean(sign(MAST_effect)==sign(PB_effect)),effect_spearman=rho(MAST_effect,PB_effect),rank_spearman=rho(MAST_rank,PB_rank),PB_native_vs_z_spearman=rho(PB_native_rank,PB_rank),MAST_median_abs_effect=median(abs(MAST_effect)),PB_median_abs_log2FC=median(abs(PB_effect))),by=mast_unit_id]
state <- merge(state,meta,by='mast_unit_id')
state <- merge(state,mast[,.(MAST_eligible_genes=.N),by=mast_unit_id],by='mast_unit_id')
state <- merge(state,pb[,.(PB_eligible_genes=.N),by=mast_unit_id],by='mast_unit_id')
emit(state,'state_concordance')
emit(state[,.(states=.N,median_common_genes=median(common_genes),median_direction_agreement=median(effect_direction_agreement),median_rank_spearman=median(rank_spearman),min_rank_spearman=min(rank_spearman),max_rank_spearman=max(rank_spearman)),by=assay_modality],'state_concordance_by_modality')
pairs <- unique(family[,.(disease,human_cell_type,scope)]);setorder(pairs,disease,human_cell_type)
allranks <- list();pairmeta <- list();pairconcord <- list()
for(i in seq_len(nrow(pairs))){
 dis <- pairs$disease[i];ct <- pairs$human_cell_type[i]
 ids <- unique(matching[disease==dis&human_cell_type==ct,mast_unit_id])
 stopifnot(length(ids)>0L)
 s <- unique(samples[mast_unit_id %chin% ids,.(canonical_animal_id,condition,cohort_id,assay_modality)])
 stopifnot(uniqueN(s$cohort_id)==1L,uniqueN(s$assay_modality)==1L,nrow(s)==6L,all(table(s$condition)==3L))
 pm <- data.table(disease=dis,human_cell_type=ct,scope=pairs$scope[i],internal_units=length(ids),mast_unit_ids=paste(sort(ids),collapse=';'),assay_modality=s$assay_modality[1],n_GF=3L,n_SPF=3L,GF_animals=paste(sort(s[condition=='GF',canonical_animal_id]),collapse=';'),SPF_animals=paste(sort(s[condition=='SPF',canonical_animal_id]),collapse=';'))
 pairmeta[[i]] <- pm
 x <- common[mast_unit_id %chin% ids,.(MAST_effect=median(MAST_effect),PB_effect=median(PB_effect),MAST_rank=median(MAST_rank),PB_rank=median(PB_rank),PB_native_rank=median(PB_native_rank),tested_units=uniqueN(mast_unit_id),tested_unit_ids=paste(sort(mast_unit_id),collapse=';')),by=.(gene,human_gene)]
 y <- pb[mast_unit_id %chin% ids,.(effect=median(PB_effect),rank_stat=median(PB_rank),native_rank=median(PB_native_rank),tested_units=uniqueN(mast_unit_id),tested_unit_ids=paste(sort(mast_unit_id),collapse=';')),by=.(gene,human_gene)]
 pairconcord[[i]] <- data.table(disease=dis,human_cell_type=ct,common_genes=nrow(x),full_PB_genes=nrow(y),effect_direction_agreement=mean(sign(x$MAST_effect)==sign(x$PB_effect)),effect_spearman=rho(x$MAST_effect,x$PB_effect),rank_spearman=rho(x$MAST_rank,x$PB_rank),MAST_median_abs_effect=median(abs(x$MAST_effect)),PB_median_abs_log2FC=median(abs(x$PB_effect)),genes_tested_in_all_matched_states=sum(x$tested_units==length(ids)))
 x[,`:=`(disease=dis,human_cell_type=ct)]
 if(i==1L)wide <- x else wide <- rbind(wide,x)
 a <- x[,.(gene,human_gene,rank_stat=MAST_rank,effect=MAST_effect,native_rank=NA_real_,tested_units,tested_unit_ids,variant='MAST_common')]
 b <- x[,.(gene,human_gene,rank_stat=PB_rank,effect=PB_effect,native_rank=PB_native_rank,tested_units,tested_unit_ids,variant='PB_common')]
 y[,variant:='PB_full_sensitivity']
 r <- rbindlist(list(a,b,y),use.names=TRUE);r[,`:=`(disease=dis,human_cell_type=ct)]
 allranks[[i]] <- r
}
ranktab <- rbindlist(allranks);pm <- rbindlist(pairmeta)
emitgz(wide,'common_aggregate_gene_effects_and_ranks')
emitgz(ranktab,'all_aggregate_rankings')
emit(pm,'matched_domain_animal_registry')
emit(merge(rbindlist(pairconcord),pm,by=c('disease','human_cell_type')),'matched_domain_concordance')
write_json(list(input_pb_rows=nrow(pb0),input_mast_rows=nrow(mast0),pb_states=119L,nonneuronal_scRNA_states=sum(meta$assay_modality=='scRNA'),neuronal_snRNA_states=sum(meta$assay_modality=='snRNA'),M239_updated_rows=nrow(ucheck),M239_exact_effect_and_p_match=TRUE,M239_in_disease_matching=FALSE,technical_flags_extended_using_verified_existing_rule=length(unknown),technical_unknown_genes=0L,common_state_gene_pairs=nrow(common),common_background_identical=TRUE,family_n=nrow(family),planned_variants=cfg$variants),file.path(out,'input_validation.json'),pretty=TRUE,auto_unbox=TRUE)
message('Input validation passed; starting fixed 31-direction enrichment families')
results <- list();registry <- list();idx <- 0L
for(v in seq_along(cfg$variants))for(i in seq_len(nrow(pairs))){
 variant <- cfg$variants[v];dis<-pairs$disease[i];ct<-pairs$human_cell_type[i]
 x <- ranktab[variant==cfg$variants[v]&disease==dis&human_cell_type==ct]
 setorderv(x,c('rank_stat','human_gene'),c(-1L,1L));stats<-setNames(x$rank_stat,x$human_gene)
 hf <- human[disease==dis&human_cell_type==ct&flag(human_primary_signature)]
 paths <- list(disease_up=hf[human_effect>0,gene],disease_down=hf[human_effect<0,gene])
 reg <- copy(family[disease==dis&human_cell_type==ct]);reg[,`:=`(variant=cfg$variants[v],signature_input_n=as.integer(lengths(paths)[pathway]),overlap_n=vapply(pathway,function(z)sum(paths[[z]] %chin% names(stats)),integer(1L)),universe_n=length(stats))]
 reg[,`:=`(testable=overlap_n>=10L&overlap_n<=5000L&universe_n>overlap_n,status='UNTESTABLE',reason='signature overlap or universe outside frozen fgsea limits')]
 reg[testable==TRUE,`:=`(status='PASS',reason='')]
 fit <- NULL
 if(any(reg$testable)){
  set.seed(as.integer(cfg$fgsea$base_seed)+1000L*v+i)
  fit <- tryCatch(fgseaMultilevel(pathways=paths[reg[testable==TRUE,pathway]],stats=stats,minSize=10L,maxSize=5000L,eps=1e-8,nPermSimple=2000L,nproc=1L,scoreType='std'),error=function(e)e)
  if(inherits(fit,'error')){reg[testable==TRUE,`:=`(status='FAILED',reason=conditionMessage(fit))];fit<-NULL}
 }
 if(!is.null(fit)){
  fit[,leadingEdge:=vapply(leadingEdge,paste,collapse=';',FUN.VALUE=character(1L))];fit[,padj:=NULL]
  reg <- merge(reg,fit,by='pathway',all.x=TRUE)
 }
 idx<-idx+1L;registry[[idx]]<-reg
 message(variant,' ',dis,' ',ct,': ',sum(reg$testable),'/',nrow(reg),' tests')
}
res<-rbindlist(registry,fill=TRUE)
stopifnot(nrow(res)==93L,all(res[, .N,by=variant]$N==31L))
res[status=='PASS'&!is.finite(pval),`:=`(status='FAILED',reason='fgsea returned nonfinite p value')]
res[,`:=`(BH_family_n=31L,aligned_NES=fifelse(pathway=='disease_up',NES,-NES))]
res[,direction_FDR_global:=p.adjust(pval,method='BH',n=31L),by=variant]
res[,direction_interpretation:=fifelse(aligned_NES>0,'disease-parallel SPF-GF','disease-inverse SPF-GF')]
res<-merge(res,pm,by=c('disease','human_cell_type','scope'),all.x=TRUE)
emit(res,'direction_GSEA_all_variants')
emit(res[status!='PASS'],'failure_registry')
orig<-fread(f$original_gsea)[,.(disease,human_cell_type,pathway,original_MAST_aligned_NES=aligned_NES,original_MAST_q=direction_FDR_global)]
compare<-merge(res,orig,by=c('disease','human_cell_type','pathway'),all.x=TRUE)
compare[,direction_same_as_original:=sign(aligned_NES)==sign(original_MAST_aligned_NES)]
emit(compare,'comparison_with_archived_MAST')
summary<-res[,.(planned=.N,tested=sum(is.finite(pval)),q05=sum(direction_FDR_global<.05,na.rm=TRUE),parallel_q05=sum(direction_FDR_global<.05&aligned_NES>0,na.rm=TRUE),inverse_q05=sum(direction_FDR_global<.05&aligned_NES<0,na.rm=TRUE)),by=variant]
emit(summary,'direction_summary')
writeLines(capture.output(sessionInfo()),file.path(logdir,'sessionInfo.txt'))
print(summary)
message('PASS: all planned rows retained; outputs include complete ranks and failure registry')
