options(warn=1)
suppressPackageStartupMessages({library(data.table);library(fgsea);library(jsonlite)})
setDTthreads(2)
source("paths.R")
out <- output_dir('transfer_validation')
emit <- function(x,n) fwrite(x,file.path(out,paste0(n,'.tsv')),sep='\t',na='NA')
flag <- function(x) tolower(as.character(x))=='true'
zrank <- function(e,p) sign(e)*qnorm(pmax(pmin(p/2,.499999),1e-300),lower.tail=FALSE)
zr <- function(m) {s<-apply(m,1,sd);sweep(sweep(m[s>0&is.finite(s),,drop=FALSE],1,rowMeans(m)[s>0&is.finite(s)],'-'),1,s[s>0&is.finite(s)],'/')}
rho <- function(x,y) if(length(x)>2 && sd(x)>0 && sd(y)>0) cor(x,y,method='spearman') else NA_real_
cfg <- fromJSON(ref('transfer_rank_implementation.json'))
mapping <- c(ASC='Astrocyte',EX='Excitatory neuron',INH='Inhibitory neuron',MG='Microglia',ODC='Oligodendrocyte',PER.END='Vascular composite')
family <- fread(ref('directional_testing_family.tsv'))[variant=='primary'&disease=='AD'&flag(eligible),.(disease,human_cell_type,signature)]
family[,test_id:=paste(disease,human_cell_type,signature,sep='|')]
stopifnot(nrow(family)==11L)
frozen <- fread(output('original_mast/source_data/human_published_gene_effects.tsv'))[disease=='AD'&flag(human_primary_signature)]
frozen[,signature:=ifelse(human_effect>0,'disease_up','disease_down')]
de <- fread(output('human_replication/results/human_donor_pseudobulk_full_DE.tsv'))
validity <- fread(output('human_replication/results/all_gene_fit_diagnostics.tsv'))
stopifnot(!anyDuplicated(validity[,.(author_class,gene)]))
de <- merge(de,validity[,.(author_class,gene,test_valid,invalid_reason=reason)],by=c('author_class','gene'),all.x=TRUE)
stopifnot(!anyNA(de$test_valid))
alias_path <- ref('source_to_analysis_aliases.tsv')
alias_gene <- function(x) x
stopifnot(file.exists(alias_path))
{
 aliases<-fread(alias_path)
 stopifnot(!anyDuplicated(aliases$independent_human_symbol),!anyDuplicated(aliases$analysis_symbol))
 alias_gene<-function(x) { k<-match(x,aliases$independent_human_symbol);x[!is.na(k)]<-aliases$analysis_symbol[k[!is.na(k)]];x }
 de[,gene:=alias_gene(gene)]
 stopifnot(!anyDuplicated(de[,.(author_class,gene)]))
}
fwrite(de,output('transfer_validation/human_donor_pseudobulk_harmonized.tsv'),sep='\t',na='NA')
emit(de[!flag(test_valid)],'invalid_gene_tests_excluded_from_ranks')
de <- de[flag(test_valid)]
de <- de[author_class %chin% names(mapping)&is.finite(logFC)&is.finite(PValue)]
stopifnot(!anyDuplicated(de[,.(author_class,gene)]),all(de$direction=='AD-minus-Control'))
de[,human_rank:=zrank(logFC,PValue)]
human_expr <- readRDS(output('human_replication/results/human_normalized_expression.rds'))
for(cl in names(human_expr)) {
 if(is.null(human_expr[[cl]])) next
 rn<-alias_gene(rownames(human_expr[[cl]]$logCPM));stopifnot(!anyDuplicated(rn))
 rownames(human_expr[[cl]]$logCPM)<-rn
}
mouse_expr <- readRDS(output('mouse_validation/animal_scores/context_normalized_expression.rds'))
mouse_rank <- fread(output('mouse_validation/results/all_aggregate_rankings.tsv.gz'))[variant=='PB_full_sensitivity'&disease=='AD']
matching <- fread(ref('human_cell_matching.tsv'))[disease=='AD']
orth <- fread(ref('mouse_human_homologs.txt'))
setnames(orth,c('MOUSE_GENE_SYM','HUMAN_GENE_SYM'),c('mouse_gene','gene'))
stopifnot(!anyDuplicated(orth$mouse_gene),!anyDuplicated(orth$gene))
orth[,technical:=grepl('^(mt-|Rpl|Rps|Hb[ab])',mouse_gene,ignore.case=TRUE)]
gr <- list(); sr <- list(); donorvals <- list(); mousevals <- list(); coverage <- list(); cors <- list(); allshared <- list()
for(k in seq_along(mapping)) {
 cl<-names(mapping)[k]; ct<-unname(mapping[k]); dd<-de[author_class==cl]
 ff<-family[human_cell_type==ct]
 stopifnot(nrow(ff)>0)
 h<-human_expr[[cl]]
 good<-nrow(dd)>0 && !is.null(h)
 if(good) {
  ds<-as.data.table(h$metadata);stopifnot(identical(colnames(h$logCPM),ds$pseudobulk_id),all(table(ds$Diagnosis)>=3))
  nAd<-sum(ds$Diagnosis=='AD');nCtrl<-sum(ds$Diagnosis=='Control')
  stats<-setNames(dd$human_rank,dd$gene);stats<-sort(stats,decreasing=TRUE)
  mm<-mouse_rank[human_cell_type==ct,.(gene=human_gene,mouse_effect=effect,mouse_rank=rank_stat,tested_units)]
  jj<-merge(mm,dd[,.(gene,human_effect=logFC,human_rank)],by='gene')
  jj[,human_cell_type:=ct];allshared[[cl]]<-jj
  cors[[cl]]<-data.table(human_cell_type=ct,n_shared_genes=nrow(jj),rank_spearman=rho(jj$mouse_rank,jj$human_rank),effect_spearman=rho(jj$mouse_effect,jj$human_effect),effect_same_sign_n=sum(sign(jj$mouse_effect)==sign(jj$human_effect)),n_ad=nAd,n_control=nCtrl,n_GF=3L,n_SPF=3L)
  hz<-zr(h$logCPM)
  ids<-sort(unique(matching[human_cell_type==ct,mast_unit_id]));stopifnot(all(ids%in%names(mouse_expr)))
  mz<-lapply(mouse_expr[ids],function(a)zr(a$logCPM))
  common_mouse<-Reduce(intersect,lapply(mz,rownames))
  shared_orth<-orth[technical==FALSE & mouse_gene%chin%common_mouse & gene%chin%rownames(hz)]
 }
 for(j in seq_len(nrow(ff))) {
  f<-ff[j]; genes<-frozen[human_cell_type==ct&signature==f$signature,gene]
  row<-copy(f);row[,`:=`(author_class=cl,signature_input_n=length(genes),status='NOT_TESTABLE',reason='Human class unavailable',pval=NA_real_,NES=NA_real_,ES=NA_real_,leadingEdge=NA_character_,n_ad=NA_integer_,n_control=NA_integer_,overlap_n=NA_integer_)]
  sc<-copy(row)[,c('pval','NES','ES','leadingEdge','overlap_n'):=NULL]
  sc[,`:=`(n_genes=0L,n_contexts=NA_integer_,human_effect=NA_real_,human_CI95_lower=NA_real_,human_CI95_upper=NA_real_,human_p=NA_real_,human_residual_df=NA_integer_,mouse_effect=NA_real_,mouse_CI95_lower=NA_real_,mouse_CI95_upper=NA_real_)]
  if(good) {
   overlap<-intersect(genes,names(stats));row[,`:=`(n_ad=nAd,n_control=nCtrl,overlap_n=length(overlap))]
   if(length(overlap)>=10 && length(overlap)<=5000 && length(overlap)<length(stats)) {
    set.seed(as.integer(cfg$fgsea$seed)+k*10+j)
    fit<-tryCatch(fgseaMultilevel(pathways=list(frozen=genes),stats=stats,minSize=10,maxSize=5000,eps=1e-8,nPermSimple=2000,nproc=1),error=function(e)e)
    if(!inherits(fit,'error') && is.finite(fit$pval[1])) row[,`:=`(status='PASS',reason='',pval=fit$pval[1],NES=fit$NES[1],ES=fit$ES[1],leadingEdge=paste(fit$leadingEdge[[1]],collapse=';'))] else row[,reason:=if(inherits(fit,'error'))conditionMessage(fit) else 'Nonfinite enrichment P value']
   } else row[,reason:='Fewer than 10 overlapping genes or invalid rank universe']
   mem<-shared_orth[gene%chin%genes];cv<-merge(data.table(gene=genes),orth,by='gene',all.x=TRUE)
   cv[,`:=`(test_id=f$test_id,human_cell_type=ct,signature=f$signature,human_variable=gene%chin%rownames(hz),mouse_all_states_variable=mouse_gene%chin%common_mouse,used_shared_score=gene%chin%mem$gene)]
   coverage[[f$test_id]]<-cv
   sc[,`:=`(n_ad=nAd,n_control=nCtrl,n_genes=nrow(mem),n_contexts=length(ids),reason='Fewer than 10 shared variable signature genes')]
   if(nrow(mem)>=10) {
    dv<-copy(ds);dv[,score:=as.numeric(colMeans(hz[mem$gene,,drop=FALSE]))]
    fit<-lm(score~Age_centered+Sex+RIN_centered+Batch+Diagnosis,data=dv)
    ci<-confint(fit,'DiagnosisAD');co<-coef(summary(fit))['DiagnosisAD',]
    stopifnot(df.residual(fit)>=3,qr(model.matrix(fit))$rank==ncol(model.matrix(fit)))
    dv[,`:=`(test_id=f$test_id,human_cell_type=ct,signature=f$signature,n_genes=nrow(mem),adjusted_residual_plus_condition=as.numeric(residuals(fit)+coef(fit)['DiagnosisAD']*(Diagnosis=='AD')))]
    donorvals[[f$test_id]]<-dv
    mv<-rbindlist(lapply(ids,function(u){a<-mouse_expr[[u]];v<-as.data.table(a$samples);v[,.(mast_unit_id,canonical_animal_id,condition,assay_modality,cohort_id,score=as.numeric(colMeans(mz[[u]][mem$mouse_gene,,drop=FALSE])))]}))
    ma<-mv[,.(score=mean(score),n_contexts=uniqueN(mast_unit_id)),by=.(canonical_animal_id,condition,assay_modality,cohort_id)]
    stopifnot(nrow(ma)==6L,all(table(ma$condition)==3L),uniqueN(ma$cohort_id)==1)
    ma[,condition:=factor(condition,levels=c('GF','SPF'))];mf<-lm(score~condition,ma);mc<-confint(mf,'conditionSPF')
    ma[,`:=`(test_id=f$test_id,human_cell_type=ct,signature=f$signature,n_genes=nrow(mem))];mousevals[[f$test_id]]<-ma
    sc[,`:=`(status='PASS',reason='',human_effect=co[1],human_CI95_lower=ci[1],human_CI95_upper=ci[2],human_p=co[4],human_residual_df=df.residual(fit),mouse_effect=unname(coef(mf)['conditionSPF']),mouse_CI95_lower=mc[1],mouse_CI95_upper=mc[2])]
   }
  }
  gr[[f$test_id]]<-row;sr[[f$test_id]]<-sc
 }
 message('Completed AD ',ct)
}
g<-rbindlist(gr,fill=TRUE);s<-rbindlist(sr,fill=TRUE)
stopifnot(nrow(g)==11L,nrow(s)==11L)
g[,`:=`(q_BH11=p.adjust(pval,'BH',n=11),aligned_NES=NES*ifelse(signature=='disease_down',-1,1),BH_family_n=11L)]
g[,expected_direction:=aligned_NES>0]
s[,`:=`(human_q_BH11=p.adjust(human_p,'BH',n=11),BH_family_n=11L)]
s[,`:=`(human_expected_direction=human_effect*ifelse(signature=='disease_down',-1,1)>0,mouse_human_effect_same_sign=sign(mouse_effect)==sign(human_effect))]
emit(g,'independent_human_signature_transfer');emit(s,'matched_signature_score_models')
emit(rbindlist(donorvals,fill=TRUE),'individual_human_donors');emit(rbindlist(mousevals,fill=TRUE),'matched_individual_mouse_animals')
emit(rbindlist(coverage,fill=TRUE),'matched_score_gene_membership');emit(rbindlist(cors),'all_gene_cross_species_concordance')
fwrite(rbindlist(allshared),file.path(out,'all_shared_gene_effects_and_ranks.tsv.gz'),sep='\t',compress='gzip')
emit(g[status!='PASS'],'transfer_failures');emit(s[status!='PASS'],'score_failures')
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
write_json(list(planned_tests=11,tested_enrichment=sum(g$status=='PASS'),expected_direction_q05=sum(g$q_BH11<.05&g$expected_direction,na.rm=TRUE),tested_scores=sum(s$status=='PASS'),score_expected_direction_q05=sum(s$human_q_BH11<.05&s$human_expected_direction,na.rm=TRUE),thresholds_unchanged=TRUE),file.path(out,'validation_summary.json'),pretty=TRUE,auto_unbox=TRUE)
print(g[,.(human_cell_type,signature,NES,q_BH11,expected_direction,status)])
print(s[,.(human_cell_type,signature,n_genes,human_effect,human_q_BH11,mouse_effect,status)])
