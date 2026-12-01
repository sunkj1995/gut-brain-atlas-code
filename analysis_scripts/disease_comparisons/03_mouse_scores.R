# Reuse the existing context-specific edgeR normalization and gene-z score.
suppressPackageStartupMessages({library(edgeR); library(data.table); library(Matrix)})
setDTthreads(2)
source("paths.R")
out <- output_dir('mouse_validation/animal_scores')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
flag <- function(x) tolower(as.character(x))=='true'
b <- readRDS(input('primary157_pseudobulk_counts.rds'))
samples <- fread(ref('samples.tsv'))
stopifnot(!b$scRNA_snRNA_pooled,identical(colnames(b$counts),samples$pb_sample_id),
          all(Matrix::colSums(b$counts)==samples$raw_library_size))
family <- fread(ref('directional_testing_family.tsv'))[variant=='primary' & flag(eligible)]
stopifnot(nrow(family)==31)
family[,test_id:=paste(disease,human_cell_type,signature,sep='|')]
mapping <- fread(ref('human_cell_matching.tsv'))
orth <- fread(ref('mouse_human_homologs.txt'))
setnames(orth,c('MOUSE_GENE_SYM','HUMAN_GENE_SYM'),c('mouse_gene','gene'))
stopifnot(!anyDuplicated(orth$mouse_gene),!anyDuplicated(orth$gene))
human <- fread(output('original_mast/source_data/human_published_gene_effects.tsv'))[flag(human_primary_signature)]
human[,signature:=ifelse(human_effect>0,'disease_up','disease_down')]
sets <- merge(family[,.(test_id,disease,human_cell_type,signature)],human[,.(disease,human_cell_type,signature,gene)],by=c('disease','human_cell_type','signature'))
sets <- merge(sets,orth,by='gene',all=FALSE)
sets[,technical_gene_flag:=grepl('^(mt-|Rpl|Rps|Hb[ab])',mouse_gene,ignore.case=TRUE)]
fwrite(sets,file.path(out,'frozen_signature_membership.tsv'),sep='\t')
eligible <- fread(ref('brain_PB_119_context_summary.tsv'))
norms <- list(); score_list <- list(); cover_list <- list(); gene_list <- list(); expression <- list()
for(u in sort(unique(mapping$mast_unit_id))) {
  ss <- samples[mast_unit_id==u]
  stopifnot(nrow(ss)==6,uniqueN(ss$canonical_animal_id)==6,
            all(table(ss$condition)==3),uniqueN(ss$assay_modality)==1)
  related <- unique(mapping[mast_unit_id==u,.(disease,human_cell_type)])
  fs <- merge(family,related,by=c('disease','human_cell_type'))
  ss[,condition_factor:=factor(condition,levels=c('GF','SPF'))]
  counts <- as.matrix(b$counts[,match(ss$pb_sample_id,colnames(b$counts)),drop=FALSE])
  design <- model.matrix(~condition_factor,ss)
  y <- DGEList(counts=counts,group=ss$condition_factor)
  keep <- filterByExpr(y,design=design)
  y <- calcNormFactors(y[keep,,keep.lib.sizes=FALSE],method='TMM')
  lc <- cpm(y,log=TRUE,prior.count=2)
  expression[[u]] <- list(logCPM=lc,samples=ss)
  mu <- rowMeans(lc); sig <- apply(lc,1,sd)
  variable <- is.finite(sig)&sig>0
  zz <- sweep(sweep(lc[variable,,drop=FALSE],1,mu[variable],'-'),1,sig[variable],'/')
  stopifnot(max(abs(rowMeans(zz)))<1e-8,all(is.finite(zz)))
  nr <- ss[,.(mast_unit_id,tissue_or_region,assay_modality,cohort_id,canonical_animal_id,condition,cell_count,pb_sample_id,raw_library_size)]
  nr[,`:=`(filtered_library_size=y$samples$lib.size,TMM_factor=y$samples$norm.factors,n_expression_genes=sum(keep),n_variable_genes=sum(variable))]
  norms[[u]] <- nr
  for(k in seq_len(nrow(fs))) {
    test <- fs[k]; members <- sets[test_id==test$test_id]
    used <- intersect(members[technical_gene_flag==FALSE,mouse_gene],rownames(zz))
    status <- if(length(used)>=10) 'scored' else 'fewer_than_10_variable_expressed_members'
    cv <- copy(members); cv[,`:=`(mast_unit_id=u,passes_expression_filter=mouse_gene%in%rownames(lc),used_for_score=mouse_gene%in%used,context_status=status)]
    cover_list[[length(cover_list)+1L]] <- cv
    if(status!='scored') next
    vals <- colMeans(zz[used,,drop=FALSE])
    v <- nr[,.(mast_unit_id,tissue_or_region,assay_modality,cohort_id,canonical_animal_id,condition,pb_sample_id)]
    v[,`:=`(test_id=test$test_id,disease=test$disease,human_cell_type=test$human_cell_type,signature=test$signature,n_genes=length(used),score=as.numeric(vals))]
    score_list[[length(score_list)+1L]] <- v
    # Keep member-level values for the three predeclared displays only.
    if(paste(test$disease,test$human_cell_type,sep='|')%in%c('AD|Oligodendrocyte','MS|COP','PD|OPC')) {
      gd <- as.data.table(as.table(lc[used,,drop=FALSE]));setnames(gd,c('V1','V2','N'),c('mouse_gene','pb_sample_id','log2CPM'))
      gd[,`:=`(mouse_gene=as.character(mouse_gene),pb_sample_id=as.character(pb_sample_id))]
      gd[,`:=`(test_id=test$test_id,mast_unit_id=u,gene_z=(log2CPM-mu[mouse_gene])/sig[mouse_gene])]
      gene_list[[length(gene_list)+1L]] <- gd
    }
  }
}
scores <- rbindlist(score_list)
coverage <- rbindlist(cover_list)
stopifnot(all(scores[,.(n=uniqueN(canonical_animal_id)),by=.(test_id,mast_unit_id)]$n==6))
animal <- scores[,.(score=mean(score),n_contexts=uniqueN(mast_unit_id),min_genes=min(n_genes),max_genes=max(n_genes)),by=.(test_id,disease,human_cell_type,signature,assay_modality,cohort_id,canonical_animal_id,condition)]
animal[,aligned_score:=score*ifelse(signature=='disease_down',-1,1)]
stopifnot(all(animal[,.(n=uniqueN(canonical_animal_id)),by=test_id]$n==6))
pair <- animal[,.(aligned_score=mean(aligned_score),n_directions=uniqueN(signature),n_contexts=min(n_contexts)),by=.(disease,human_cell_type,assay_modality,cohort_id,canonical_animal_id,condition)]
effect <- function(dt,value) {
  dt <- copy(dt);dt[,condition_factor:=factor(condition,levels=c('GF','SPF'))]
  fit <- lm(reformulate('condition_factor',response=value),data=dt)
  ci <- confint(fit,'condition_factorSPF',level=.95)
  data.table(n_GF=sum(dt$condition=='GF'),n_SPF=sum(dt$condition=='SPF'),difference_SPF_minus_GF=unname(coef(fit)['condition_factorSPF']),CI95_lower=ci[1],CI95_upper=ci[2],residual_df=df.residual(fit),inference='descriptive unadjusted CI; no new discovery test')
}
ae <- animal[,effect(.SD,'score'),by=.(test_id,disease,human_cell_type,signature)]
pe <- pair[,effect(.SD,'aligned_score'),by=.(disease,human_cell_type)]
registry <- merge(family[,.(test_id,disease,human_cell_type,signature)],scores[,.(n_scored_contexts=uniqueN(mast_unit_id),n_registered_animals=uniqueN(canonical_animal_id),min_genes=min(n_genes),max_genes=max(n_genes)),by=test_id],by='test_id',all.x=TRUE)
registry[,status:=ifelse(is.na(n_scored_contexts),'not_testable','scored')]
for(item in list(list('context_animal_scores',scores),list('individual_animals',animal),list('pair_individual_animals',pair),list('direction_model_effects',ae),list('pair_model_effects',pe),list('score_registry',registry),list('normalization_registry',rbindlist(norms)))) fwrite(item[[2]],file.path(out,paste0(item[[1]],'.tsv')),sep='\t',na='NA')
fwrite(coverage,file.path(out,'member_coverage.tsv.gz'),sep='\t',compress='gzip')
fwrite(rbindlist(gene_list),file.path(out,'predeclared_display_member_expression.tsv.gz'),sep='\t',compress='gzip')
saveRDS(expression,file.path(out,'context_normalized_expression.rds'),compress=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
stopifnot(all(is.finite(animal$score)),nrow(registry)==31)
cat('PASS:',nrow(registry),'registered tests;',nrow(scores),'context-animal scores;',nrow(animal),'animal-level direction scores\n')
