#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE, warn = 1)
Sys.setenv(OMP_NUM_THREADS = '1', OPENBLAS_NUM_THREADS = '1', MKL_NUM_THREADS = '1')
suppressPackageStartupMessages({library(edgeR); library(limma); library(variancePartition); library(BiocParallel); library(data.table)})
setDTthreads(1)
args <- commandArgs(TRUE)
if(length(args)<2L)stop('Usage: COUNT_BUNDLE OUTPUT_ROOT [WORKERS]')
root <- args[2]
script_file <- sub('^--file=', '', grep('^--file=',commandArgs(FALSE),value=TRUE)[1])
code_dir <- dirname(normalizePath(script_file,mustWork=TRUE))
work <- file.path(root, 'work/joint_model')
out <- file.path(root, 'tables/joint_model')
dir.create(work, recursive = TRUE, showWarnings = FALSE)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source_script <- normalizePath(file.path(code_dir,'../epithelium/condition_state.R'),mustWork=TRUE)
# Reuse the existing project's lme4/lmerTest compatibility bridge verbatim.
source_expressions <- parse(source_script)
eval(source_expressions[[2]])
eval(source_expressions[[3]])
stopifnot(file.exists(file.path(code_dir,'kr_cache_validation.txt')))
source(file.path(code_dir,'cache_identical_kr_covariance.R'))
install_kr_covariance_cache()
stopifnot(file.exists(file.path(code_dir,'requested_contrasts_validation.txt')))
source(file.path(code_dir,'restrict_internal_contrast_output.R'))
install_requested_contrast_output()
input <- normalizePath(args[1],mustWork=TRUE)
states <- c('OPC','MFOL','MOL')
regions <- c('brainstem','cerebellum','hippocampus','hypothalamus','prefrontal_cortex','striatum')
conditions <- c('GF','SPF')
workers <- if(length(args)>=3L)as.integer(args[3]) else 16L
stopifnot(is.finite(workers), workers>=1L)
write_tab <- function(x, name) fwrite(as.data.table(x),file.path(out,name),sep='\t',na='NA')
stamp <- function(...) message(format(Sys.time(),'%Y-%m-%d %H:%M:%S'), ' ', paste(...,collapse=' '))

b <- readRDS(input)
s <- as.data.frame(b$samples)
stopifnot(identical(colnames(b$counts),s$pb_sample_id))
meta <- s[s$assay_modality=='scRNA' & s$analysis_label_v1_2_1 %in% states & s$tissue_or_region %in% regions,]
meta <- meta[order(meta$canonical_animal_id,meta$tissue_or_region,meta$analysis_label_v1_2_1),]
meta$condition <- factor(meta$condition,levels=conditions)
meta$region <- factor(meta$tissue_or_region,levels=regions)
meta$state <- factor(meta$analysis_label_v1_2_1,levels=states)
meta$animal <- factor(meta$canonical_animal_id)
meta$animal_region <- interaction(meta$animal,meta$region,drop=TRUE)
meta$animal_state <- interaction(meta$animal,meta$state,drop=TRUE)
levels_group <- unlist(lapply(conditions,function(cn) unlist(lapply(regions,function(r) paste(cn,r,states,sep='_')))))
meta$group <- factor(paste(meta$condition,meta$region,meta$state,sep='_'),levels=levels_group)
rownames(meta) <- meta$pb_sample_id
stopifnot(nrow(meta)==108L,nlevels(meta$animal)==6L,all(table(meta$animal)==18L),
          all(table(meta$condition,meta$region,meta$state)==3L),all(meta$cell_count>=50L),!anyNA(meta$group))
raw <- as.matrix(b$counts[,meta$pb_sample_id,drop=FALSE])
stopifnot(identical(colnames(raw),rownames(meta)),all(colSums(raw)==meta$raw_library_size),
          all(is.finite(raw)),all(raw>=0),all(raw==round(raw)))
write_tab(meta,'sample_registry.tsv')

# Same expression filter and within-state TMM normalization as the existing gut model.
# All input genes are eligible: no MAST, pathway, effect or significance selection.
filters <- list(); normalization <- list()
for(st in states){
  ix <- meta$state==st
  sy <- DGEList(raw[,ix,drop=FALSE])
  keep <- filterByExpr(sy,group=interaction(meta$condition[ix],meta$region[ix],drop=TRUE),min.count=10)
  filters[[st]] <- setNames(keep,rownames(raw))
  sy <- calcNormFactors(sy[keep,,keep.lib.sizes=FALSE],method='TMM')
  normalization[[st]] <- data.table(pb_sample_id=colnames(sy),state=st,filtered_library_size=sy$samples$lib.size,TMM_factor=sy$samples$norm.factors)
}
genes <- rownames(raw)[Reduce(`&`,filters)]
stopifnot(length(genes)>100L,!anyDuplicated(genes))
filter_table <- data.table(gene=rownames(raw),OPC=filters$OPC,MFOL=filters$MFOL,MOL=filters$MOL,
                          included=rownames(raw)%in%genes)
write_tab(filter_table,'gene_expression_filter.tsv')
norm <- rbindlist(normalization)
norm <- norm[match(meta$pb_sample_id,pb_sample_id)]
stopifnot(identical(norm$pb_sample_id,meta$pb_sample_id),all(norm$TMM_factor>0))
write_tab(norm,'normalization.tsv')
y <- DGEList(raw[genes,,drop=FALSE],lib.size=norm$filtered_library_size,norm.factors=norm$TMM_factor)
formula_full <- ~0+group+(1|animal)+(1|animal_region)+(1|animal_state)
design <- model.matrix(~0+group,meta)
stopifnot(qr(design)$rank==36L,ncol(design)==36L)
gn <- function(cn,r,st) paste0('group',cn,'_',r,'_',st)
delta <- function(r,st) paste0('(',gn('SPF',r,st),'-',gn('GF',r,st),')')
did <- function(r,st) paste0('(',delta(r,st),'-',delta(r,'OPC'),')')
mean_expr <- function(x) paste0('(',paste(x,collapse='+'),')/',length(x))
primary_names <- paste0('MEAN_',c('MFOL','MOL'),'_minus_OPC')
primary_expr <- setNames(vapply(c('MFOL','MOL'),function(st) mean_expr(vapply(regions,did,character(1),st=st)),character(1)),primary_names)
triple_expr <- unlist(lapply(c('MFOL','MOL'),function(st) setNames(vapply(regions[-1],function(r)
  paste0('(',did(r,st),'-',did(regions[1],st),')'),character(1)),paste('TRIPLE',st,regions[-1],'minus',regions[1],sep='_'))))
# The 12 independent state-effect contrasts span mean interaction (2 df) and
# region-dependent deviations (10 df). Fit once per gene, then moderate globally.
contrast_expr <- c(primary_expr,triple_expr)
L <- makeContrastsDream(formula_full,meta,contrasts=contrast_expr,nullOnError=FALSE)
stopifnot(qr(L)$rank==12L,ncol(L)==12L)
write_tab(data.table(contrast=names(contrast_expr),expression=unname(contrast_expr)),'contrast_definitions.tsv')
write_tab(data.table(coefficient=rownames(L),as.data.frame(L,check.names=FALSE)),'contrast_matrix.tsv')
writeLines(c(
  'Exploratory joint analysis fixed before fitting. All inputs are animal-level scRNA pseudobulks.',
  paste('Input:',input),paste('Method template:',source_script),
  paste('All genes passing expression filters in each of three states:',length(genes)),
  'No MAST candidate restriction and no gene-symbol exclusion. State-wise filterByExpr(min.count=10), condition-by-region groups; within-state TMM.',
  '108 pseudobulks = 6 animals x 6 regions x OPC/MFOL/MOL. Six independent animals, not 108.',
  'Full 36-level condition-region-state fixed effect; random intercepts animal, animal-by-region and animal-by-state.',
  'Before the first differential-expression fit, animal-by-state was added to account for a mouse-specific state shift repeated across regions. Expression filters, fixed effects, contrasts and multiplicity families were unchanged; no differential results had been inspected.',
  'voomWithDreamWeights; dream Kenward-Roger; robust empirical-Bayes moderation across all successfully fitted genes together.',
  'Identical adjusted and unadjusted covariance matrices are cached within each fitted model across its contrasts. The first20 genes were checked against the original uncached implementation for coefficients, SEs, df, P values and complete per-gene covariance (tolerance 1e-12).',
  'Only the12 prespecified target contrasts and one bookkeeping coefficient are evaluated after fitting the unchanged36-parameter fixed model. All target statistics and both moderated omnibus tests were verified identical to the complete48-output implementation (maximum absolute error0 in first20 genes). Earlier full-output checkpoints are subset identically before global moderation.',
  'dream internally uses Satterthwaite if the Kenward-Roger adjusted covariance is poorly conditioned (condition number >1e6) or not positive definite. Multi-coefficient omnibus F tests follow dream/limma; these are not direct multi-df KRmodcomp tests.',
  'Primary: two-df interaction averaged equally across all six regions; BH across all prespecified expressed genes.',
  'Secondary: 10-df condition-region-state interaction; separate BH across all prespecified expressed genes.',
  'Two prespecified marginal difference-in-differences contrasts, MFOL-minus-OPC and MOL-minus-OPC; BH jointly over 2 x all prespecified expressed genes.',
  'FDR<0.05 defines support. Missing fits retained in the planned BH denominator. FDR<0.10 counts are separately descriptive/exploratory.',
  'This is a new joint state comparison, not a replacement for the existing null regional interaction analysis.',
  paste('Workers:',workers),'Checkpoint batches affect computation only; empirical-Bayes moderation and multiple testing use the complete gene family.'
),file.path(out,'analysis_specification.txt'))
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
saveRDS(list(y=y,meta=meta,formula=formula_full,L=L,genes=genes),file.path(work,'prepared_inputs.rds'),compress=FALSE)
rm(b,raw,s);gc()
stamp('PREPARED',length(genes),'genes; 108 pseudobulks; cells',sum(meta$cell_count),'workers',workers)

bp <- SnowParam(workers=workers,type='SOCK',tasks=workers,progressbar=FALSE,stop.on.error=TRUE)
bpstart(bp)
on.exit(bpstop(bp),add=TRUE)
worker_pids <- unlist(bplapply(seq_len(workers),function(i,src,work){
  suppressPackageStartupMessages({library(variancePartition);library(edgeR)})
  Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
  ex <- parse(src);eval(ex[[2]],envir=.GlobalEnv);eval(ex[[3]],envir=.GlobalEnv)
  source(file.path(work,'cache_identical_kr_covariance.R'),local=.GlobalEnv)
  install_kr_covariance_cache()
  source(file.path(work,'restrict_internal_contrast_output.R'),local=.GlobalEnv)
  install_requested_contrast_output()
  Sys.getpid()
},src=source_script,work=code_dir,BPPARAM=bp))
stopifnot(length(unique(worker_pids))==workers)
write_tab(data.table(worker_pid=worker_pids),'worker_registry.tsv')
vfile <- file.path(work,'voom_weights_three_random_intercepts.rds')
if(file.exists(vfile)) v <- readRDS(vfile) else {
  stamp('VOOM START');t0 <- proc.time()[3]
  v <- voomWithDreamWeights(y,formula_full,meta,plot=FALSE,BPPARAM=bp)
  saveRDS(v,vfile,compress=FALSE)
  stamp('VOOM COMPLETE elapsed_seconds',round(proc.time()[3]-t0,2))
}
stopifnot(identical(rownames(v),genes),identical(colnames(v),meta$pb_sample_id))
batch_ids <- c(list(seq_len(20L)),split(seq.int(21L,length(genes)),ceiling(seq_along(seq.int(21L,length(genes)))/250L)))
batch_files <- file.path(work,sprintf('unmoderated_batch_%03d.rds',seq_along(batch_ids)))
for(k in seq_along(batch_ids)){
  ix <- batch_ids[[k]]
  if(file.exists(batch_files[k])){stamp('BATCH',k,'checkpoint reused');next}
  stamp('BATCH',k,'of',length(batch_ids),'START genes',length(ix));t0 <- proc.time()[3]
  fit <- dream(v[ix,,drop=FALSE],formula_full,meta,L=L,ddf='Kenward-Roger',BPPARAM=bp)
  saveRDS(fit,batch_files[k],compress=FALSE)
  stamp('BATCH',k,'COMPLETE elapsed_seconds',round(proc.time()[3]-t0,2),'fitted',nrow(fit),'errors',length(attr(fit,'errors')))
}
bpstop(bp)

# MArrayLM2 row fields are merged before a single complete-family eBayes call.
kept_coefficients <- c(colnames(L),colnames(design)[1])
canonical_output <- function(f){
  for(nm in c('coefficients','df.residual','stdev.unscaled','t','p.value'))
    f[[nm]] <- f[[nm]][,kept_coefficients,drop=FALSE]
  f$contrasts <- f$contrasts[,kept_coefficients,drop=FALSE]
  f$cov.coefficients <- f$cov.coefficients[kept_coefficients,kept_coefficients,drop=FALSE]
  f$cov.coefficients.list <- lapply(f$cov.coefficients.list,function(V) V[kept_coefficients,kept_coefficients,drop=FALSE])
  f$F <- NULL; f$F.p.value <- NULL
  variancePartition:::.standard_transform(f)
}
fits <- lapply(batch_files,function(ff) canonical_output(readRDS(ff)))
fit <- fits[[1]]
matrix_fields <- c('coefficients','df.residual','hatvalues','stdev.unscaled','residuals','t','p.value')
vector_fields <- c('rdf','edf','logLik','Amean','sigma','F','F.p.value')
for(nm in matrix_fields) fit[[nm]] <- do.call(rbind,lapply(fits,`[[`,nm))
for(nm in vector_fields) fit[[nm]] <- unlist(lapply(fits,`[[`,nm),use.names=TRUE)
fit$cov.coefficients.list <- unlist(lapply(fits,`[[`,'cov.coefficients.list'),recursive=FALSE)
attr(fit,'varComp') <- do.call(rbind,lapply(fits,attr,'varComp'))
attr(fit,'edf') <- unlist(lapply(fits,attr,'edf'),use.names=TRUE)
errors <- unlist(lapply(fits,attr,'errors'),use.names=TRUE)
attr(fit,'errors') <- errors
stopifnot(!anyDuplicated(rownames(fit)),all(rownames(fit)%in%genes),
          length(fit$sigma)==nrow(fit),length(fit$cov.coefficients.list)==nrow(fit))
saveRDS(fit,file.path(work,'joint_unmoderated_complete.rds'),compress=FALSE)
fit <- variancePartition::eBayes(fit,robust=TRUE)
saveRDS(fit,file.path(work,'joint_moderated_complete.rds'),compress=FALSE)

omnibus <- function(coefs,name){
  tt <- as.data.table(variancePartition::topTable(fit,coef=coefs,number=Inf,sort.by='none'),keep.rownames='gene')
  setnames(tt,'adj.P.Val','FDR_software_available_genes')
  z <- merge(data.table(gene=genes),tt,by='gene',all.x=TRUE,sort=FALSE)
  z[,test:=name]
  z[,FDR_complete_family:=p.adjust(P.Value,method='BH',n=length(genes))]
  z
}
primary <- omnibus(primary_names,'2df_equal_region_condition_by_state')
secondary <- omnibus(names(triple_expr),'10df_condition_by_region_by_state')
write_tab(primary,'primary_2df_state_interaction.tsv.gz')
write_tab(secondary,'secondary_10df_threeway_interaction.tsv.gz')
dids <- rbindlist(lapply(primary_names,function(nm){
  tt <- as.data.table(variancePartition::topTable(fit,coef=nm,number=Inf,sort.by='none',confint=TRUE),keep.rownames='gene')
  setnames(tt,'adj.P.Val','FDR_software_single_contrast_available_genes')
  z <- merge(data.table(gene=genes),tt,by='gene',all.x=TRUE,sort=FALSE)
  z[,contrast:=nm];z
}),fill=TRUE)
dids[,FDR_complete_two_contrast_family:=p.adjust(P.Value,method='BH',n=2L*length(genes))]
write_tab(dids,'marginal_state_difference_in_differences.tsv.gz')
vc <- as.data.table(attr(fit,'varComp'),keep.rownames='gene')
diag <- merge(data.table(gene=genes),vc,by='gene',all.x=TRUE,sort=FALSE)
diag[,fitted:=gene%in%rownames(fit)]
if(length(errors)) {
  write_tab(data.table(gene=names(errors),error=as.character(errors)),'fit_errors.tsv')
} else {
  write_tab(data.table(gene=character(),error=character()),'fit_errors.tsv')
}
write_tab(diag,'gene_model_diagnostics.tsv.gz')
summary <- data.table(test=c('primary_2df','secondary_10df','two_marginal_DIDs'),
  planned_tests=c(length(genes),length(genes),2L*length(genes)),
  fitted_P=c(sum(is.finite(primary$P.Value)),sum(is.finite(secondary$P.Value)),sum(is.finite(dids$P.Value))),
  FDR05=c(sum(primary$FDR_complete_family<.05,na.rm=TRUE),sum(secondary$FDR_complete_family<.05,na.rm=TRUE),sum(dids$FDR_complete_two_contrast_family<.05,na.rm=TRUE)),
  FDR10=c(sum(primary$FDR_complete_family<.1,na.rm=TRUE),sum(secondary$FDR_complete_family<.1,na.rm=TRUE),sum(dids$FDR_complete_two_contrast_family<.1,na.rm=TRUE)),
  minimum_FDR=c(min(primary$FDR_complete_family,na.rm=TRUE),min(secondary$FDR_complete_family,na.rm=TRUE),min(dids$FDR_complete_two_contrast_family,na.rm=TRUE)))
write_tab(summary,'model_summary.tsv')
write_tab(data.table(check=c('animals','pseudobulks','states','regions','cells','genes_input','genes_filtered','fixed_design_rank','contrast_rank','fitted_genes','failed_genes','min_total_df'),
  value=c(6,108,3,6,sum(meta$cell_count),nrow(filter_table),length(genes),36,12,nrow(fit),length(genes)-nrow(fit),min(fit$df.total,na.rm=TRUE))),'validation_summary.tsv')
print(summary)
writeLines('complete',file.path(out,'RUN_COMPLETE'))
stamp('COMPLETE')
