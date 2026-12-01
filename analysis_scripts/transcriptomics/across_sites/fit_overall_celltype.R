#!/usr/bin/env Rscript
options(stringsAsFactors=FALSE, warn=1)
suppressPackageStartupMessages({library(data.table); library(Matrix); library(edgeR); library(variancePartition); library(BiocParallel)})
args <- commandArgs(trailingOnly=TRUE)
stream_mode<-exists('stream_input',inherits=FALSE)
if(stream_mode) {
  # Process-local compatibility guard already implemented in variancePartition 1.40.2.
  # With lme4 2.0 the deviance function's first formal is named par, not theta.
  # No model, estimator, or installed package is changed.
  if(packageVersion('variancePartition') < '1.40.2' && packageVersion('lme4') >= '2.0.0') {
    ns<-asNamespace('variancePartition')
    original<-get('as_lmerModLmerTest2',ns)
    code<-paste(deparse(body(original)),collapse='\n')
    old_guard<-'names(formals(devfun)[1]) != "theta"'
    new_guard<-'!(names(formals(devfun)[1]) %in% c("theta", "par"))'
    stopifnot(grepl(old_guard,code,fixed=TRUE))
    patched<-original
    body(patched)<-parse(text=sub(old_guard,new_guard,code,fixed=TRUE))[[1]]
    assignInNamespace('as_lmerModLmerTest2',patched,ns='variancePartition')
    message('Compatibility guard: accept deviance formal theta or par; process-local only')
  }
  # Trigger only known API deprecations before fork workers enter warn=2 fits.
  # Workers inherit the session's once-only warning state; numerical warnings remain active.
  suppressWarnings(lme4::findbars(~x+(1|animal)))
  suppressWarnings(lme4::nobars(~x+(1|animal)))
  if(isTRUE(stream_input$exact_covariance_cache)) {
    if (!exists('install_exact_vcovadj_cache',mode='function')) stop('For the optional streamed execution, first source exact_vcovadj_cache.R')
    covariance_cache<-install_exact_vcovadj_cache()
    message('Exact per-gene covariance memoization enabled; no reuse across genes')
  }
  root<-NULL; mode<-stream_input$mode; cfg<-stream_input$config
  reg<-as.data.table(stream_input$registry);samples<-as.data.table(stream_input$samples);genes<-stream_input$genes
  binary_out<-file('/dev/stdout','wb')
} else {
  stopifnot(length(args)>=1L)
  root <- args[1]
  for(folder in c('logs','tables','models','qa'))dir.create(file.path(root,folder),recursive=TRUE,showWarnings=FALSE)
  mode <- if(length(args)>1L) args[2] else 'all'
  cfg <- jsonlite::fromJSON(file.path(root,'config/analysis_config.json'))
  if (!grepl('^([A-Za-z]:|/)',cfg$input_counts)) cfg$input_counts<-file.path(root,cfg$input_counts)
  reg <- fread(file.path(root,'input_audit/celltype_registry.tsv'))
  samples <- fread(file.path(root,'inputs/samples.tsv'))
  genes <- fread(file.path(root,'inputs/genes.tsv'))$gene
}
stopifnot(nrow(reg)==93L, sum(reg$n_sites>1)==25L, nrow(samples)==942L,
          length(genes)==31414L, all(reg$n_GF_animals==3L), all(reg$n_SPF_animals==3L))
log_path <- if(!stream_mode)file.path(root,'logs',paste0('fit_',mode,'.log')) else NULL
log_line <- function(...) {z<-paste(format(Sys.time(),'%Y-%m-%d %H:%M:%S'),paste(...,collapse=' '));if(stream_mode)message(z) else {cat(z,'\n');cat(z,'\n',file=log_path,append=TRUE)}}
log_line('START',mode)
if(stream_mode)log_line('REMOTE_PID',Sys.getpid())
b <- readRDS(if(stream_mode)stream_input$remote_bundle else cfg$input_counts)
stopifnot(identical(rownames(b$counts),genes), identical(colnames(b$counts),as.character(samples$pb_sample_id)),
          all(as.numeric(Matrix::colSums(b$counts))==samples$raw_library_size))
if ('--check-inputs' %in% args){cat('INPUT PASS: 31414 genes; 942 pseudobulks; 93 fixed groups; 25 multisite groups; counts/sample alignment verified\n');quit(status=0)}
runtime_info<-capture.output(sessionInfo())
if(!stream_mode)writeLines(runtime_info,file.path(root,'logs/sessionInfo.txt'))
parworkers <- if(mode=='pilot') 2L else if(stream_mode)stream_input$workers else cfg$workers
bp <- if(stream_mode && mode=='pilot')SerialParam(RNGseed=cfg$seed) else if(stream_mode)MulticoreParam(workers=parworkers,progressbar=FALSE,stop.on.error=TRUE,RNGseed=cfg$seed) else SnowParam(workers=parworkers,type='SOCK',progressbar=FALSE,stop.on.error=TRUE,RNGseed=cfg$seed)
bpstart(bp)
warn_rows <- list()
make_design <- function(s) {
  s <- as.data.frame(s)
  sites <- sort(unique(s$tissue_or_region))
  s$site_code <- sprintf('S%02d',match(s$tissue_or_region,sites))
  s$site_condition <- factor(paste0(s$site_code,'_',s$condition),
    levels=as.vector(t(outer(sprintf('S%02d',seq_along(sites)),c('GF','SPF'),paste,sep='_'))))
  s$animal <- factor(s$canonical_animal_id)
  rownames(s) <- s$pb_sample_id
  fixed <- model.matrix(~0+site_condition,s)
  stopifnot(qr(fixed)$rank==ncol(fixed),all(table(s$animal,s$tissue_or_region)==1L))
  form <- if(length(sites)>1) ~0+site_condition+(1|animal) else ~0+site_condition
  k<-length(sites)
  regional<-matrix(0,nrow=ncol(fixed),ncol=k,dimnames=list(colnames(fixed),sprintf('site_%02d',seq_len(k))))
  for(j in seq_len(k)) {regional[paste0('site_condition',sprintf('S%02d',j),'_SPF'),j]<-1; regional[paste0('site_condition',sprintf('S%02d',j),'_GF'),j]<- -1}
  L<-cbind(overall=rowMeans(regional),regional)
  if(k>1) {het<-sweep(regional[,-1,drop=FALSE],1,regional[,1],'-');colnames(het)<-sprintf('het_%02d',2:k);L<-cbind(L,het)}
  stopifnot(all(abs(colSums(L))<1e-12),all(rowSums(abs(regional))==1))
  list(s=s,sites=sites,fixed=fixed,formula=form,L=L)
}
extract_table <- function(fit,coef) {
  z<-as.data.table(variancePartition::topTable(fit,coef=coef,number=Inf,sort.by='none',confint=if(length(coef)==1)0.95 else FALSE),keep.rownames='gene')
  setnames(z,intersect(c('logFC','P.Value','adj.P.Val','CI.L','CI.R','AveExpr'),names(z)),
    c(logFC='effect_SPF_minus_GF',P.Value='p_value',adj.P.Val='q_native_within',CI.L='ci_low',CI.R='ci_high',AveExpr='mean_log2CPM')[intersect(c('logFC','P.Value','adj.P.Val','CI.L','CI.R','AveExpr'),names(z))])
  z
}
fit_one <- function(id,pilot=FALSE) {
  s<-samples[celltype_id==id]
  d<-make_design(s)
  counts<-as.matrix(b$counts[,s$counts_column_index,drop=FALSE])
  y<-DGEList(counts=counts)
  keep<-filterByExpr(y,group=d$s$site_condition)
  stopifnot(sum(keep)>=100L)
  y<-calcNormFactors(y[keep,,keep.lib.sizes=FALSE],method='TMM')
  if(pilot) y<-y[seq_len(min(80L,nrow(y))),,keep.lib.sizes=TRUE]
  log_line(id,'WEIGHTS',nrow(y),'genes',ncol(y),'pseudobulks',length(d$sites),'sites')
  warnings<-character()
  capture_warn<-function(w) {warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}
  v<-withCallingHandlers(voomWithDreamWeights(y,d$formula,d$s,BPPARAM=bp),warning=capture_warn)
  log_line(id,'DREAM',nrow(y),'genes')
  fit<-withCallingHandlers(dream(v,d$formula,d$s,L=d$L,ddf='Kenward-Roger',BPPARAM=bp),warning=capture_warn)
  errors<-attr(fit,'errors'); backend_warnings<-attr(fit,'warnings')
  fit<-withCallingHandlers(variancePartition::eBayes(fit),warning=capture_warn)
  overall<-extract_table(fit,'overall')
  overall[,celltype_id:=id]
  regional<-rbindlist(lapply(seq_along(d$sites),function(j) {z<-extract_table(fit,sprintf('site_%02d',j));z[,`:=`(celltype_id=id,tissue_or_region=d$sites[j])];z}),fill=TRUE)
  if(length(d$sites)>1) {
    het<-extract_table(fit,sprintf('het_%02d',2:length(d$sites)))
    het[,celltype_id:=id]
  } else het<-data.table()
  out<-list(celltype_id=id,metadata=d$s,filtered_genes=rownames(y),filter_pass=keep,
    dge_samples=y$samples,voom=v,fit=fit,contrast=d$L,formula=deparse(d$formula),
    overall=overall,regional=regional,heterogeneity=het,warnings=unique(warnings),errors=errors,
    voom_errors=attr(v,'errors'),backend_warnings=backend_warnings,
    runtime_info=runtime_info,
    execution_features=list(streamed=stream_mode,workers=parworkers,
      exact_covariance_cache=stream_mode && isTRUE(stream_input$exact_covariance_cache)),
    config_md5=if(stream_mode)stream_input$config_md5 else unname(tools::md5sum(file.path(root,'config/analysis_config.json'))))
  if(stream_mode) {
    bytes<-serialize(out,NULL)
    writeBin(charToRaw(sprintf('MODEL\t%s\t%d\n',id,length(bytes))),binary_out)
    writeBin(bytes,binary_out);flush(binary_out)
    log_line(id,'PASS',sum(is.finite(overall$p_value)),'finite overall tests',length(warnings),'warnings')
    return(invisible(out))
  }
  saveRDS(out,file.path(root,if(pilot)'qa' else 'models',paste0(id,if(pilot)'_pilot' else '','.rds')),compress=TRUE)
  if(pilot) {
    writeLines(c(paste('fit class:',paste(class(fit),collapse=',')),paste('fit slots:',paste(names(fit),collapse=',')),
                 paste('attrs:',paste(names(attributes(fit)),collapse=',')),capture.output(str(fit$df.total)),
                 capture.output(str(errors)),capture.output(str(backend_warnings)),warnings),file.path(root,'qa/pilot_diagnostics.txt'))
  } else {
    all<-merge(data.table(gene=genes,filter_pass=keep),overall,by='gene',all.x=TRUE,sort=FALSE)
    all[,celltype_id:=id]
    all[,test_status:=fifelse(!filter_pass,'LOW_EXPRESSION',fifelse(is.finite(p_value),'PASS','FIT_FAILED'))]
    fwrite(all,file.path(root,'tables',paste0(id,'_overall.tsv.gz')),sep='\t',na='NA')
    fwrite(regional,file.path(root,'tables',paste0(id,'_regional.tsv.gz')),sep='\t',na='NA')
    if(nrow(het)) fwrite(het,file.path(root,'tables',paste0(id,'_heterogeneity.tsv.gz')),sep='\t',na='NA')
    if(length(errors)) fwrite(data.table(gene=names(errors),message=as.character(errors)),file.path(root,'logs',paste0(id,'_gene_errors.tsv')),sep='\t')
    writeLines(c(warnings,capture.output(backend_warnings)),file.path(root,'logs',paste0(id,'_warnings.txt')))
  }
  log_line(id,'PASS',sum(is.finite(overall$p_value)),'finite overall tests',length(warnings),'warnings')
  invisible(out)
}
if(mode=='pilot') {
  fit_one('CT001',TRUE)
} else {
  ids<-if(stream_mode && !is.null(stream_input$selected_ids))stream_input$selected_ids else if(mode=='all')reg$celltype_id else if(mode=='tail')rev(reg[celltype_id>'CT015',celltype_id]) else strsplit(mode,',',fixed=TRUE)[[1]]
  stopifnot(all(ids%in%reg$celltype_id))
  for(id in ids) {
    target<-if(!stream_mode)file.path(root,'models',paste0(id,'.rds')) else ''
    if(!stream_mode && file.exists(target) && file.exists(file.path(root,'tables',paste0(id,'_overall.tsv.gz')))) {
      old<-readRDS(target)
      stopifnot(identical(old$config_md5,unname(tools::md5sum(file.path(root,'config/analysis_config.json')))))
      log_line(id,'REUSED completed current-run model');rm(old);next
    }
    tryCatch(fit_one(id),error=function(e){log_line(id,'MODEL_FAILED',conditionMessage(e));if(stream_mode)stop(e) else writeLines(conditionMessage(e),file.path(root,'logs',paste0(id,'_MODEL_FAILED.txt')))})
    gc(FALSE)
  }
}
bpstop(bp)
log_line('END',mode)
if(stream_mode){writeBin(charToRaw('DONE\n'),binary_out);flush(binary_out);close(binary_out)}
