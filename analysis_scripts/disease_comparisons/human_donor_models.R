args <- commandArgs(trailingOnly=TRUE)
stage <- if(length(args)) args[1] else 'prepare'
source("paths.R")
base <- output_dir('human_replication')
setwd(base)
suppressPackageStartupMessages({library(Matrix); library(rhdf5); library(edgeR); library(jsonlite)})
cfg <- fromJSON(ref('human_model.json'))
dir.create('results', showWarnings=FALSE)
tabwrite <- function(x, path) write.table(x, path, sep='\t', quote=FALSE, row.names=FALSE, na='NA')
mapping <- c(ASC='Astrocyte',EX='Excitatory neuron',INH='Inhibitory neuron',MG='Microglia',ODC='Oligodendrocyte',OPC='OPC',PER.END='Vascular composite')

if(stage=='prepare') {
  meta <- read.csv(gzfile(input('GSE174367_snRNA-seq_cell_meta.csv.gz')), check.names=FALSE, stringsAsFactors=FALSE)
  stopifnot(nrow(meta)==61472, !anyDuplicated(meta$Barcode))
  h5 <- input('GSE174367_snRNA-seq_filtered_feature_bc_matrix.h5')
  barcodes <- h5read(h5,'matrix/barcodes'); shape <- as.integer(h5read(h5,'matrix/shape'))
  ptr <- as.integer(h5read(h5,'matrix/indptr'))
  feature <- data.frame(feature_id=h5read(h5,'matrix/features/id'),gene=h5read(h5,'matrix/features/name'),feature_type=h5read(h5,'matrix/features/feature_type'))
  stopifnot(length(barcodes)==shape[2],nrow(feature)==shape[1],!anyDuplicated(barcodes),all(meta$Barcode %in% barcodes),all(feature$feature_type=='Gene Expression'))
  tabwrite(feature,'results/feature_registry.tsv')
  metai <- match(barcodes,meta$Barcode)
  groupkey <- paste(meta$Cell.Type,meta$SampleID,sep='|')
  keys <- sort(unique(groupkey))
  assignments <- match(groupkey, keys)
  group <- meta[match(keys,groupkey),c('Cell.Type','SampleID','Diagnosis','Batch','Age','Sex','PMI','RIN')]
  group$pseudobulk_id <- keys
  group$n_nuclei <- as.integer(table(factor(groupkey,levels=keys)))
  for(k in c('Diagnosis','Batch','Age','Sex','PMI','RIN')) {
    n <- tapply(meta[[k]],meta$SampleID,function(x) length(unique(x)))
    stopifnot(all(n==1))
  }
  counts <- matrix(0,nrow=shape[1],ncol=length(keys),dimnames=list(NULL,keys))
  # stream CSC columns to keep peak RAM bounded; no cell reprocessing.
  for(first in seq.int(1,shape[2],by=2000)) {
    last <- min(first+1999,shape[2]); ids <- first:last
    start <- ptr[first]+1; n <- ptr[last+1]-ptr[first]
    x <- sparseMatrix(i=as.integer(h5read(h5,'matrix/indices',start=start,count=n))+1L,p=as.integer(ptr[first:(last+1)]-ptr[first]),x=as.numeric(h5read(h5,'matrix/data',start=start,count=n)),dims=c(shape[1],length(ids)))
    mi <- metai[ids]; retained <- which(!is.na(mi))
    g <- sparseMatrix(i=retained,j=assignments[mi[retained]],x=1,dims=c(length(ids),length(keys)))
    counts <- counts + as.matrix(x %*% g)
    cat('Aggregated columns',first,'to',last,'\n');flush.console()
  }
  stopifnot(all(counts>=0),all(counts==floor(counts)),all(nzchar(feature$gene)))
  counts <- rowsum(counts,feature$gene,reorder=TRUE)
  tabwrite(group,'results/pseudobulk_registry_all.tsv')
  tabwrite(data.frame(Barcode=barcodes[is.na(metai)],reason='Absent from author final cell metadata'),'results/excluded_h5_barcodes.tsv')
  saveRDS(list(counts=counts,metadata=group,features=feature),'results/all_pseudobulk_counts.rds',compress='gzip')
  ready <- list(); summaries <- list(); tested <- list()
  for(cl in names(mapping)) {
    ix <- which(group$Cell.Type==cl & group$n_nuclei>=cfg$minimum_nuclei_per_donor_class)
    d <- group[ix,,drop=FALSE]
    d$Diagnosis <- factor(d$Diagnosis,levels=c('Control','AD'))
    d$Sex <- factor(d$Sex); d$Batch <- factor(d$Batch)
    d <- droplevels(d)
    nc <- sum(d$Diagnosis=='Control'); na <- sum(d$Diagnosis=='AD')
    # Same covariate formula; center continuous predictors and drop unused levels only.
    d$Age_centered <- d$Age-mean(d$Age); d$RIN_centered <- d$RIN-mean(d$RIN)
    design <- model.matrix(~Age_centered+Sex+RIN_centered+Batch+Diagnosis,d)
    rownames(design) <- d$pseudobulk_id
    rank <- qr(design)$rank; rdf <- nrow(d)-rank
    reason <- if(nc<cfg$minimum_donors_per_group || na<cfg$minimum_donors_per_group) 'Insufficient donors per group' else if(rank<ncol(design)) 'Rank-deficient design' else if(rdf<cfg$minimum_residual_df) 'Insufficient residual degrees of freedom' else NA_character_
    status <- if(is.na(reason)) 'READY' else 'NOT_TESTABLE'
    if(status=='READY') {
      y <- DGEList(counts=counts[,ix,drop=FALSE]); keep <- filterByExpr(y,design=design)
      y <- y[keep,,keep.lib.sizes=FALSE]; y <- calcNormFactors(y,method='TMM')
      logCPM <- cpm(y,log=TRUE,prior.count=2)
      ready[[cl]] <- list(counts=y$counts,logCPM=logCPM,metadata=d,design=design,samples=y$samples,coefficient='DiagnosisAD',direction='AD-minus-Control',cell_class=unname(mapping[cl]),analysis_role=if(cl=='OPC') 'auxiliary' else 'primary_registered_AD_class')
      tested[[cl]] <- data.frame(author_class=cl,cell_class=unname(mapping[cl]),gene=rownames(y))
      genes <- nrow(y)
    } else genes <- 0L
    summaries[[cl]] <- data.frame(author_class=cl,cell_class=unname(mapping[cl]),analysis_role=if(cl=='OPC') 'auxiliary' else 'primary_registered_AD_class',n_ad=na,n_control=nc,total_nuclei=sum(d$n_nuclei),design_columns=ncol(design),design_rank=rank,residual_df=rdf,condition_number=kappa(design),genes=genes,status=status,reason=reason)
  }
  tabwrite(do.call(rbind,summaries),'results/model_registry.tsv')
  tabwrite(do.call(rbind,tested),'results/frozen_testable_genes.tsv')
  saveRDS(ready,'results/prepared_models.rds',compress='gzip')
  write_json(list(stage='prepared_before_effect_estimation',h5_barcodes=length(barcodes),annotated_nuclei=nrow(meta),excluded_h5_barcodes=sum(is.na(metai)),feature_rows=nrow(feature),unique_gene_symbols=nrow(counts),n_donors=length(unique(meta$SampleID)),config=cfg), 'results/preparation_validation.json',pretty=TRUE,auto_unbox=TRUE)
  print(do.call(rbind,summaries));cat('PREPARE COMPLETE: no disease model fitted.\n')
} else if(stage=='fit') {
  stopifnot(file.exists('results/frozen_testable_genes.tsv'), file.exists('results/model_registry.tsv'))
  prepared <- readRDS('results/prepared_models.rds'); allstats <- list(); fitting <- list()
  for(cl in names(prepared)) {
    a <- prepared[[cl]]
    result <- tryCatch({
      y <- DGEList(counts=a$counts,samples=a$samples,lib.size=a$samples$lib.size,norm.factors=a$samples$norm.factors)
      stopifnot(identical(colnames(y),a$metadata$pseudobulk_id))
      y <- estimateDisp(y,a$design,robust=TRUE)
      fit <- glmQLFit(y,a$design,robust=TRUE)
      test <- glmQLFTest(fit,coef=which(colnames(a$design)==a$coefficient))
      z <- topTags(test,n=Inf,sort.by='none')$table
      z <- data.frame(author_class=cl,cell_class=a$cell_class,gene=rownames(z),z,n_ad=sum(a$metadata$Diagnosis=='AD'),n_control=sum(a$metadata$Diagnosis=='Control'),residual_df=nrow(a$design)-qr(a$design)$rank,direction=a$direction,analysis_role=a$analysis_role)
      z$signed_sqrt_F <- sign(z$logFC)*sqrt(z$F)
      tabwrite(z,paste0('results/DE_',cl,'.tsv'))
      saveRDS(list(logCPM=a$logCPM,samples=a$metadata,metadata=a$metadata,design=a$design,library_factors=a$samples,counts=a$counts,cell_class=a$cell_class,coefficient=a$coefficient,direction=a$direction,analysis_role=a$analysis_role),paste0('results/normalized_',cl,'.rds'),compress='gzip')
      a$fit <- fit; a$test <- test; saveRDS(a,paste0('results/model_',cl,'.rds'),compress='gzip')
      allstats[[cl]] <- z
      data.frame(author_class=cl,status='PASS',genes=nrow(z),reason=NA_character_)
    },error=function(e) data.frame(author_class=cl,status='FAILED',genes=0,reason=conditionMessage(e)))
    fitting[[cl]] <- result;cat(cl,result$status,'\n');flush.console()
  }
  tabwrite(do.call(rbind,allstats),'results/human_donor_pseudobulk_full_DE.tsv')
  tabwrite(do.call(rbind,fitting),'results/fit_validation.tsv')
  saveRDS(lapply(prepared,function(a) list(logCPM=a$logCPM,samples=a$metadata,metadata=a$metadata,design=a$design,library_factors=a$samples,cell_class=a$cell_class,coefficient=a$coefficient,direction=a$direction,analysis_role=a$analysis_role)),'results/human_normalized_expression.rds',compress='gzip')
  capture.output(sessionInfo(),file='results/sessionInfo.txt')
  cat('FIT COMPLETE\n')
} else stop('Unknown stage')
