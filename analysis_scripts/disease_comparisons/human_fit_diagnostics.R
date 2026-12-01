suppressPackageStartupMessages({library(edgeR); library(jsonlite)})
source("paths.R")
base <- output('human_replication/results')
out <- list(); summaries <- list()
for(cl in c('ASC','EX','INH','MG','ODC','OPC','PER.END')) {
  a <- readRDS(file.path(base,paste0('model_',cl,'.rds')))
  fit <- a$fit
  stopifnot(identical(fit$design,a$design),identical(rownames(fit$counts),rownames(a$test$table)))
  ci <- which(colnames(fit$design)==a$coefficient)
  stopifnot(length(ci)==1L,a$coefficient=='DiagnosisAD')
  # Exact installed edgeR glmLRT null fit; dispersion and QL fit remain frozen.
  dispersion <- fit$dispersion/fit$average.ql.dispersion
  null <- glmFit(fit$counts,design=fit$design[,-ci,drop=FALSE],offset=fit$offset,
                 weights=fit$weights,dispersion=dispersion,prior.count=0)
  n <- nrow(fit$counts)
  stopifnot(length(fit$failed)==n,length(null$failed)==n)
  z <- data.frame(author_class=cl,gene=rownames(fit$counts),F=a$test$table$F,
                  full_failed=as.logical(fit$failed),null_failed=as.logical(null$failed),
                  full_deviance=fit$deviance,null_deviance=null$deviance)
  z$test_valid <- is.finite(z$F) & !is.na(z$full_failed) & !is.na(z$null_failed) &
                   !z$full_failed & !z$null_failed & z$F>=0
  z$reason <- vapply(seq_len(n),function(i) {
    r <- c(if(is.na(z$full_failed[i])) 'full_status_unknown' else if(z$full_failed[i]) 'full_fit_failed',
           if(is.na(z$null_failed[i])) 'null_status_unknown' else if(z$null_failed[i]) 'null_fit_failed',
           if(!is.finite(z$F[i])) 'nonfinite_F' else if(z$F[i]<0) 'negative_F')
    if(length(r)) paste(r,collapse=';') else 'valid'
  },character(1))
  stopifnot(all(z$test_valid==(z$reason=='valid')))
  out[[cl]] <- z
  summaries[[cl]] <- data.frame(author_class=cl,genes=n,full_failed=sum(z$full_failed),
    null_failed=sum(z$null_failed),negative_F=sum(z$F<0,na.rm=TRUE),invalid=sum(!z$test_valid),
    failed_with_nonnegative_F=sum((z$full_failed|z$null_failed)&is.finite(z$F)&z$F>=0),
    negative_F_without_fit_failure=sum(z$F<0&!z$full_failed&!z$null_failed,na.rm=TRUE))
  print(summaries[[cl]]);flush.console()
}
z <- do.call(rbind,out); s <- do.call(rbind,summaries)
write.table(z,file.path(base,'all_gene_fit_diagnostics.tsv'),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
summary <- list(status='DIAGNOSTIC_COMPLETE',edgeR_version=as.character(packageVersion('edgeR')),
  no_full_refit=TRUE,no_dispersion_or_QL_reestimation=TRUE,original_DE_unchanged=TRUE,
  null_fit='Exact glmLRT null: same counts; remove DiagnosisAD; original offset and weights; dispersion=fit$dispersion/fit$average.ql.dispersion; prior.count=0',
  validity_rule='Full or null fit failed, unknown failure state, nonfinite F, or F<0 => invalid',
  by_class=s,totals=as.list(colSums(s[,-1])),invalid_tests=z[!z$test_valid,c('author_class','gene','F','full_failed','null_failed','test_valid','reason')])
write_json(summary,file.path(base,'all_gene_fit_diagnostics_summary.json'),pretty=TRUE,auto_unbox=TRUE,na='null',digits=16)
print(summary$totals)
