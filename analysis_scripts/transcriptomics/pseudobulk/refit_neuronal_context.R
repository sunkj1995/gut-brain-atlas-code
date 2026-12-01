#!/usr/bin/env Rscript
# Rscript fit_models.R <Source_Data/Animal_sensitivity/M239> <output> [--check-inputs]
options(stringsAsFactors=FALSE,warn=1)
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)>=2L)
input<-args[1];output<-args[2];dir.create(output,recursive=TRUE,showWarnings=FALSE)
setDTthreads(1L)
tab<-fread(file.path(input,'M239_counts.tsv'))
samples<-fread(file.path(input,'M239_samples.tsv'))
core_genes<-fread(file.path(input,'core_genes.tsv'))$gene
new<-as.matrix(tab[,-1]);rownames(new)<-tab$gene;storage.mode(new)<-'integer'
stopifnot(nrow(new)==31414L,ncol(new)==6L,nrow(samples)==6L,
          setequal(colnames(new),samples$canonical_animal_id),
          !anyNA(new),all(new>=0),all(table(samples$condition)==3L),
          sum(samples$n_new)==17598L)
samples[,condition_factor:=factor(condition,levels=c('SPF','GF'))]
setorder(samples,condition_factor,canonical_animal_id)
if('--check-inputs' %in% args){cat('INPUT PASS: 31414 genes; 6 registered IDs; 17598 nuclei\n');quit(status=0)}
suppressPackageStartupMessages(library(edgeR))
stopifnot(getRversion()=='4.4.1',as.character(packageVersion('edgeR'))=='4.4.2')
emit<-function(n,x) fwrite(x,file.path(output,n),sep='\t',quote=FALSE,na='NA')
fit_one <- function(m,s,tag,fixed_genes=NULL){
 m<-m[,s$canonical_animal_id,drop=FALSE];design<-model.matrix(~condition_factor,s)
 stopifnot(qr(design)$rank==2L,nrow(design)-qr(design)$rank>=3L)
 y<-DGEList(counts=m,group=s$condition_factor)
 keep<-if(is.null(fixed_genes)) filterByExpr(y,design=design) else rownames(y) %in% fixed_genes
 stopifnot(sum(keep)>=100L)
 y<-y[keep,,keep.lib.sizes=FALSE];y<-calcNormFactors(y,method='TMM');warnings<-character()
 ans<-withCallingHandlers({y<-estimateDisp(y,design,robust=TRUE);fit<-glmQLFit(y,design,robust=TRUE);tt<-glmQLFTest(fit,coef='condition_factorGF');list(y=y,fit=fit,tt=tt)},warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')})
 t<-as.data.table(topTags(ans$tt,n=Inf,sort.by='none')$table,keep.rownames='gene')
 setnames(t,c('logFC','logCPM','F','PValue','FDR'),c('log2FC_GF_vs_SPF','logCPM','QLF','p_value','FDR_within_unit'))
 t[,`:=`(log2FC_SPF_minus_GF=-log2FC_GF_vs_SPF,signed_rank_SPF_minus_GF=-sign(log2FC_GF_vs_SPF)*sqrt(pmax(QLF,0)),model=tag)]
 t[,effect_rank:=rank(-abs(log2FC_SPF_minus_GF),ties.method='min')]
 t[,evidence_rank:=rank(p_value,ties.method='min')]
 cpm<-cpm(ans$y,log=FALSE)
 exp<-rbindlist(lapply(intersect(core_genes,t$gene),function(g)data.table(model=tag,gene=g,canonical_animal_id=s$canonical_animal_id,condition=s$condition,raw_count=as.numeric(m[g,]),TMM_CPM=as.numeric(cpm[g,]))))
 diag<-data.table(model=tag,status='PASS',n_GF=sum(s$condition=='GF'),n_SPF=sum(s$condition=='SPF'),genes_tested=nrow(t),residual_df=nrow(design)-qr(design)$rank,warning_count=length(warnings),warnings=paste(unique(warnings),collapse=' | '),FDR_lt_0_10=sum(t$FDR_within_unit<.1),GF_higher=sum(t$FDR_within_unit<.1 & t$log2FC_SPF_minus_GF<0),SPF_higher=sum(t$FDR_within_unit<.1 & t$log2FC_SPF_minus_GF>0))
 list(results=t,expression=exp,diagnostic=diag)
}
out_new<-fit_one(new,samples,'current_M239')
emit('M239_all_tested_genes.tsv',out_new$results)
emit('core_gene_per_animal_expression.tsv',out_new$expression)
emit('gene_filter_membership.tsv',data.table(gene=rownames(new),tested=rownames(new)%in%out_new$results$gene))
diag<-list(out_new$diagnostic);loo<-list()
for(a in samples$canonical_animal_id){
 tag<-paste0('leave_out_',a)
 fit<-tryCatch(fit_one(new,samples[canonical_animal_id!=a],tag,fixed_genes=out_new$results$gene),error=function(e)e)
 if(inherits(fit,'error')){diag[[length(diag)+1L]]<-data.table(model=tag,status='FAILED',warnings=conditionMessage(fit));next}
 tab<-fit$results;tab[,`:=`(left_out_animal=a,FDR_within_unit=NULL)]
 loo[[a]]<-tab;diag[[length(diag)+1L]]<-fit$diagnostic[,`:=`(FDR_lt_0_10=NA_integer_,GF_higher=NA_integer_,SPF_higher=NA_integer_)]
}
emit('leave_one_animal_out_all_genes.tsv.gz',rbindlist(loo,fill=TRUE))
emit('model_diagnostics.tsv',rbindlist(diag,fill=TRUE))
writeLines(capture.output(sessionInfo()),file.path(output,'sessionInfo.txt'))
