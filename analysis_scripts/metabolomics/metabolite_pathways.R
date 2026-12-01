options(stringsAsFactors=FALSE)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
root <- normalizePath(args[1],mustWork=TRUE)

suppressPackageStartupMessages({library(data.table);library(globaltest)})
set.seed(20260928)
od <- file.path(root,'pathway_rerun')
x <- fread(file.path(od,'compound_log2_abundance.tsv'))
ids <- x$compound
mx <- as.matrix(x[, -'compound'])
rownames(mx) <- ids
meta <- fread(file.path(root,'metabolite_rerun/inputs/sample_metadata.tsv'))[condition %in% c('GF','SPF')]
members <- fread(file.path(od,'measured_pathway_members.tsv'))
effects <- fread(file.path(od,'compound_effects.tsv'))
paths <- unique(members[,.(pathway_id,pathway_name)])
tissues <- c('feces','plasma','prefrontal_cortex','hippocampus','striatum','hypothalamus','brainstem','cerebellum')
out <- list()
ora <- list()
for (tissue_now in tissues) {
  m <- meta[region==tissue_now]
  stopifnot(nrow(m)==12L, all(table(m$condition)==6L))
  y <- factor(m$condition, levels=c('GF','SPF'))
  ex <- t(mx[,m$sample,drop=FALSE])
  e <- effects[tissue==tissue_now]
  eligible <- e[well_detected_both_groups==TRUE,compound]
  variable <- colnames(ex)[apply(ex,2,sd)>1e-8]
  universe <- intersect(eligible,variable)
  sets <- split(members$compound,members$pathway_id)
  sets <- lapply(sets,intersect,y=universe)
  sets <- sets[lengths(sets)>=3L]
  fit <- gt(y, ex[,universe,drop=FALSE], subsets=sets, model='logistic', standardize=TRUE, directional=FALSE)
  perm <- gt(y, ex[,universe,drop=FALSE], subsets=sets, model='logistic', standardize=TRUE, directional=FALSE, permutations=9999)
  z <- data.table(tissue=tissue_now,pathway_id=names(sets),n_compounds=lengths(sets),
                  p_value=as.numeric(p.value(fit)), permutation_p=as.numeric(p.value(perm)),
                  statistic=as.numeric(result(fit)[,'Statistic']), compounds=vapply(sets,paste,collapse=';',FUN.VALUE=character(1)))
  capture.output(summary(perm),file=file.path(od,paste0('permutation_summary_',tissue_now,'.txt')))
  z[,q_within_compartment:=p.adjust(p_value,'BH')]
  z[,permutation_q_within_compartment:=p.adjust(permutation_p,'BH')]
  out[[tissue_now]] <- merge(z,paths,by='pathway_id',sort=FALSE)
  # Fisher ORA is sensitivity to the pre-existing differential-metabolite threshold.
  annotated_universe <- intersect(universe,unique(members$compound))
  hits <- intersect(annotated_universe,e[supported_FDR10_effect1p2_level1_2_QC==TRUE,compound])
  oo <- rbindlist(lapply(names(sets),function(pid) {
    mm <- intersect(sets[[pid]],annotated_universe)
    k <- length(intersect(mm,hits)); n <- length(hits); M <- length(mm); N <- length(annotated_universe)
    data.table(tissue=tissue_now,pathway_id=pid,overlap=k,n_hits=n,path_size=M,universe_size=N,
               p_value=phyper(k-1,M,N-M,n,lower.tail=FALSE),
               enrichment_ratio=if(n>0) (k/n)/(M/N) else NA_real_)
  }))
  oo[,q_within_compartment:=p.adjust(p_value,'BH')]
  ora[[tissue_now]] <- merge(oo,paths,by='pathway_id',sort=FALSE)
  cat(tissue_now, 'tested=',nrow(z),'q<0.05=',sum(z$q_within_compartment<.05),'\n')
}
res <- rbindlist(out)
res[,q_all_compartments:=p.adjust(p_value,'BH')]
res[,permutation_q_all_compartments:=p.adjust(permutation_p,'BH')]
fwrite(res,file.path(od,'quantitative_enrichment_all.tsv'),sep='\t')
ores <- rbindlist(ora)
ores[,q_all_compartments:=p.adjust(p_value,'BH')]
fwrite(ores,file.path(od,'ORA_sensitivity_all.tsv'),sep='\t')
capture.output(sessionInfo(),file=file.path(od,'sessionInfo.txt'))
stopifnot(all(res$p_value>=0 & res$p_value<=1),all(res$q_within_compartment>=res$p_value-1e-12))
