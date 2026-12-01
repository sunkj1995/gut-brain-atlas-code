#!/usr/bin/env Rscript
# Post-hoc diagnostic only: primary eligibility and enrichment outputs stay unchanged.
options(stringsAsFactors=FALSE)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
root <- normalizePath(args[1],mustWork=TRUE)

suppressPackageStartupMessages({library(data.table);library(globaltest)})
set.seed(20260928)
base <- file.path(root,'pathway_rerun')
out <- file.path(base,'plateau_sensitivity')
dir.create(out,showWarnings=FALSE)
x <- fread(file.path(base,'compound_log2_abundance.tsv'))
mx <- as.matrix(x[,-'compound']); rownames(mx) <- x$compound
meta <- fread(file.path(root,'metabolite_rerun/inputs/sample_metadata.tsv'))
members <- fread(file.path(base,'measured_pathway_members.tsv'))
ann <- fread(file.path(base,'compound_annotation.tsv'))
effects <- fread(file.path(base,'compound_effects.tsv'))
primary <- fread(file.path(base,'quantitative_enrichment_all.tsv'))
master_sets <- split(members$compound,members$pathway_id)
master_sets <- master_sets[lengths(master_sets)>=3L]
stopifnot(length(master_sets)==57L)
path_names <- unique(members[,.(pathway_id,pathway_name)])
tissues <- c('feces','plasma','prefrontal_cortex','hippocampus','striatum','hypothalamus','brainstem','cerebellum')
focus <- c('mmu00480','mmu00230')
plateau_info <- function(v) {
  s <- sort(v)
  counts <- vapply(s,function(low)sum(s>=low & s<=low+1e-8),integer(1))
  low <- s[which.max(counts)]
  mask <- v>=low & v<=low+1e-8
  list(n=max(counts), value=mean(v[mask]), mask=mask)
}
stopifnot(plateau_info(c(rep(1,5),2:8))$n==5L,
          plateau_info(c(rep(1,4),2:9))$n==4L,
          plateau_info(c(1+seq(0,4)*1e-9,2:8))$n==5L)
all_flags <- list(); all_sensitivity <- list(); all_loo <- list()
for(tissue_now in tissues) {
  m <- meta[region==tissue_now]
  stopifnot(nrow(m)==12L,all(table(m$condition)==6L))
  y <- factor(m$condition,levels=c('GF','SPF'))
  ex <- t(mx[,m$sample,drop=FALSE])
  flags <- rbindlist(lapply(colnames(ex),function(cid) {
    v <- ex[,cid]; info <- plateau_info(v)
    data.table(tissue=tissue_now,compound=cid,maximum_identical_n=info$n,
      plateau_value=info$value,plateau_exclude=info$n>=5L,
      plateau_GF_n=sum(info$mask & m$condition=='GF'),
      plateau_SPF_n=sum(info$mask & m$condition=='SPF'),
      plateau_samples=paste(m$sample[info$mask],collapse=';'),
      minimum=min(v),maximum=max(v),log2_sd=sd(v))
  }))
  flags <- merge(flags,ann[,.(compound,feature_key,metabolite,level)],by='compound',sort=FALSE)
  all_flags[[tissue_now]] <- flags
  eligible <- effects[tissue==tissue_now & well_detected_both_groups==TRUE,compound]
  variable <- colnames(ex)[apply(ex,2,sd)>1e-8]
  primary_universe <- intersect(eligible,variable)
  diagnostic_universe <- setdiff(primary_universe,flags[plateau_exclude==TRUE,compound])
  sets <- lapply(master_sets,intersect,y=diagnostic_universe)
  kept <- sets[lengths(sets)>=3L]
  z <- data.table(tissue=tissue_now,pathway_id=names(sets),n_compounds=lengths(sets),
                 test_available=lengths(sets)>=3L,compounds=vapply(sets,paste,collapse=';',FUN.VALUE=character(1)))
  fit <- gt(y,ex[,diagnostic_universe,drop=FALSE],subsets=kept,model='logistic',standardize=TRUE,directional=FALSE)
  perm <- gt(y,ex[,diagnostic_universe,drop=FALSE],subsets=kept,model='logistic',standardize=TRUE,directional=FALSE,permutations=9999)
  results <- data.table(pathway_id=names(kept),p_value=as.numeric(p.value(fit)),permutation_p=as.numeric(p.value(perm)))
  z <- merge(z,results,by='pathway_id',all.x=TRUE,sort=FALSE)
  z[,q_within_compartment_BH_n57:=p.adjust(p_value,method='BH',n=57L)]
  z[,permutation_q_within_compartment_BH_n57:=p.adjust(permutation_p,method='BH',n=57L)]
  z <- merge(z,path_names,by='pathway_id',sort=FALSE)
  all_sensitivity[[tissue_now]] <- z
  capture.output(summary(perm),file=file.path(out,paste0('permutation_summary_',tissue_now,'.txt')))

  # Leave one compound out from each PRIMARY focus pathway, not the filtered version.
  for(pid in focus) {
    compounds <- intersect(master_sets[[pid]],primary_universe)
    loo_sets <- setNames(lapply(compounds,function(cid)setdiff(compounds,cid)),compounds)
    stopifnot(all(lengths(loo_sets)>=3L))
    lf <- gt(y,ex[,primary_universe,drop=FALSE],subsets=loo_sets,model='logistic',standardize=TRUE,directional=FALSE)
    lp <- gt(y,ex[,primary_universe,drop=FALSE],subsets=loo_sets,model='logistic',standardize=TRUE,directional=FALSE,permutations=9999)
    one <- data.table(tissue=tissue_now,pathway_id=pid,omitted_compound=compounds,
      n_remaining=lengths(loo_sets),p_value_raw=as.numeric(p.value(lf)),permutation_p_raw=as.numeric(p.value(lp)))
    one <- merge(one,flags[,.(omitted_compound=compound,omitted_name=metabolite,omitted_plateau=plateau_exclude)],by='omitted_compound',sort=FALSE)
    all_loo[[paste(tissue_now,pid)]] <- one
  }
  cat(tissue_now,': plateau compounds=',sum(flags$plateau_exclude),'remaining tested pathways=',length(kept),'\n')
}
flag_table <- rbindlist(all_flags)
fwrite(flag_table,file.path(out,'compound_tissue_plateau_flags.tsv'),sep='\t')
heatmap_flags <- merge(members[pathway_id %in% focus,.(pathway_id,pathway_name,compound)],flag_table,by='compound',allow.cartesian=TRUE)
fwrite(heatmap_flags,file.path(out,'FG_compound_tissue_plateau_flags.tsv'),sep='\t')
res <- rbindlist(all_sensitivity)
res[,q_all_compartments_BH_n456:=p.adjust(p_value,method='BH',n=456L)]
res[,permutation_q_all_compartments_BH_n456:=p.adjust(permutation_p,method='BH',n=456L)]
res <- merge(res,primary[,.(tissue,pathway_id,primary_n_compounds=n_compounds,
 primary_q_within=q_within_compartment,primary_q_pooled=q_all_compartments,
 primary_permutation_q_pooled=permutation_q_all_compartments)],by=c('tissue','pathway_id'),all.x=TRUE)
fwrite(res,file.path(out,'plateau_exclusion_all_pathways.tsv'),sep='\t')
fwrite(res[pathway_id %in% focus],file.path(out,'FG_plateau_exclusion.tsv'),sep='\t')
loo <- rbindlist(all_loo)
fwrite(loo,file.path(out,'FG_leave_one_compound_out_raw_P.tsv'),sep='\t')
summary <- loo[,.(models=.N,max_raw_p=max(p_value_raw),max_permutation_raw_p=max(permutation_p_raw),
 all_LOO_raw_P_below_0p05=all(p_value_raw<.05),all_LOO_permutation_raw_P_below_0p05=all(permutation_p_raw<.05)),by=.(tissue,pathway_id)]
fwrite(summary,file.path(out,'FG_leave_one_out_summary.tsv'),sep='\t')
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
writeLines(c('Post-hoc diagnostic, not a replacement primary analysis.',
 'Condition-blind rule: exclude a compound in a compartment when at least 5 of its 12 log2 abundances fall within an interval of width 1e-8.',
 'This identifies repeated-value plateaus. It does not identify instrument detection limits or prove imputation.',
 'All 57 master pathways retained as rows; fewer than 3 retained variable eligible compounds is unavailable, not nonsignificant.',
 'BH denominators remain 57 per compartment and 456 across all eight compartments, including unavailable slots.',
 'Leave-one-compound-out uses the primary full pathway and reports raw asymptotic and exact-permutation P values, without claiming multiple-testing-adjusted sensitivity inference.',
 'GF/SPF labels are used to describe plateau sample membership after the condition-blind exclusion decision, never to select excluded compounds.'),file.path(out,'README.txt'))
stopifnot(nrow(res)==456L,nrow(loo)==200L,!anyDuplicated(flag_table[,.(compound,tissue)]))
print(res[pathway_id %in% focus,.(pathway_id,tissue,n_compounds,q_all_compartments_BH_n456,permutation_q_all_compartments_BH_n456)])
print(summary)
