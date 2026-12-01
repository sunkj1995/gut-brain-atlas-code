#!/usr/bin/env Rscript
# Export fgsea's deterministic plotting data; never rerun stochastic inference.
suppressPackageStartupMessages({library(data.table); library(fgsea); library(jsonlite)})
setDTthreads(4L)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
root <- normalizePath(args[1],mustWork=TRUE)
src <- file.path(root,"transcriptome_rerun")
out <- file.path(root,"pathway_programs/enrichment_curves")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
paths <- c(ranking=file.path(src,"results/frozen_MAST_SPF_minus_GF_ranks.tsv.gz"),
           membership=file.path(src,"reference/kegg_mouse_metabolic_gene_membership.tsv"),
           result=file.path(src,"results/KEGG_metabolic_fgsea_all119units.tsv.gz"))
ranks <- fread(paths[["ranking"]])
members <- fread(paths[["membership"]])
frozen <- fread(paths[["result"]])
curves <- list()
for(id in c("M275","M277")) {
  x <- ranks[mast_unit_id==id]
  setorder(x,-rank_stat,gene)
  stats <- setNames(x$rank_stat,x$gene)
  stopifnot(length(stats)>0L,all(is.finite(stats)),!anyDuplicated(names(stats)),!anyDuplicated(stats))
  for(pid in c("mmu00190","mmu00600")) {
    f <- frozen[mast_unit_id==id & pathway_id==pid]
    stopifnot(nrow(f)==1L,f$tissue_or_region=="prefrontal_cortex",f$assay_modality=="scRNA")
    genes <- unique(members[pathway_id==pid,gene])
    hits <- which(names(stats)%in%genes)
    test <- calcGseaStat(stats,selectedStats=hits,gseaParam=1,
                        returnAllExtremes=TRUE,returnLeadingEdge=TRUE,scoreType="std")
    pd <- plotEnrichmentData(pathway=genes,stats=stats,gseaParam=1)
    actual_le <- names(stats)[test$leadingEdge]
    frozen_le <- strsplit(f$leadingEdge,";",fixed=TRUE)[[1L]]
    curve_ES <- if(f$ES>0) max(pd$curve$ES) else min(pd$curve$ES)
    stopifnot(abs(test$res-f$ES)<1e-12,abs(curve_ES-f$ES)<1e-12,
              identical(actual_le,frozen_le),identical(pd$ticks$rank,hits),
              length(hits)==f$size,all(frozen_le%in%genes),all(frozen_le%in%names(stats)))
    key <- paste(id,pid,sep="_")
    curves[[key]] <- list(
      unit=id,cell_label=f$analysis_label_v1_2_1,region="PFC",modality=f$assay_modality,
      pathway=pid,pathway_name=f$pathway_name,N=length(stats),nset=length(hits),
      full_frozen_gene_set_size=length(genes),ES=f$ES,NES=f$NES,
      pooledFDR=f$padj_global,within_unit_FDR=f$padj_within_unit,p_value=f$pval,
      p_value_at_original_floor=f$pval<=1e-10,
      curve=list(x=pd$curve$rank,y=pd$curve$ES),hit_ranks=pd$ticks$rank,
      hit_genes=names(stats)[hits],hit_signed_stats=pd$ticks$stat,
      ranked_gene_names=names(stats),ranked_signed_stats=as.numeric(stats),
      stats=list(rank=pd$stats$rank,stat=pd$stats$stat),
      leadingEdge=frozen_le,leadingEdge_ranks=test$leadingEdge,
      verification=list(ES_error=test$res-f$ES,curve_ES_error=curve_ES-f$ES,
        ordered_leadingEdge_identical=identical(actual_le,frozen_le),
        membership_matches_frozen_size=length(hits)==f$size,
        hits_identical=identical(pd$ticks$rank,hits),all_leadingEdge_in_pathway=all(frozen_le%in%genes),
        rank_ties=0L))
    message(key,": N=",length(stats)," nset=",length(hits)," ES=",f$ES,
            " NES=",f$NES," LE=",length(actual_le)," all checks PASS")
  }
}
manifest <- data.table(role=names(paths),path=unname(paths),
                      md5=unname(tools::md5sum(paths)),bytes=file.info(paths)$size)
payload <- list(curves=curves,source_manifest=manifest,
  reconstruction=list(function_used="fgsea::plotEnrichmentData",gseaParam=1,
    ordered_stats="All frozen eligible genes; rank_stat descending then gene ascending; no pathway-only or DE-only filtering.",
    rank_formula="sign(effect_SPF_minus_GF)*qnorm(clamp(p_value/2,1e-300,0.499999),lower.tail=FALSE)+1e-5*effect_SPF_minus_GF",
    x_axis="Full gene rank: SPF end at left; GF end at right.",
    y_axis="Running enrichment score (ES), not normalized enrichment score (NES).",
    inference="P, NES and FDR copied from frozen results. No fgseaMultilevel rerun or new random inference.",
    original_fgsea_parameters=list(minSize=10,maxSize=500,gseaParam=1,sampleSize=101,
      eps=1e-10,nPermSimple=2000,scoreType="std",nproc=1,
      seed_M275=20261013L,seed_M277=20261015L),
    original_correction="BH within each state; pooled BH across all 5419 eligible tests.",
    fgsea_version=as.character(packageVersion("fgsea")),R_version=R.version.string))
outfile <- file.path(out,"PFC_COP_MOL_OXPHOS_sphingolipid_curves.json")
write_json(payload,outfile,pretty=TRUE,auto_unbox=TRUE,digits=16,dataframe="rows")
check <- read_json(outfile,simplifyVector=TRUE)
stopifnot(length(check$curves)==4L,
          all(vapply(check$curves,function(z)z$verification$ordered_leadingEdge_identical,logical(1))))
message("WROTE ",outfile)
