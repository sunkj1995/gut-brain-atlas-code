#!/usr/bin/env Rscript
# Reuse the v1 MAST-rank/fgsea implementation; freeze v3 universes and families.
# descriptive gene-set enrichment, not LD-aware genetic-risk inference.
suppressPackageStartupMessages({library(data.table); library(fgsea)})
setDTthreads(4L)
if (.Platform$OS.type == "windows") Sys.setlocale("LC_CTYPE", "English_United States.utf8")
source("paths.R")
root <- output_dir('gwas')
out<-file.path(root,"results")
mode<-"updated"
logs <- file.path(root,"logs",paste0("gwas_",mode))
dir.create(out, recursive=TRUE, showWarnings=FALSE)
dir.create(logs, recursive=TRUE, showWarnings=FALSE)
write_tsv <- function(x, stem) fwrite(x, file.path(out, paste0("gwas_", stem, ".tsv")), sep="\t", na="NA")
clock_start <- Sys.time()
contract <- data.table(
  item=c("frozen_before_execution", "direction", "interpretation", "primary_rank_background",
         "primary_unit_family", "primary_module_family", "module_gene_coverage",
         "module_rank", "rank_statistic", "diseases", "foreground", "fgsea_parameters",
         "primary_threshold", "secondary_q", "sensitivity", "seed", "scope", "literature_boundary"),
  value=c(as.character(clock_start), "positive = SPF higher; negative = GF higher",
          "Disease-associated gene-set location in mouse response ranks; not genetic-risk direction",
          "Finite non-technical MAST-ranked genes with unique 1:1 human orthologues",
          "BH across all 119 brain units x 5 diseases = 595 planned tests",
          "BH across corrected brain-containing CRMs x 5 diseases; brainless modules remain untested",
          "Gene ranked only if available in >= ceiling(0.50 x brain members of that CRM)",
          "Median signed MAST rank across available brain members; no zero imputation",
          "sign(-MAST_GF_vs_SPF) x qnorm(clamped p/2, upper tail) + 1e-5 x (-MAST_GF_vs_SPF)",
          "AD;MS;PD;MDD;SCZ, retained from original a priori disease list",
          "Existing GWAS_Catalog_2025.gmt mapped using unique scDRS human-mouse homologues",
          "fgseaMultilevel; minSize=10; maxSize=1000; eps=1e-10; scoreType=std; nproc=1",
          "Global BH q < 0.05", "Within-disease BH and fgsea per-unit padj retained but not primary",
          "Same corrected CRM/coverage/MAST ranks, all available non-technical mouse genes as background",
          "20260924 + deterministic test-block/key index", "No re-estimation of cell-level differential expression",
          "Hahn et al. Cell 2023 DOI 10.1016/j.cell.2023.07.027 provides question-level precedent; fgsea is project implementation")
)
write_tsv(contract, "analysis_contract")
writeLines(capture.output(sessionInfo()), file.path(logs, "gwas_sessionInfo.txt"))

membership_path <- ref('analysis_unit_metadata.tsv')
mast_path <- input('MAST_brain119.tsv.gz')
orth_path <- ref('mouse_human_homologs.txt')
gmt_path <- input('GWAS_Catalog_2025.gmt')
input_files <- c(membership_path, mast_path, orth_path, gmt_path)
stopifnot(all(file.exists(input_files)))
write_tsv(data.table(path=input_files, md5=unname(tools::md5sum(input_files)), bytes=file.info(input_files)$size), "input_registry")
members <- fread(membership_path)
stopifnot(nrow(members)==157L, uniqueN(members$mast_unit_id)==157L)
brain <- members[compartment=="brain" & ((celltype_major_v1_2_1=="Neuron" & assay_modality=="snRNA") |
                    (celltype_major_v1_2_1!="Neuron" & assay_modality=="scRNA"))]
stopifnot(nrow(brain)==119L, uniqueN(brain$mast_unit_id)==119L)
write_tsv(brain, "frozen_brain_units")
orth <- fread(orth_path)
stopifnot(uniqueN(orth$MOUSE_GENE_SYM)==nrow(orth), uniqueN(orth$HUMAN_GENE_SYM)==nrow(orth))
traits <- c(AD="Alzheimers Disease", MS="Multiple Sclerosis", PD="Parkinsons Disease",
            MDD="Major Depressive Disorder", SCZ="Schizophrenia")
gmt <- readLines(gmt_path, warn=FALSE)
human_sets <- rbindlist(lapply(names(traits), function(d) {
  hit <- gmt[startsWith(gmt, paste0(traits[[d]], "\t"))]
  stopifnot(length(hit)==1L)
  data.table(disease=d, human_gene=unique(strsplit(hit, "\t", fixed=TRUE)[[1]][-c(1L,2L)]))
}))
mapped <- unique(merge(human_sets, orth, by.x="human_gene", by.y="HUMAN_GENE_SYM"))
write_tsv(mapped, "mapped_gene_sets")
pathways <- lapply(split(mapped$MOUSE_GENE_SYM, mapped$disease), unique)
orth_cov <- merge(human_sets[, .(human_genes=uniqueN(human_gene)), by=disease],
                  mapped[, .(mapped_genes=uniqueN(MOUSE_GENE_SYM)), by=disease], by="disease")
orth_cov[, mapping_fraction:=mapped_genes/human_genes]
write_tsv(orth_cov, "orthologue_coverage")

message("Reading existing MAST results: ", as.character(Sys.time()))
cols <- c("mast_unit_id", "gene", "p_value", "mast_effect_log2_GF_vs_SPF", "technical_gene_flag")
mast <- fread(mast_path, select=cols)
mast <- mast[mast_unit_id %chin% brain$mast_unit_id]
is_technical <- mast$technical_gene_flag %in% c(TRUE,"TRUE","True",1L,"1")
mast <- mast[!is_technical & is.finite(p_value) & is.finite(mast_effect_log2_GF_vs_SPF) & !is.na(gene) & nzchar(gene)]
stopifnot(nrow(mast)==uniqueN(mast, by=c("mast_unit_id","gene")), all(mast$p_value>=0 & mast$p_value<=1))
mast[, effect_SPF_minus_GF := -mast_effect_log2_GF_vs_SPF]
mast[, rank_stat := sign(effect_SPF_minus_GF) * qnorm(pmax(pmin(p_value/2,0.499999),1e-300), lower.tail=FALSE) +
       1e-5*effect_SPF_minus_GF]
mast[, orthologue_eligible := gene %chin% orth$MOUSE_GENE_SYM]
stopifnot(all(is.finite(mast$rank_stat)), uniqueN(mast$mast_unit_id)==119L)
unit_cov <- mast[, .(ranked_genes_all=.N, ranked_genes_orthologue=sum(orthologue_eligible)), by=mast_unit_id]
unit_cov[, orthologue_fraction:=ranked_genes_orthologue/ranked_genes_all]
write_tsv(merge(brain, unit_cov, by="mast_unit_id"), "unit_background_coverage")

crm_levels <- sort(unique(members[grepl("^CRM[0-9]+$", response_module)]$response_module))
mod_members <- brain[response_module %chin% crm_levels]
mod_counts <- merge(data.table(response_module=crm_levels),
                    mod_members[, .(brain_members=.N), by=response_module], by="response_module", all.x=TRUE)
mod_counts[is.na(brain_members), brain_members:=0L]
mod_counts[, minimum_gene_support:=ceiling(brain_members*0.50)]
mod_ranks <- merge(mast[, .(mast_unit_id, gene, rank_stat, orthologue_eligible)],
                   mod_members[, .(mast_unit_id, response_module)], by="mast_unit_id")
mod_ranks <- mod_ranks[, .(rank_stat=median(rank_stat), supporting_units=.N,
                          orthologue_eligible=all(orthologue_eligible)), by=.(response_module,gene)]
mod_ranks <- merge(mod_ranks,mod_counts,by="response_module")
mod_ranks[, coverage_fraction:=supporting_units/brain_members]
mod_ranks[, passes_coverage:=supporting_units>=minimum_gene_support]
write_tsv(mod_ranks, "module_gene_coverage_and_ranks")
mcov <- mod_ranks[, .(available_genes=.N, genes_pass_coverage=sum(passes_coverage),
                     primary_genes=sum(passes_coverage & orthologue_eligible)), by=response_module]
mcov <- merge(mod_counts,mcov,by="response_module",all.x=TRUE)
for(col in c("available_genes","genes_pass_coverage","primary_genes")) set(mcov, which(is.na(mcov[[col]])),col,0L)
write_tsv(mcov, "module_background_coverage")
mod_ranks <- mod_ranks[passes_coverage==TRUE]

warning_log <- character()
run_one <- function(dt, key, seed, background, scope) {
  set.seed(seed)
  ranks <- dt$rank_stat; names(ranks) <- dt$gene
  ranks <- sort(ranks,decreasing=TRUE)
  if(!length(ranks)) {
    return(data.table(disease=names(traits),pval=NA_real_,padj=NA_real_,log2err=NA_real_,ES=NA_real_,NES=NA_real_,
                      size=0L,leadingEdge=NA_character_,test_id=key,background=background,scope=scope,
                      rank_genes=0L,test_status="not_tested_no_brain_members"))
  }
  ans <- withCallingHandlers(fgseaMultilevel(pathways=pathways,stats=ranks,minSize=10,maxSize=1000,
                                           eps=1e-10,scoreType="std",nproc=1), warning=function(w) {
    warning_log <<- c(warning_log,paste(scope,background,key,conditionMessage(w),sep=" | "))
    invokeRestart("muffleWarning")
  })
  ans[, leadingEdge:=vapply(leadingEdge,paste,collapse=";",FUN.VALUE=character(1))]
  setnames(ans,"pathway","disease")
  ans <- merge(data.table(disease=names(traits)),ans,by="disease",all.x=TRUE)
  ans[, `:=`(test_id=key,background=background,scope=scope,rank_genes=length(ranks),
             test_status=fifelse(is.finite(pval),"tested","not_tested_or_numerical_failure"))]
  ans
}
run_block <- function(dt, id_col, keys, scope, background, seed_base) {
  if(background=="orthologue_primary") dt <- dt[orthologue_eligible==TRUE]
  parts <- split(dt,dt[[id_col]])
  ans <- rbindlist(lapply(seq_along(keys),function(i) {
    key <- keys[[i]]; part <- parts[[key]]
    if(is.null(part)) part <- data.table(gene=character(),rank_stat=numeric())
    z <- run_one(part,key,seed_base+i,background,scope)
    if(i %% 10L==0L || scope=="module") message(scope," | ",background," | ",i,"/",length(keys)," | ",Sys.time())
    z
  }),fill=TRUE)
  planned <- length(keys)*length(traits)
  stopifnot(nrow(ans)==planned)
  family_n <- if(scope=="module") sum(mod_counts$brain_members > 0L)*length(traits) else 595L
  within_n <- if(scope=="module") sum(mod_counts$brain_members > 0L) else 119L
  ans[, FDR_global:=p.adjust(pval,method="BH",n=family_n)]
  ans[, FDR_within_disease:=p.adjust(pval,method="BH",n=within_n),by=disease]
  ans[, `:=`(planned_display_rows=planned,planned_family_tests=family_n,primary_significant=FDR_global<0.05)]
  setnames(ans,"test_id",id_col)
  write_tsv(ans,paste(scope,background,"results",sep="_"))
  ans
}

unit_keys <- sort(brain$mast_unit_id)
run_block(mod_ranks,"response_module",crm_levels,"module","orthologue_primary",20260924L)
run_block(mod_ranks,"response_module",crm_levels,"module","all_mouse_sensitivity",20262924L)
run_block(mast,"mast_unit_id",unit_keys,"unit","orthologue_primary",20261924L)
run_block(mast,"mast_unit_id",unit_keys,"unit","all_mouse_sensitivity",20263924L)
for(scope in c("module","unit")) {
 id_col<-if(scope=="module")"response_module" else "mast_unit_id"
 primary<-fread(file.path(out,paste0("gwas_",scope,"_orthologue_primary_results.tsv")))
 sensitivity<-fread(file.path(out,paste0("gwas_",scope,"_all_mouse_sensitivity_results.tsv")))
 cols<-c(id_col,"disease","NES","pval","FDR_global","size","rank_genes")
 x<-merge(primary[,..cols],sensitivity[,..cols],by=c(id_col,"disease"),suffixes=c("_primary","_all_mouse"))
 x[,`:=`(same_direction=sign(NES_primary)==sign(NES_all_mouse),significant_primary=FDR_global_primary<.05,significant_all_mouse=FDR_global_all_mouse<.05)]
 write_tsv(x,paste0(scope,"_background_sensitivity"))
}
results<-rbindlist(lapply(c("module_orthologue_primary","unit_orthologue_primary","module_all_mouse_sensitivity","unit_all_mouse_sensitivity"),function(stem)fread(file.path(out,paste0("gwas_",stem,"_results.tsv")))),fill=TRUE)
summary<-results[,.(rows=.N,tested=sum(is.finite(pval)),global_q05=sum(FDR_global<.05),global_q10=sum(FDR_global<.10)),by=.(scope,background)]
write_tsv(summary,"result_summary")
writeLines(warning_log,file.path(logs,"gwas_fgsea_warnings.txt"))
writeLines(capture.output(sessionInfo()),file.path(logs,"sessionInfo.txt"))
print(summary);cat("GWAS_MODE_COMPLETED",mode,"\n")
