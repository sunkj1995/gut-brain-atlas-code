#!/usr/bin/env Rscript
# Apply the same animal-level score used for oxidative phosphorylation.
suppressPackageStartupMessages({library(data.table); library(edgeR); library(Matrix); library(jsonlite)})
setDTthreads(4L)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
root <- normalizePath(args[1],mustWork=TRUE)
out <- file.path(root, "pathway_programs/sphingolipids")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
emit <- function(x, name) fwrite(x, file.path(out, name), sep="\t", na="NA")
gsea_file <- file.path(root,"transcriptome_rerun/results/KEGG_metabolic_fgsea_all119units.tsv.gz")
mast_file <- file.path(root,"transcriptome_rerun/results/frozen_MAST_SPF_minus_GF_ranks.tsv.gz")
genes_file <- file.path(root,"transcriptome_rerun/reference/kegg_mouse_metabolic_gene_membership.tsv")
bundle_file <- file.path(out,"three_state_counts.rds")
all_gsea <- fread(gsea_file)[pathway_id=="mmu00600" & NES<0 & padj_within_unit<0.05]
stopifnot(nrow(all_gsea)==8L, all(all_gsea$assay_modality=="scRNA"))
labels <- c("COP","MOL","Astrocyte")
gsea <- all_gsea[tissue_or_region=="prefrontal_cortex"]
gsea[,state_order:=match(analysis_label_v1_2_1,labels)]
setorder(gsea,state_order)
stopifnot(nrow(gsea)==3L,identical(gsea$analysis_label_v1_2_1,labels),all(gsea$padj_global<0.05))
ids <- gsea$mast_unit_id
allids <- all_gsea$mast_unit_id
members <- fread(genes_file)[pathway_id=="mmu00600"]
pathgenes <- sort(unique(members$gene))
emit(members,"G_full_fixed_KEGG_sphingolipid_gene_set.tsv")
emit(gsea,"G_frozen_GSEA_3states.tsv")
emit(all_gsea,"G_frozen_GSEA_all8_GF_supported_states.tsv")
le <- rbindlist(lapply(seq_len(nrow(all_gsea)),function(i) data.table(
  mast_unit_id=all_gsea$mast_unit_id[i],gene=strsplit(all_gsea$leadingEdge[i],";",fixed=TRUE)[[1L]],leading_edge=TRUE)))
stopifnot(all(le$gene %chin% pathgenes),uniqueN(le,by=c("mast_unit_id","gene"))==nrow(le))
mast <- fread(mast_file)[mast_unit_id %chin% allids & gene %chin% pathgenes]
stopifnot(uniqueN(mast,by=c("mast_unit_id","gene"))==nrow(mast))
all_eff <- merge(CJ(mast_unit_id=allids,gene=pathgenes),mast,by=c("mast_unit_id","gene"),all.x=TRUE)
all_eff <- merge(all_eff,le,by=c("mast_unit_id","gene"),all.x=TRUE)
all_eff[is.na(leading_edge),leading_edge:=FALSE]
all_eff[,tested:=is.finite(effect_SPF_minus_GF)]
all_eff <- merge(all_eff,all_gsea[,.(mast_unit_id,analysis_label_v1_2_1,assay_modality,region_short,tissue_or_region)],by="mast_unit_id")
setorder(all_eff,region_short,mast_unit_id,gene)
emit(all_eff,"G_all_pathway_gene_effects_all8_GF_supported_states.tsv")
eff <- copy(all_eff[mast_unit_id %chin% ids])
eff[,state_order:=match(mast_unit_id,ids)]
selection <- eff[,.(leading_edge_state_count=sum(leading_edge),tested_states=sum(tested),
                    mean_abs_effect=mean(abs(effect_SPF_minus_GF),na.rm=TRUE)),by=gene]
selection <- selection[leading_edge_state_count>=2L & tested_states==3L]
setorder(selection,-leading_edge_state_count,-mean_abs_effect,gene)
selection[,display_rank:=seq_len(.N)]
selection[,selected:=display_rank<=18L]
stopifnot(nrow(selection)>0L)
emit(selection,"G_recurrent_LE_selection_all_eligible.tsv")
eff <- merge(eff,selection[,.(gene,leading_edge_state_count,display_rank,selected)],by="gene",all.x=TRUE)
eff[is.na(selected),selected:=FALSE]
setorder(eff,display_rank,gene,state_order)
emit(eff,"G_all_pathway_gene_effects.tsv")
emit(eff[selected==TRUE],"G_display_gene_effects.tsv")
message("HEATMAP READY: ",sum(selection$selected)," genes; ",nrow(selection)," recurrent eligible")
stopifnot(file.exists(bundle_file))
b <- readRDS(bundle_file)
s <- as.data.table(b$samples)
stopifnot(identical(colnames(b$counts),s$pb_sample_id),all(ids %chin% s$mast_unit_id))
chosen <- s[mast_unit_id %chin% ids]
chosen[,state_order:=match(mast_unit_id,ids)]
chosen[,condition_order:=match(condition,c("GF","SPF"))]
setorder(chosen,state_order,condition_order,canonical_animal_id)
stopifnot(nrow(chosen)==18L,all(chosen[, .N, by=.(mast_unit_id,condition)]$N==3L),
          uniqueN(chosen,by=c("mast_unit_id","canonical_animal_id"))==18L)
subset_bundle <- list(counts=b$counts[,match(chosen$pb_sample_id,colnames(b$counts)),drop=FALSE],samples=chosen)
score_parts <- summaries <- coverage_parts <- expression_parts <- list()
for(id in ids) {
  samples <- copy(chosen[mast_unit_id==id])
  ct <- as.matrix(b$counts[,match(samples$pb_sample_id,colnames(b$counts)),drop=FALSE])
  stopifnot(all(colSums(ct)>0),all(abs(colSums(ct)-samples$raw_library_size)<1))
  y <- DGEList(ct,group=factor(samples$condition,levels=c("GF","SPF")))
  design <- model.matrix(~factor(samples$condition,levels=c("GF","SPF")))
  keep <- filterByExpr(y,design=design)
  y <- y[keep,,keep.lib.sizes=FALSE]
  y <- calcNormFactors(y,method="TMM")
  lcpm <- cpm(y,log=TRUE,prior.count=2)
  present <- intersect(pathgenes,rownames(lcpm))
  x <- lcpm[present,,drop=FALSE]
  gene_sd <- apply(x,1,sd)
  usable <- is.finite(gene_sd)&gene_sd>0
  x <- x[usable,,drop=FALSE]
  z <- sweep(sweep(x,1,rowMeans(x),"-"),1,gene_sd[usable],"/")
  scores <- colMeans(z)
  stopifnot(nrow(z)>=10L,all(is.finite(scores)),abs(mean(scores))<1e-8)
  scores_dt <- cbind(samples,data.table(module_score=as.numeric(scores),
                 full_pathway_gene_count=length(pathgenes),scored_gene_count=nrow(z),
                 TMM_factor=y$samples$norm.factors,filtered_library_size=y$samples$lib.size))
  score_parts[[id]] <- scores_dt
  coverage_parts[[id]] <- data.table(mast_unit_id=id,gene=pathgenes,
                   in_raw_count_matrix=pathgenes %chin% rownames(ct),
                   pass_expression_filter=pathgenes %chin% rownames(lcpm),
                   scored=pathgenes %chin% rownames(z))
  xp <- as.data.table(as.table(x));setnames(xp,c("gene","pb_sample_id","log2_TMM_CPM"))
  zp <- as.data.table(as.table(z));setnames(zp,c("gene","pb_sample_id","gene_z_score"))
  xp <- merge(xp,zp,by=c("gene","pb_sample_id"));xp[,mast_unit_id:=id]
  expression_parts[[id]] <- xp
  gf <- samples$condition=="GF"
  effect <- mean(scores[!gf])-mean(scores[gf])
  alloc <- combn(6,3)
  deltas <- apply(alloc,2,function(j)mean(scores[j])-mean(scores[-j]))
  p <- mean(abs(deltas)>=abs(effect)-1e-12)
  gs <- gsea[mast_unit_id==id]
  summaries[[id]] <- data.table(mast_unit_id=id,analysis_label_v1_2_1=gs$analysis_label_v1_2_1,
      assay_modality=gs$assay_modality,GF_mean=mean(scores[gf]),SPF_mean=mean(scores[!gf]),
      effect_SPF_minus_GF=effect,exact_two_sided_permutation_P=p,permutations=20L,
      GF_n=3L,SPF_n=3L,full_pathway_gene_count=length(pathgenes),scored_gene_count=nrow(z),
      GSEA_NES=gs$NES,GSEA_pooled_FDR=gs$padj_global,
      animal_direction_matches_GSEA=sign(effect)==sign(gs$NES))
}
score <- rbindlist(score_parts,fill=TRUE)
summary <- rbindlist(summaries)
summary[,animal_permutation_BH_FDR_3states:=p.adjust(exact_two_sided_permutation_P,"BH")]
emit(score,"G_animal_sphingolipid_scores.tsv")
emit(summary,"G_animal_sphingolipid_summary.tsv")
emit(rbindlist(coverage_parts),"G_animal_pathway_gene_coverage.tsv")
emit(rbindlist(expression_parts),"G_animal_gene_logCPM_and_z.tsv")
all_inputs <- c(gsea_file,mast_file,genes_file,bundle_file)
emit(data.table(path=all_inputs,md5=unname(tools::md5sum(all_inputs)),bytes=file.info(all_inputs)$size),"G_input_manifest.tsv")
metadata <- list(
  pathway="KEGG mmu00600 Sphingolipid metabolism",fixed_gene_set_size=length(pathgenes),
  focus_units=ids,focus_states=gsea$analysis_label_v1_2_1,
  all_GF_supported_units=allids,all_GF_supported_criterion="NES < 0 and within-unit FDR < 0.05; all 8 states retained, including 2 not passing pooled FDR < 0.05.",
  heatmap_selection="Genes in actual leading edge of >=2/3 PFC states, tested in all three; sort descending leading-edge recurrence, descending mean absolute SPF-minus-GF MAST effect across three states, ascending symbol; first 18 or all when fewer. No directional filter.",
  animal_score="For each state independently, aggregate frozen raw counts by animal; edgeR filterByExpr using group design, recalculate libraries, TMM, log2 CPM with prior.count=2; intersect complete frozen KEGG mmu00600 gene set with expressed variable genes; z-standardize each gene over all 6 animals using sample SD; score each animal as unweighted mean of gene z scores. Scores never use leading-edge selection or fold-change signs.",
  inference="Descriptive same-cohort animal summaries. Exact two-sided 3-versus-3 label permutation P over all 20 assignments, BH across three state summaries, separate from frozen GSEA statistics.",
  modality="All three PFC states use scRNA; independent within-state normalization, not absolute cross-state expression comparisons.",
  reused_method_script="analysis_scripts/metabolomics/rna_integration/oxphos_animal_scores.R",
  package_versions=sapply(c("data.table","edgeR","Matrix"),function(p)as.character(packageVersion(p))))
write_json(metadata,file.path(out,"G_methods_and_provenance.json"),pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,"G_sessionInfo.txt"))
print(summary)
message("COMPLETE: 18 actual animal observations, 3 state summaries")
