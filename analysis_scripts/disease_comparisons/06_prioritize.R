# Combine the prespecified endpoints. Keep all tested directions in the exported tables.
suppressPackageStartupMessages(library(data.table))
source("paths.R")
destination <- output_dir("priority")
mouse <- fread(output("mouse_validation/results/direction_GSEA_all_variants.tsv"))
human <- fread(output("transfer_validation/independent_human_signature_transfer.tsv"))
keys <- c("disease", "human_cell_type", "pathway")
stopifnot(nrow(mouse)==93L, nrow(human)==11L, !anyDuplicated(mouse[, c(keys, "variant"), with=FALSE]))
wide <- dcast(mouse, disease+human_cell_type+pathway ~ variant,
              value.var=c("aligned_NES","pval","direction_FDR_global","status"))
for (variant in unique(mouse$variant)) {
  for (field in c("aligned_NES", "pval", "direction_FDR_global", "status")) {
    setnames(wide, paste(field,variant,sep="_"), paste(variant,field,sep="_"))
  }
}
wide <- merge(wide, unique(mouse[,.(disease,human_cell_type,pathway,assay_modality,n_GF,n_SPF)]), by=keys)
wide[, common_background_direction_agreement := sign(MAST_common_aligned_NES) == sign(PB_common_aligned_NES)]
stopifnot(nrow(wide)==31L)
fwrite(wide, file.path(destination, "mouse_signature31.tsv"), sep="\t", na="NA")
joined <- merge(wide[disease=="AD"], human, by.x=keys, by.y=c("disease","human_cell_type","signature"))
stopifnot(nrow(joined)==11L)
joined[,rank_supported_candidate_program := MAST_common_direction_FDR_global<0.05 &
         PB_common_direction_FDR_global<0.05 & common_background_direction_agreement &
         q_BH11<0.05 & expected_direction]
fwrite(joined, file.path(destination,"ad_priority_registry.tsv"), sep="\t", na="NA")

# Published display: intersect both leading edges before looking up gene-level effect estimates.
mouse_edge <- mouse[disease=="AD" & human_cell_type=="Oligodendrocyte" &
                    pathway=="disease_down" & variant=="PB_common", leadingEdge]
human_edge <- human[human_cell_type=="Oligodendrocyte" & signature=="disease_down",leadingEdge]
stopifnot(length(mouse_edge)==1, length(human_edge)==1)
shared <- intersect(strsplit(mouse_edge,";",fixed=TRUE)[[1]], strsplit(human_edge,";",fixed=TRUE)[[1]])
mouse_ranks <- fread(output("mouse_validation/results/common_aggregate_gene_effects_and_ranks.tsv.gz"))
human_de <- fread(output("transfer_validation/human_donor_pseudobulk_harmonized.tsv"))
genes <- merge(mouse_ranks[disease=="AD" & human_cell_type=="Oligodendrocyte" & human_gene %in% shared],
               human_de[author_class=="ODC",.(human_gene=gene,human_log2FC_AD_minus_Control=logFC,human_PValue=PValue)],by="human_gene")
stopifnot(nrow(genes)==length(shared),!anyDuplicated(genes$human_gene))
genes[,human_rank := sign(human_log2FC_AD_minus_Control)*qnorm(pmax(pmin(human_PValue/2,.499999),1e-300),lower.tail=FALSE)]
setorder(genes,human_gene)
fwrite(genes,file.path(destination,"oligodendrocyte_shared_leading_edge.tsv"),sep="\t",na="NA")

