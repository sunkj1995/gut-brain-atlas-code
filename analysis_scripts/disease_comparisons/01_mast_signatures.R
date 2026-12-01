options(warn=1)
# Reuse v1 published signature preparation and mouse rankings; recalibrate each
# tested direction separately. No mouse/human differential-expression refitting.
suppressPackageStartupMessages({library(data.table); library(fgsea)})
setDTthreads(2L)
if (.Platform$OS.type == "windows") Sys.setlocale("LC_CTYPE", "English_United States.utf8")
source("paths.R")
root <- output_dir('original_mast')
options(warn=1)
mode<-"updated"
base_root<-root
out <- file.path(root, "source_data")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
dir.create(file.path(root,"logs"), recursive=TRUE, showWarnings=FALSE)
warning_log<-file.path(root,"logs/human_warnings.txt")
writeLines(character(),warning_log)
globalCallingHandlers(warning=function(w) cat(conditionMessage(w),"\n",file=warning_log,append=TRUE))
emit <- function(x, stem) fwrite(x, file.path(out,paste0("human_",stem,".tsv")), sep="\t", na="NA")
zscore <- function(effect,p) sign(effect)*qnorm(pmax(pmin(p/2,0.499999),1e-300),lower.tail=FALSE)
asflag <- function(x) x %in% c(TRUE,"TRUE","True",1L,"1")

# Freeze these rules before examining recalculated enrichment/support results.
plan <- data.table(item=c("primary_family","background","direction","inference","gene_candidates",
                         "HSP_DNAJ_mask","generic_stress_mask","sensitivity_family","PD_sensitivity"),
 definition=c("All eligible disease x matched cell class x disease-up/down tests; global BH across actual eligible tests; q<0.05",
 "Finite tested mouse MAST genes detected in >=1 nucleus/cell, excluding frozen technical genes, with unique 1:1 human orthologues",
 "Mouse ranking: SPF-GF; human signature: disease-control. Raw NES for disease-up is aligned NES; disease-down is negated. Positive aligned NES: disease-parallel; negative: disease-inverse",
 "Gene-set enrichment, not donor-label permutation, not causality; no Fisher average-score significance. Human source-minimum q is not a pooled broad-class q; genes with opposite effects among pooled human subtypes are excluded from directional signatures",
 "Direction q<0.05 leading edge; at least 2 diseases and 3 distinct disease-cell pairs; include ALL qualifying genes, without effect-based selection",
 "Case-sensitive human gene symbols matching ^(HSP|DNAJ), frozen over all available 1:1 genes; includes family members regardless of result",
 "HSP/DNAJ plus fixed project-curated immediate-early/stress screen: FOS FOSB FOSL1 FOSL2 JUN JUNB JUND EGR1 EGR2 EGR3 EGR4 ATF3 DUSP1 IER2 IER3 NR4A1 NR4A2 NR4A3 BTG2 GADD45B ZFP36. This is NOT a verbatim published dissociation signature",
 "Each mask separately BH across its own all eligible directions; exploratory, does not establish absence of dissociation or all stress effects",
 "Existing donor edgeR whole rankings; 6 control/5 PD; broad Neuron pools subtypes; same donors as publication, technical sensitivity not independent replication"))
emit(plan,"analysis_plan")
input_paths <- c(mouse_MAST=input('MAST_brain119.tsv.gz'),
 human_published=ref('published_human_disease_celltype_DE.tsv.gz'),
 orthologues=ref('mouse_human_homologs.txt'),
 PD_donor=input('PD_pseudobulk_edgeR_differential_expression.tsv.gz'))
stopifnot(all(file.exists(input_paths)))
emit(data.table(input=names(input_paths),path=unname(input_paths),bytes=file.info(input_paths)$size,
                md5=unname(tools::md5sum(input_paths))),"input_registry")
message("Reading finite detected, modality-locked mouse rankings")
cols <- c("mast_unit_id","compartment","tissue_or_region","assay_modality","celltype_major_v1_2_1",
 "analysis_label_v1_2_1","gene","p_value","mast_effect_log2_GF_vs_SPF","primary_microbiota_DE",
 "p_adj_BH_within_unit","n_detected_total","technical_gene_flag")
mast <- fread(input_paths[["mouse_MAST"]], select=cols)
mast <- mast[compartment=="brain" & ((celltype_major_v1_2_1=="Neuron" & assay_modality=="snRNA") |
 (celltype_major_v1_2_1!="Neuron" & assay_modality=="scRNA"))]
meta <- unique(mast[,.(mast_unit_id,tissue_or_region,assay_modality,celltype_major_v1_2_1,analysis_label_v1_2_1)])
stopifnot(uniqueN(meta$mast_unit_id)==119L)
mast <- mast[!asflag(technical_gene_flag) & is.finite(p_value) &
 is.finite(mast_effect_log2_GF_vs_SPF) & n_detected_total>0]
mast[, effect_SPF_minus_GF := -mast_effect_log2_GF_vs_SPF]
mast[, rank_stat := zscore(effect_SPF_minus_GF,p_value)]
orth <- fread(input_paths[["orthologues"]])[,.(gene=MOUSE_GENE_SYM,human_gene=toupper(HUMAN_GENE_SYM))]
stopifnot(!anyDuplicated(orth$gene),!anyDuplicated(orth$human_gene))
mast <- merge(mast,orth,by="gene",all=FALSE)
human0 <- fread(input_paths[["human_published"]])
human0[,gene:=toupper(gene)]
human0 <- human0[is.finite(effect_disease_minus_control)&is.finite(q_value)]
# Retain prior broad-class reconstruction and expose pooling/discordance.
human <- human0[,.(human_effect=median(effect_disease_minus_control),human_q=min(q_value),
 human_source_subtypes=uniqueN(source_cell_type),
 human_pooled_direction_mixed=any(effect_disease_minus_control>0)&any(effect_disease_minus_control<0)),
 by=.(disease,human_cell_type,gene)]
human[,signature_before_mixed_exclusion:=human_q<fifelse(disease=="AD",0.1,0.05)&
 abs(human_effect)>=fifelse(disease=="MS",0,0.1)]
human[,human_primary_signature:=signature_before_mixed_exclusion&!human_pooled_direction_mixed]
human[,human_q_definition:="minimum author-reported subtype q; not pooled broad-class inferential q"]
emit(human[human_pooled_direction_mixed==TRUE],"pooled_direction_mixed_exclusions")
emit(human[,.(reported_gene_n=.N,mixed_gene_n=sum(human_pooled_direction_mixed),
 signature_before=sum(signature_before_mixed_exclusion),signature_after=sum(human_primary_signature),
 signature_mixed_removed=sum(signature_before_mixed_exclusion&human_pooled_direction_mixed)),
 by=.(disease,human_cell_type,median_effect_direction=fifelse(human_effect>0,"disease_up","disease_down"))],"pooled_direction_exclusion_counts")
emit(human,"published_gene_effects")
emit(data.table(disease=c("AD","MS","PD"),accession=c("GSE157827","GSE118257","GSE157783"),
 tissue=c("prefrontal cortex","white matter","midbrain"),disease_donors=c(12L,4L,5L),control_donors=c(9L,5L,6L),
 disease_sample_units=c(12L,15L,5L),control_sample_units=c(9L,5L,6L),
 input_kind=c("Published Supplementary Data 3","Published Supplementary Table 6","Published Supplementary Table 8"),
 effect=c("AD-NC log2FC","negative of published Ctrl-MS avg_logFC","author conditionIPD estimate"),
 signature_q_cut=c(.1,.05,.05),signature_abs_effect_cut=c(.1,0,.1),
 source_url=c("https://doi.org/10.1073/pnas.2008762117","https://doi.org/10.1038/s41586-019-0903-2","https://academic.oup.com/brain/article/145/3/964/6469020"),
 limitation=c("GEO notes original Endo includes other vascular cells; mouse vascular matching excludes fibroblasts",
 "4 MS donors, 15 lesion/NAWM samples, NOT 15 independent cases; published Oligo subtypes pooled; OPC signature too small",
 "Donor sensitivity uses same human dataset; broad Neuron loses subtype resolution")),"dataset_metadata")

matches <- rbindlist(list(
 data.table(disease="AD",human_cell_type=c("Astrocyte","Vascular composite","Excitatory neuron","Inhibitory neuron","Microglia","Oligodendrocyte"),scope="PFC matched"),
 data.table(disease="MS",human_cell_type=c("COP","OPC","Oligodendrocyte"),scope="brain-wide lineage vs human white matter"),
 data.table(disease="PD",human_cell_type=c("Astrocyte","Endothelial","Ependymal","Excitatory neuron","Inhibitory neuron","Microglia","OPC","Oligodendrocyte","Pericyte"),scope="brain-wide lineage vs human midbrain")))
biological_mapping<-fread(ref('neuronal_matching_by_stable_ID.tsv'))
original_family<-fread(ref('directional_testing_family.tsv'))[eligible==TRUE]
select_units <- function(dis,ct) {
 x<-copy(meta); if(dis=="AD") x<-x[tissue_or_region=="prefrontal_cortex"]
 if(ct=="Vascular composite") return(x[celltype_major_v1_2_1=="Endothelial"|analysis_label_v1_2_1%chin%c("Pericyte","SMC"),mast_unit_id])
 if(ct%chin%c("OPC","COP","Pericyte")) return(x[analysis_label_v1_2_1==ct,mast_unit_id])
 if(ct=="Oligodendrocyte") return(x[analysis_label_v1_2_1%chin%c("MFOL","MOL"),mast_unit_id])
 if(ct=="Ependymal") return(x[celltype_major_v1_2_1=="Ependymal",mast_unit_id])
 if(mode=="updated" & ct %chin% c("Excitatory neuron","Inhibitory neuron")) return(x[mast_unit_id %chin% biological_mapping[matched_neuronal_class==ct,mast_unit_id],mast_unit_id])
 if(ct=="Excitatory neuron") return(x[celltype_major_v1_2_1=="Neuron"&grepl("Glut|excitatory",analysis_label_v1_2_1,ignore.case=TRUE),mast_unit_id])
 if(ct=="Inhibitory neuron") return(x[celltype_major_v1_2_1=="Neuron"&grepl("Gaba|GABA|Gly|inhibitory|Inh",analysis_label_v1_2_1,ignore.case=TRUE),mast_unit_id])
 x[celltype_major_v1_2_1==ct,mast_unit_id]
}
make_ranks <- function(ids) mast[mast_unit_id%chin%ids,.(mouse_effect=median(effect_SPF_minus_GF),
 rank_stat=median(rank_stat),mouse_primary_any=any(asflag(primary_microbiota_DE)),
 mouse_primary_units=sum(asflag(primary_microbiota_DE)),mouse_tested_units=uniqueN(mast_unit_id),
 mouse_min_within_unit_q=min(p_adj_BH_within_unit,na.rm=TRUE)),by=.(human_gene)]
ranks_list <- lapply(seq_len(nrow(matches)),function(i) make_ranks(select_units(matches$disease[i],matches$human_cell_type[i])))
names(ranks_list)<-paste(matches$disease,matches$human_cell_type,sep="|")
rank_export<-rbindlist(lapply(seq_len(nrow(matches)),function(i) {
 x<-copy(ranks_list[[i]]);x[,`:=`(disease=matches$disease[i],human_cell_type=matches$human_cell_type[i])];x
}))
fwrite(rank_export,file.path(out,"human_mouse_context_gene_ranks.tsv.gz"),sep="\t",compress="gzip")
mapping<-rbindlist(lapply(seq_len(nrow(matches)),function(i) {
 ids<-select_units(matches$disease[i],matches$human_cell_type[i]);x<-meta[mast_unit_id%chin%ids];
 x[,`:=`(disease=matches$disease[i],human_cell_type=matches$human_cell_type[i],scope=matches$scope[i])];x
}))
emit(mapping,"cell_matching")
family_mask<-sort(orth[grepl("^(HSP|DNAJ)",human_gene),human_gene])
ieg<-c("FOS","FOSB","FOSL1","FOSL2","JUN","JUNB","JUND","EGR1","EGR2","EGR3","EGR4","ATF3","DUSP1","IER2","IER3","NR4A1","NR4A2","NR4A3","BTG2","GADD45B","ZFP36")
masks<-list(primary=character(),remove_HSP_DNAJ=family_mask,remove_generic_stress=sort(unique(c(family_mask,ieg))))
emit(rbindlist(list(data.table(gene=family_mask,mask="HSP_DNAJ",source="Project-frozen HGNC symbol prefix ^(HSP|DNAJ); all 1:1 genes"),
 data.table(gene=ieg,mask="additional_generic_stress",source="Project-curated immediate-early/stress screen, not verbatim published signature; rationale: van den Brink et al 2017 doi:10.1038/nmeth.4437"))),"stress_mask_registry")

registry<-list();results<-list();ri<-0L;fi<-0L
for(variant in names(masks)) for(i in seq_len(nrow(matches))) {
 dis<-matches$disease[i];ct<-matches$human_cell_type[i];x0<-ranks_list[[i]]
 removed_genes<-masks[[variant]]
 keep_mask<-!(x0[["human_gene"]]%chin%removed_genes)
 x<-x0[keep_mask];setorderv(x,c("rank_stat","human_gene"),c(-1L,1L))
 stopifnot(nrow(x0)-nrow(x)==sum(x0[["human_gene"]]%chin%removed_genes))
 stats<-setNames(x$rank_stat,x$human_gene)
 ext<-human[disease==dis&human_cell_type==ct&human_primary_signature==TRUE]
 paths<-list(disease_up=ext[human_effect>0,gene],disease_down=ext[human_effect<0,gene])
 reg<-data.table(variant=variant,disease=dis,human_cell_type=ct,scope=matches$scope[i],
 signature=names(paths),signature_input_n=lengths(paths),overlap_n=vapply(paths,function(y)sum(y%chin%names(stats)),integer(1L)),
 universe_n=length(stats),removed_from_universe=nrow(x0)-nrow(x),internal_units=length(select_units(dis,ct)))
 reg[,currently_testable:=overlap_n>=10L&overlap_n<=5000L&universe_n>overlap_n]
 reg[,original_family_member:=paste(variant,disease,human_cell_type,signature,sep="|") %chin% original_family[,paste(variant,disease,human_cell_type,signature,sep="|")]]
 reg[,eligible:=currently_testable & original_family_member]
 ri<-ri+1L;registry[[ri]]<-reg
 if(!any(reg$eligible))next
 set.seed(9242026L+i+100L*match(variant,names(masks)))
 fg<-fgseaMultilevel(pathways=paths[reg$eligible],stats=stats,minSize=10L,maxSize=5000L,
 scoreType="std",eps=1e-8,nproc=1L,nPermSimple=2000L)
 fg[,`:=`(variant=variant,disease=dis,human_cell_type=ct,scope=matches$scope[i],universe_n=length(stats),
 internal_units=length(select_units(dis,ct)),aligned_NES=fifelse(pathway=="disease_up",NES,-NES))]
 fg[,leadingEdge:=vapply(leadingEdge,paste,collapse=";",FUN.VALUE=character(1L))]
 fi<-fi+1L;results[[fi]]<-fg
 message(variant," ",dis," ",ct,": ",nrow(fg)," directions; mask ",length(removed_genes)," / removed ",nrow(x0)-nrow(x))
}
tests<-rbindlist(registry);res<-rbindlist(results,fill=TRUE)
stopifnot(all(is.finite(res$pval)),!anyDuplicated(res[,.(variant,disease,human_cell_type,pathway)]))
planned<-original_family[,.(variant,disease,human_cell_type,pathway=signature)]
res<-merge(planned,res,by=c("variant","disease","human_cell_type","pathway"),all.x=TRUE)
res[,direction_FDR_global:=p.adjust(pval,method="BH",n=.N),by=variant]
res[,direction_interpretation:=fifelse(aligned_NES>0,"disease-parallel SPF-GF","disease-inverse SPF-GF")]
res[,BH_family_n:=.N,by=variant]
res[,padj:=NULL]
emit(tests,"direction_test_registry");emit(res,"direction_GSEA_all_variants")
emit(res[variant=="primary"],"direction_GSEA_primary")
emit(res[,.(tested=sum(is.finite(pval)),q05=sum(direction_FDR_global<.05,na.rm=TRUE),parallel_q05=sum(direction_FDR_global<.05&aligned_NES>0,na.rm=TRUE),
 inverse_q05=sum(direction_FDR_global<.05&aligned_NES<0,na.rm=TRUE)),by=variant],"direction_summary")
sens<-merge(res[variant=="primary",.(disease,human_cell_type,pathway,primary_NES=NES,primary_aligned_NES=aligned_NES,primary_q=direction_FDR_global)],
 res[variant!="primary",.(variant,disease,human_cell_type,pathway,sensitivity_NES=NES,sensitivity_aligned_NES=aligned_NES,sensitivity_q=direction_FDR_global)],
 by=c("disease","human_cell_type","pathway"),all.x=TRUE,allow.cartesian=TRUE)
sens[,`:=`(same_direction=sign(primary_aligned_NES)==sign(sensitivity_aligned_NES),
 retained_q05=primary_q<.05&sensitivity_q<.05)]
emit(sens,"stress_sensitivity_comparison")

lead<-res[variant=="primary"&direction_FDR_global<.05,.(gene=unlist(strsplit(leadingEdge,";",fixed=TRUE))),
 by=.(disease,human_cell_type,pathway,NES,aligned_NES,direction_FDR_global)]
lead<-lead[nzchar(gene)]
lead<-merge(lead,human,by=c("disease","human_cell_type","gene"),all.x=TRUE)
lead<-merge(lead,rank_export,by.x=c("disease","human_cell_type","gene"),by.y=c("disease","human_cell_type","human_gene"),all.x=TRUE)
lead[,gene_effect_relation:=fifelse(sign(mouse_effect)==sign(human_effect),"parallel","inverse")]
lead[,human_DE_q05:=human_q<.05]
emit(lead,"significant_direction_leading_edges")
gene_support<-lead[,.(supporting_diseases=uniqueN(disease),supporting_pairs=uniqueN(paste(disease,human_cell_type,sep="|")),
 supporting_directions=.N,mouse_primary_supported_pairs=uniqueN(paste(disease[mouse_primary_any],human_cell_type[mouse_primary_any],sep="|")),
 median_mouse_effect=median(mouse_effect),median_human_effect=median(human_effect),
 concordance_median=median(mouse_effect*sign(human_effect)),
 supporting_disease_names=paste(sort(unique(disease)),collapse=";")),by=gene]
gene_support[,candidate:=supporting_diseases>=2L&supporting_pairs>=3L]
setorderv(gene_support,c("supporting_diseases","supporting_pairs","gene"),c(-1L,-1L,1L))
emit(gene_support,"gene_support_all");emit(gene_support[candidate==TRUE],"gene_candidates")
candidates<-gene_support[candidate==TRUE,gene]
cm<-merge(rank_export[human_gene%chin%candidates],human,by.x=c("disease","human_cell_type","human_gene"),by.y=c("disease","human_cell_type","gene"),all.x=TRUE)
setnames(cm,"human_gene","gene")
supported_pairs<-unique(lead[,.(disease,human_cell_type,gene)])[,supported_direction_leading_edge:=TRUE]
cm<-merge(cm,supported_pairs,by=c("disease","human_cell_type","gene"),all.x=TRUE)
cm[is.na(supported_direction_leading_edge),supported_direction_leading_edge:=FALSE]
cm[,human_DE_q05:=!is.na(human_q)&human_q<.05]
emit(cm,"candidate_gene_effect_matrix")

# PD donor-level sensitivity: reuse existing edgeR ranks, no new DE fitting.
pd<-fread(input_paths[["PD_donor"]]);pd[,gene:=toupper(gene)]
pd<-pd[is.finite(PValue)&is.finite(effect_disease_minus_control)]
pd[,donor_rank:=zscore(effect_disease_minus_control,PValue)]
pd_results<-list();pd_compare<-list();pd_regs<-list();pdi<-0L
donor_mouse_results<-list();donor_mouse_registry<-list()
for(ct in sort(unique(pd$human_cell_type))) {
 y<-pd[human_cell_type==ct&gene%chin%orth$human_gene]
 ids<-if(ct=="Neuron") meta[celltype_major_v1_2_1=="Neuron",mast_unit_id] else select_units("PD",ct)
 x<-make_ranks(ids);matched<-merge(x,y,by.x="human_gene",by.y="gene")
 ext<-human[disease=="PD"&human_cell_type==ct]
 if(ct=="Neuron") {
 ext<-human[disease=="PD"&human_cell_type%chin%c("Excitatory neuron","Inhibitory neuron","Dopaminergic neuron"),
 .(pooled_effect=median(human_effect),pooled_min_q=min(human_q),human_primary_signature=any(human_primary_signature),
 human_pooled_direction_mixed=any(human_pooled_direction_mixed)|
 (any(human_effect>0)&any(human_effect<0))),by=gene]
 setnames(ext,c("pooled_effect","pooled_min_q"),c("human_effect","human_q"))
 ext[human_pooled_direction_mixed==TRUE,human_primary_signature:=FALSE]
 }
 joined<-merge(matched,ext,by.x="human_gene",by.y="gene")
 joined<-joined[human_pooled_direction_mixed==FALSE]
 pdi<-pdi+1L
 donor_paths<-list(disease_up=y[FDR<.05&effect_disease_minus_control>0,gene],
                  disease_down=y[FDR<.05&effect_disease_minus_control<0,gene])
 setorder(matched,-rank_stat,human_gene)
 mouse_stats<-setNames(matched$rank_stat,matched$human_gene)
 dr<-data.table(human_cell_type=ct,pathway=names(donor_paths),
 signature_n=lengths(donor_paths),overlap_n=vapply(donor_paths,function(g)sum(g%chin%names(mouse_stats)),integer(1)),
 universe_n=length(mouse_stats))
 dr[,eligible:=overlap_n>=10L&overlap_n<=5000L]
 donor_mouse_registry[[pdi]]<-dr
 if(any(dr$eligible)) {
 set.seed(926000L+pdi)
 dg<-fgseaMultilevel(donor_paths[dr$eligible],mouse_stats,minSize=10L,maxSize=5000L,eps=1e-8,nproc=1L,nPermSimple=2000L)
 dg[,`:=`(human_cell_type=ct,aligned_NES=fifelse(pathway=="disease_up",NES,-NES),
 universe_n=length(mouse_stats),n_control=6L,n_PD=5L)]
 dg[,leadingEdge:=vapply(leadingEdge,paste,collapse=";",FUN.VALUE=character(1))]
 donor_mouse_results[[pdi]]<-dg
 }
 pd_compare[[pdi]]<-data.table(human_cell_type=ct,n_control=unique(y$n_control)[1],n_PD=unique(y$n_disease)[1],
 donor_tested_genes=nrow(y),matched_mouse_donor_genes=nrow(matched),
 mouse_donor_rank_rho=cor(matched$rank_stat,matched$donor_rank,method="spearman"),
 mouse_donor_effect_rho=cor(matched$mouse_effect,matched$effect_disease_minus_control,method="spearman"),
 author_available_matched_genes=nrow(joined),author_donor_effect_rho=cor(joined$human_effect,joined$effect_disease_minus_control,method="spearman"),
 author_donor_same_effect_fraction=mean(sign(joined$human_effect)==sign(joined$effect_disease_minus_control)),
 donor_FDR05=sum(y$FDR<.05),anatomical_scope="mouse brain-wide lineage vs human midbrain",
 limitation=if(ct=="Neuron")"All PD neuronal subtypes pooled; not excitatory/inhibitory subtype validation" else "Same PD donors as author analysis; sensitivity, not independent replication")
 paths<-list(disease_up=ext[human_primary_signature==TRUE&human_effect>0,gene],disease_down=ext[human_primary_signature==TRUE&human_effect<0,gene])
 setorder(y,-donor_rank,gene);stats<-setNames(y$donor_rank,y$gene)
 reg<-data.table(human_cell_type=ct,pathway=names(paths),signature_n=lengths(paths),overlap_n=vapply(paths,function(g)sum(g%chin%names(stats)),integer(1)))
 reg[,eligible:=overlap_n>=10L&overlap_n<=5000L]
 pd_regs[[pdi]]<-reg
 if(any(reg$eligible)) {
 set.seed(925000L+pdi)
 fg<-fgseaMultilevel(paths[reg$eligible],stats,minSize=10L,maxSize=5000L,eps=1e-8,nproc=1L,nPermSimple=2000L)
 fg[,`:=`(human_cell_type=ct,aligned_NES=fifelse(pathway=="disease_up",NES,-NES),
 n_control=6L,n_PD=5L)]
 fg[,leadingEdge:=vapply(leadingEdge,paste,collapse=";",FUN.VALUE=character(1))]
 pd_results[[pdi]]<-fg
 }
}
pdres<-rbindlist(pd_results,fill=TRUE);pdres[,direction_FDR_global:=p.adjust(pval,"BH")];pdres[,padj:=NULL]
emit(rbindlist(pd_compare),"PD_donor_rank_sensitivity");emit(pdres,"PD_author_signatures_in_donor_rank")
emit(rbindlist(pd_regs),"PD_donor_sensitivity_test_registry")
emit(rbindlist(donor_mouse_registry),"PD_donor_signatures_mouse_test_registry")
dm<-rbindlist(donor_mouse_results,fill=TRUE)
if(nrow(dm)) {dm[,direction_FDR_global:=p.adjust(pval,"BH")];dm[,padj:=NULL]}
emit(dm,"PD_donor_signatures_in_mouse_rank")
# Small invariant check: aligned direction and candidate rules must match exports.
stopifnot(all(abs(res$aligned_NES-ifelse(res$pathway=="disease_up",res$NES,-res$NES))<1e-10),
 all(gene_support[candidate==TRUE,supporting_diseases]>=2L),all(gene_support[candidate==TRUE,supporting_pairs]>=3L),
 all(lead$direction_FDR_global<.05),sum(tests[variant=="primary",eligible])==sum(is.finite(res[variant=="primary",pval])))
stopifnot(!any(lead$human_pooled_direction_mixed),!any(human[human_primary_signature==TRUE,human_pooled_direction_mixed]))
emit(data.table(check=c("script_finished","119_modality_locked_units","unique_1to1_orthologues",
 "all_primary_directions_in_single_BH_family","candidate_selection_fixed_2_diseases_3_pairs",
 "significant_direction_only_leading_edges","mixed_human_direction_genes_excluded",
 "stress_filter_explicit_no_NSE","no_Fisher_score_significance","PD_same_dataset_not_independent_validation"),
 passed=TRUE,detail=c(format(Sys.time(),"%Y-%m-%d %H:%M:%S %Z"),"119",as.character(nrow(orth)),
 as.character(nrow(res[variant=="primary"])),as.character(length(candidates)),
 as.character(nrow(lead)),as.character(sum(human$signature_before_mixed_exclusion&human$human_pooled_direction_mixed)),
 paste(names(masks),lengths(masks),collapse=";"),"Per-signature fgsea gene-set tests; not directional one-sided tests",
 "Author signatures projected into donor ranks reuse the same patient dataset; all PD subtype caveats preserved")),"validation")
writeLines(capture.output(sessionInfo()),file.path(root,"logs/human_session_info.txt"))
message("DONE: ",nrow(res[variant=="primary"])," primary directions; ",length(candidates)," fixed-rule candidate genes")
