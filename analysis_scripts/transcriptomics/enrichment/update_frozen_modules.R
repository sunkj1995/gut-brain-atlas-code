#!/usr/bin/env Rscript
Sys.setlocale("LC_CTYPE","English_United States.utf8")
suppressPackageStartupMessages(library(data.table))
setDTthreads(2L)
args <- commandArgs(TRUE)
if(length(args)!=4L)stop("Usage: GSEA_STAGE_DIR BASELINE_184_GSEA REGISTRY157_TSV FROZEN_MODULE_TABLES_DIR")
out <- args[1]
old <- fread(file.path(out,"archived_v16_M239_GSEA.tsv.gz"))
replay <- fread(file.path(out,"original_membership_replay_all_pathway_results.tsv.gz"))
new <- fread(file.path(out,"revised_exclude_Cga84_all_pathway_results.tsv.gz"))
sens <- fread(file.path(out,"fixed_original_sample_exclude_Cga_all_pathway_results.tsv.gz"))
key <- c("database","pathway")
z <- merge(old,replay,by=key,suffixes=c("_archive","_replay"))
errors <- data.table(field=c("NES","pval","padj"),max_absolute_error=vapply(c("NES","pval","padj"),function(k)max(abs(z[[paste0(k,"_archive")]]-z[[paste0(k,"_replay")]]),na.rm=TRUE),numeric(1)))
fwrite(errors,file.path(out,"v16_original_replay_errors.tsv"),sep="\t")
stopifnot(nrow(z)==3575L,all(errors$max_absolute_error<1e-12))
compare <- merge(old[,.(database,pathway,old_NES=NES,old_pval=pval,old_padj=padj,old_leadingEdge=leadingEdge)],
                 new[,.(database,pathway,new_NES=NES,new_pval=pval,new_padj=padj,new_leadingEdge=leadingEdge)],by=key,all=TRUE)
compare <- merge(compare,sens[,.(database,pathway,sensitivity_NES=NES,sensitivity_pval=pval,sensitivity_padj=padj,sensitivity_leadingEdge=leadingEdge)],by=key,all=TRUE)
fwrite(compare,file.path(out,"M239_all_pathway_comparison.tsv.gz"),sep="\t",na="NA")
fwrite(compare[old_padj<.1 | new_padj<.1 | sensitivity_padj<.1],file.path(out,"M239_supported_pathway_union.tsv"),sep="\t",na="NA")

use <- c("mast_unit_id","database","pathway","NES","pval","padj","size","leadingEdge","p_adj_BH_global")
full <- fread(args[2],select=use)
stopifnot(uniqueN(full$mast_unit_id)==184L,!anyDuplicated(full,by=c("mast_unit_id",key)))
old_n <- nrow(full)
old_global_error <- max(abs(p.adjust(full$pval,"BH")-full$p_adj_BH_global),na.rm=TRUE)
stopifnot(old_global_error<1e-12)
new[,p_adj_BH_global:=NA_real_]
full <- rbindlist(list(full[mast_unit_id!="M239"],new[,..use]),use.names=TRUE)
full[,p_adj_BH_global:=p.adjust(pval,"BH")]
fwrite(full[,.(mast_unit_id,database,pathway,pval,p_adj_BH_global)],file.path(out,"GSEA_global184_audit_BH_synced.tsv.gz"),sep="\t",na="NA")
mapping <- fread(args[3])
scope <- full[mast_unit_id %chin% mapping$mast_unit_id]
scope[,`:=`(p_adj_BH_scope157=p.adjust(pval,"BH"),NES_SPF_minus_GF=-NES,
             GSEA_FDR_lt_0_10=!is.na(padj)&padj<.1,
             result_origin=fifelse(mast_unit_id=="M239","REFIT_CORRECTED_V16_RESOURCE","REUSED_UNCHANGED_MEMBERSHIP"))]
scope <- merge(scope,mapping[,.(mast_unit_id,analysis_arm,tissue_or_region,assay_modality,compatible_analysis_display_name)],by="mast_unit_id",sort=FALSE)
fwrite(scope,file.path(out,"MAST_GSEA_scope157_annotation_synced.tsv.gz"),sep="\t",na="NA")

crmroot <- args[4]
members <- fread(file.path(crmroot,"crm_membership_frozen.tsv"))
features <- fread(file.path(crmroot,"feature_registry_548.tsv"))
stopifnot(nrow(members)==157L,nrow(features)==548L,members[mast_unit_id=="M239",CRM]=="CRM08")
members <- merge(members,mapping[,.(mast_unit_id,display_name_annotation_v2=compatible_analysis_display_name)],by="mast_unit_id",sort=FALSE)
fwrite(members,file.path(out,"frozen_CRM_membership_with_annotation_v2_display.tsv"),sep="\t",na="NA")
feature_tests <- merge(CJ(mast_unit_id=members$mast_unit_id,feature=features$feature,unique=TRUE),features[,.(feature,database,pathway)],by="feature")
feature_tests <- merge(feature_tests,scope[,.(mast_unit_id,database,pathway,NES,pval,padj,NES_SPF_minus_GF,leadingEdge)],by=c("mast_unit_id",key),all.x=TRUE)
feature_tests[,`:=`(testable=is.finite(NES)&is.finite(pval)&is.finite(padj),supported=!is.na(padj)&padj<.1)]
feature_tests[,response_value:=fifelse(testable,fifelse(supported,NES_SPF_minus_GF,0),NA_real_)]
feature_tests <- merge(feature_tests,members[,.(mast_unit_id,response_module)],by="mast_unit_id",sort=FALSE)
fwrite(feature_tests[mast_unit_id=="M239"],file.path(out,"M239_frozen548_response_features.tsv"),sep="\t",na="NA")
wide <- dcast(feature_tests,mast_unit_id~feature,value.var="response_value")
fwrite(wide,file.path(out,"frozen_CRM157x548_response_matrix_synced.tsv.gz"),sep="\t",na="NA")
support <- feature_tests[,.(N_members=.N,N_testable=sum(testable),
                            n_SPF_positive=sum(testable&supported&NES_SPF_minus_GF>0,na.rm=TRUE),
                            n_GF_negative=sum(testable&supported&NES_SPF_minus_GF<0,na.rm=TRUE),
                            n_tested_not_supported=sum(testable&!supported),
                            n_missing=sum(!testable)),by=.(response_module,feature,database,pathway)]
fwrite(support,file.path(out,"frozen_CRM_signed_nN_all548_updated.tsv"),sep="\t")
oldfeatures <- fread(file.path(crmroot,"all157_by548_features_with_testability.tsv.gz"))[mast_unit_id=="M239"]
fwrite(oldfeatures,file.path(out,"M239_original_frozen548_features.tsv"),sep="\t",na="NA")
validation <- list(status="PASS",resource_sha256="50672154f9c27272eff070e1250c88da06ea802a1710810027cee79e8f8d632e",
                   original_M239_pathways=nrow(old),revised_M239_pathways=nrow(new),fixed_sample_pathways=nrow(sens),
                   original_replay_max_abs=as.list(setNames(errors$max_absolute_error,errors$field)),
                   original184_pathway_tests=old_n,revised184_pathway_tests=nrow(full),original_globalBH_error=old_global_error,
                   scope157_pathway_tests=nrow(scope),original_primary_FDR="within context/database, q<0.10",
                   global184_and_scope157_FDR="audit only; full original families updated, no selected-only BH",
                   frozen_CRM_membership_unchanged=TRUE,frozen_CRM_count=8L,frozen_feature_count=548L,
                   M239_membership="CRM08",clustering_rerun=FALSE,Fig7_rerun=FALSE,
                   ORA_status="NOT_RUN: actual corrected v16 frozen CRM input is ranked GSEA; historical ORA used the pre-correction library and is not substituted")
jsonlite::write_json(validation,file.path(out,"validation.json"),auto_unbox=TRUE,pretty=TRUE)
print(validation)
