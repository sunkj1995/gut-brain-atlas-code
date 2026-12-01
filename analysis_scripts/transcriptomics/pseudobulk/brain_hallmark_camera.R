library(data.table)
library(limma)
args_root <- commandArgs(TRUE)
if (length(args_root) != 1L) stop("Supply the prepared analysis project root")
root <- normalizePath(args_root[1], mustWork=TRUE)
setDTthreads(4)
x <- fread(file.path(root,"data/brain_PB_complete_reanalysis.tsv.gz"))
g <- fread(file.path(root,"data/brain_PB_Hallmark_all_tests.tsv"))
m <- fread(file.path(root,"data/Hallmark_50_mouse_gene_membership.tsv"))
pathways <- split(m$gene,m$pathway)
out <- list()
for(unit in sort(unique(x$mast_unit_id))) {
  d <- x[mast_unit_id==unit]
  ranks <- setNames(d$rank_SPF_vs_GF,d$gene)
  eligible <- g[mast_unit_id==unit,pathway]
  for(rho in c(.01,.05)) {
    z <- cameraPR(ranks,index=pathways[eligible],use.ranks=TRUE,
                  inter.gene.cor=rho,sort=FALSE)
    z <- as.data.table(z,keep.rownames="pathway")
    z[, `:=`(mast_unit_id=unit,assumed_intergene_correlation=rho)]
    out[[length(out)+1L]] <- z
  }
}
out <- merge(rbindlist(out),unique(g[,.(mast_unit_id,analysis_arm)]),by="mast_unit_id")
setnames(out,"FDR","camera_q_within_context")
out[, camera_q_arm:=p.adjust(PValue,"BH"),by=.(analysis_arm,assumed_intergene_correlation)]
out[, camera_q_all_brain:=p.adjust(PValue,"BH"),by=assumed_intergene_correlation]
fwrite(out,file.path(root,"data/brain_Hallmark_cameraPR_correlation_sensitivity.tsv"),sep="\t")
g <- merge(g,out[assumed_intergene_correlation==.01,.(mast_unit_id,pathway,
        camera_rho001_q=camera_q_arm,camera_rho001_direction=Direction)],by=c("mast_unit_id","pathway"))
g <- merge(g,out[assumed_intergene_correlation==.05,.(mast_unit_id,pathway,
        camera_rho005_q=camera_q_arm,camera_rho005_direction=Direction)],by=c("mast_unit_id","pathway"))
g[, same_direction_camera:=(NES>0 & camera_rho001_direction=="Up" & camera_rho005_direction=="Up") |
       (NES<0 & camera_rho001_direction=="Down" & camera_rho005_direction=="Down")]
g[, support_across_rank_methods:=q_arm<.1 & camera_rho001_q<.1 & camera_rho005_q<.1 & same_direction_camera]
fwrite(g,file.path(root,"data/brain_Hallmark_with_sensitivity.tsv"),sep="\t")
print(g[,.(n=.N,fgsea=sum(q_arm<.1),camera001=sum(camera_rho001_q<.1),
        camera005=sum(camera_rho005_q<.1),all_same_direction=sum(support_across_rank_methods)),by=analysis_arm])
