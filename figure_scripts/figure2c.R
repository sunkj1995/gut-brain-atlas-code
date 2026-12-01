suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork);library(scales)})
source_dir<-Sys.getenv("FIG2_SOURCE_DIR"); pdfdir<-file.path(Sys.getenv("FIG2_OUTPUT_DIR"),"source_redraw")
dir.create(pdfdir,showWarnings=FALSE,recursive=TRUE);src<-source_dir
u<-fread(file.path(src,"corrected157_CRM_membership.tsv"));gonly<-FALSE
u[!is.na(CRM)&!nzchar(CRM),CRM:=NA_character_]
sizes<-fread(file.path(src,"Fig2F_module_sizes.tsv"))
mods<-sort(unique(u[!is.na(CRM),CRM])); k<-length(mods)
modulecols<-setNames(rep(c("#A997C4","#77AAA0","#D6A657","#84A7C8","#C88379","#94B66E","#B58F86","#8996B6","#699B9A","#D9A080","#A4B290","#B68EB4"),length.out=k),mods)
modulecols<-c(modulecols,`No recurrent signal`="#D9DCDF")
GF<-"#0072B2";SPF<-"#D55E00";INK<-"#202124";PALE<-"#F3F4F5";FONT<-"Arial"
regions<-c("brainstem","cerebellum","hippocampus","hypothalamus","prefrontal_cortex","striatum","cecum","colon","ileum","PBMC","skull_bone_marrow")
region_labels<-c("BS","CB","HIP","HYP","PFC","STR","CE","CO","IL","PBMC","SkBM")
lineages<-c("Oligodendroglial","Astro/Epend","Microglia/Myeloid","Vascular/Stromal","Neuron","Epithelial","Lymphoid/HSPC")
base<-function(sz=7) theme_minimal(base_size=sz,base_family=FONT)+theme(panel.grid=element_blank(),
 axis.text=element_text(colour=INK),axis.title=element_text(colour=INK),
 strip.background=element_rect(fill=PALE,colour=NA),strip.text=element_text(size=6.5),
 legend.title=element_text(size=6.5),legend.text=element_text(size=6),plot.margin=margin(3,3,3,3))
tag<-function(p,letter) p+plot_annotation(title=letter,theme=theme(plot.title=element_text(face="bold",size=12,family=FONT),plot.margin=margin(3,3,3,3)))
category<-rbindlist(list(
 data.table(category_group="Compartment",category=c("brain","gut","blood","skull_bone_marrow"),category_label=c("Brain","Gut","Blood","SkBM")),
 data.table(category_group="Region",category=regions,category_label=region_labels),
 data.table(category_group="Lineage",category=lineages,category_label=c("Oligo","Astro/Ep","Mic/Myeloid","Vasc/Strom","Neuron","Epith","Lymph/HSPC"))))
category[,idx:=seq_len(.N)]
category[,group_colour:=fcase(category_group=="Compartment","#657F99",category_group=="Region","#A78354",default="#806C91")]
active<-u[!is.na(CRM)]
obs<-rbindlist(list(active[,.(members=.N),by=.(CRM,category=compartment)][,category_group:="Compartment"],
 active[,.(members=.N),by=.(CRM,category=tissue_or_region)][,category_group:="Region"],
 active[,.(members=.N),by=.(CRM,category=lineage_group)][,category_group:="Lineage"]))
mem<-merge(CJ(CRM=mods,idx=category$idx,unique=TRUE),category,by="idx")
mem<-merge(mem,obs,by=c("CRM","category_group","category"),all.x=TRUE)
mem[is.na(members),members:=0L]
mem<-merge(mem,sizes,by="CRM")
mem[,member_fraction:=members/module_members]
mem[,CRM_f:=factor(CRM,levels=rev(mods))]
mem[,category_group:=factor(category_group,levels=c("Compartment","Region","Lineage"))]
category_levels<-paste(category$category_group,category$category_label,sep="::")
mem[,category_axis:=factor(paste(category_group,category_label,sep="::"),levels=category_levels)]
stopifnot(nrow(mem)==176L)
ms<-sizes[CRM %chin% mods]
ms[,CRM_f:=factor(CRM,levels=rev(mods))]
pcount<-ggplot(ms,aes(module_members,CRM_f,fill=CRM))+geom_col(width=.62)+
 geom_text(aes(label=module_members),hjust=1.25,size=2.05,family=FONT)+
 scale_fill_manual(values=modulecols,guide="none")+
 scale_x_continuous(limits=c(0,max(ms$module_members)*1.05),expand=c(0,0),breaks=pretty(c(0,max(ms$module_members)),3))+
 scale_y_discrete(labels=function(x)sub("^CRM0","CRM",x))+
 labs(x=NULL,y=NULL,title="Member\ncount")+base(6)+theme(plot.title=element_text(size=6.5),axis.text.y=element_text(size=6),axis.text.x=element_text(size=5.5),panel.grid.major.x=element_line(colour="#E5E7E9",linewidth=.2))
pmem<-ggplot(mem,aes(category_axis,CRM_f))+geom_point(data=mem[member_fraction>0],aes(size=member_fraction,fill=group_colour),shape=21,colour="#54595E",stroke=.15)+
 facet_grid(.~category_group,scales="free_x",space="free_x")+scale_fill_identity()+
 scale_x_discrete(labels=function(x)sub("^[^:]+::","",x),drop=TRUE)+
 scale_size_area(max_size=1.8,limits=c(0,1),breaks=c(.25,.5,.75,1),labels=percent_format(),name="Member share")+
 labs(x=NULL,y=NULL,title="Membership architecture")+base(6)+theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(),axis.text.x=element_text(angle=90,hjust=1,vjust=.5,size=5.5),
 strip.text=element_text(size=5.5),plot.title=element_text(size=6.5),legend.position="bottom",legend.direction="horizontal",legend.key.width=grid::unit(2,"mm"),panel.spacing.x=grid::unit(.7,"mm"),plot.margin=margin(3,1,3,1))
pF<-tag(pcount+pmem+plot_layout(widths=c(.23,.77)),"F")
mm_text<-function(label,x,y,size=5.5,just="centre",rot=0,fontface="plain") grid::grid.text(label,x=x,y=y,default.units="native",just=just,rot=rot,gp=grid::gpar(fontfamily=FONT,fontsize=size,fontface=fontface,col=INK,lineheight=.95))
mm_rect<-function(x,y,w,h,col) grid::grid.rect(x=x,y=y,width=w,height=h,default.units="native",gp=grid::gpar(fill=col,col=NA))
mm_dot<-function(x,y,r,fill) grid::grid.circle(x=x,y=y,r=grid::unit(r,"mm"),default.units="native",gp=grid::gpar(fill=fill,col="#555B60",lwd=.3))
mm_pdf<-function(name,h) {cairo_pdf(file.path(pdfdir,name),width=70/25.4,height=h/25.4,family=FONT);grid::grid.newpage();grid::pushViewport(grid::viewport(xscale=c(0,70),yscale=c(0,h)))}
# Explicit physical layout avoids guide and facet expansion at journal column size.
if(!gonly) {
mm_pdf("Fig2F_membership_corrected.pdf",48)
mm_text("F",.8,45.5,10,just="left",fontface="bold")
mm_text("Count",13.5,41,6.5)
category[,plotx:=24+(idx-1)*1.95+fifelse(idx>4,.55,0)+fifelse(idx>15,.55,0)]
for (grp in c("Compartment","Region","Lineage")) {
 z<-category[category_group==grp];mm_rect(mean(range(z$plotx)),40, max(z$plotx)-min(z$plotx)+1.8,3.7,PALE)
 mm_text(if(grp=="Compartment") "Comp." else grp,mean(range(z$plotx)),40,6)
}
fy<-setNames(seq(36.8,21,length.out=k),mods)
for (i in seq_along(mods)) {
 m<-mods[i];y<-fy[m]
 if(i%%2==0)mm_rect(35,y,69,1.95,"#F7F8F9")
 mm_text(sub("CRM0","CRM",m),.8,y,5.5,just="left")
 n<-ms[CRM==m,module_members];bw<-11*n/40
 mm_rect(8+bw/2,y,bw,1.55,modulecols[m]);mm_text(n,8+bw-.25,y,5.5,just="right")
 z<-mem[CRM==m & member_fraction>0]
 for(j in seq_len(nrow(z)))mm_dot(category$plotx[match(z$idx[j],category$idx)],y,.82*sqrt(z$member_fraction[j]),z$group_colour[j])
}
for(v in c(0,20,40))mm_text(v,8+11*v/40,18.8,5.5)
for(i in seq_len(nrow(category)))mm_text(category$category_label[i],category$plotx[i],19,5.5,just="right",rot=90)
mm_text("Member share",5,2.6,5.5,just="left")
for(i in 1:4){q<-c(.25,.5,.75,1)[i];x<-28+(i-1)*10;mm_dot(x,2.6,.82*sqrt(q),"white");mm_text(paste0(q*100,"%"),x+1.4,2.6,5.5,just="left")}
dev.off()
}
