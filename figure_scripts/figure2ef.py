"""Refine Figure 2e selection and spacing; synchronize the matched F columns."""
from pathlib import Path
import json, hashlib, shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
import pymupdf as fitz

from plot_paths import DATA, OUTPUT
OUT=OUTPUT
SOURCE=DATA/'Figure2'
e=pd.read_csv(SOURCE/'Figure2e_plot_data.tsv',sep='\t')
f=pd.read_csv(SOURCE/'Figure2f_plot_data.tsv',sep='\t')
mapping=pd.read_csv(SOURCE/'Figure4_name_display_index.tsv',sep='\t').set_index('mast_unit_id')
e['display_cell']=[mapping.loc[r.broad_id,'figure_cell_label'] if r.broad_id.startswith('M') else r.broad_class.replace('Oligodendroglial','Oligodendroglia') for r in e.itertuples()]
e['display_label']=e.region_code+' | '+e.display_cell
assert e[e.assay_modality=='snRNA'].broad_id.tolist()==['M289','M288','M286','M290','M377']
assert len(e)==15 and e.ti_percentile_in_arm.notna().all()
assert e[['n_GF','n_SPF']].eq(3).all().all()
assert np.array_equal(e.GF_up_genes+e.SPF_up_genes,e.total_DE_genes)
GF,SPF,INK='#0072B2','#D55E00','#25282B'
plt.rcParams.update({'font.family':'Arial','font.size':5.8,'pdf.fonttype':42,'axes.linewidth':.4,'xtick.major.width':.4,'ytick.major.width':.4,'text.color':INK,'axes.labelcolor':INK,'axes.edgecolor':INK})
ys=np.array([1,2,3,4,5,7,8,9,10,11,13,14,15,16,17],float)
W,H=271,162
fig=plt.figure(figsize=(W/72,H/72))
axs=[fig.add_axes([x/W,.11,w/W,.78]) for x,w in [(4,101),(111,26),(149,59),(228,40)]]
for ax in axs:
    ax.set_ylim(18,-1);ax.set_yticks([])
    for i,y in enumerate(ys):
        if i%2==0:ax.axhspan(y-.47,y+.47,color='#F3F5F6',zorder=0)
    for y in [0,6,12]:ax.axhspan(y-.47,y+.47,color='#E9EDF0',zorder=0)
    for s in ['top','left','right']:ax.spines[s].set_visible(False)
    ax.tick_params(axis='x',length=2,pad=2,labelsize=5.5)
labels,ti,de,hm=axs
labels.set_xlim(0,1);labels.axis('off')
for txt,y in [('Brain non-neuronal | scRNA-seq',0),('Brain neuronal states | snRNA-seq',6),('Peripheral | scRNA-seq',12)]:labels.text(0,y,txt,fontsize=5.7,va='center')
for y,r in zip(ys,e.itertuples()):
    labels.scatter(.025,y,s=6,marker='s',color=r.region_colour,clip_on=False)
    labels.text(.075,y,r.display_label,fontsize=5.8,va='center')
labels.text(0,1.055,'Region | Cell population',transform=labels.transAxes,fontsize=6.2)
ti.hlines(ys,0,e.ti_percentile_in_arm,color='#AAB0B5',linewidth=.65)
ti.scatter(e.ti_percentile_in_arm,ys,s=8,color='#41474B',zorder=2)
ti.set_xlim(-5,110);ti.set_xticks([0,100]);ti.set_title('TI\npercentile',fontsize=6.2,pad=3)
for ax,left,right,title,maximum in [(de,'GF_up_genes','SPF_up_genes','Pseudobulk\nDE genes',500),(hm,'Hallmark_GF_FDR10','Hallmark_SPF_FDR10','Hallmark\npathways',50)]:
    assert e[[left,right]].to_numpy().max()<=maximum
    ax.barh(ys,-e[left],height=.53,color=GF);ax.barh(ys,e[right],height=.53,color=SPF)
    ax.axvline(0,color='#71797F',linewidth=.4);ax.set_xlim(-maximum*1.05,maximum*1.05)
    ax.set_xticks([-maximum,0,maximum],labels=[str(maximum),'0',str(maximum)])
    ax.set_title(title,fontsize=6.2,pad=3)
    ax.text(.02,.98,'GF',color=GF,transform=ax.transAxes,fontsize=5.5,va='top');ax.text(.98,.98,'SPF',color=SPF,transform=ax.transAxes,fontsize=5.5,va='top',ha='right')
for y,r in zip(ys,e.itertuples()):
    for value,direction,color in [(r.GF_up_genes,-1,GF),(r.SPF_up_genes,1,SPF)]:
        de.text(direction*(value+14),y,str(int(value)),ha='left' if direction>0 else 'right',va='center',fontsize=5.6,color=color,zorder=4,clip_on=False)
fig.text(4/W,.010,'3 GF + 3 SPF; DE genes: BH q < 0.05, |log2FC| > 0.5.',fontsize=5.3)
fig.savefig(OUT/'panel_e.pdf',transparent=True);plt.close(fig)

# Preserve the original eight programs, colors, and numeric color scale.
programs=f[['display_order','pathway','display_label']].drop_duplicates().sort_values('display_order')
assert len(programs)==8 and len(f)==120
values=f.pivot(index='pathway',columns='broad_id',values='NES').reindex(index=programs.pathway,columns=e.broad_id).to_numpy()
q=f.pivot(index='pathway',columns='broad_id',values='padj').reindex(index=programs.pathway,columns=e.broad_id).to_numpy()
assert np.isnan(values).sum()==0 and np.nanmax(abs(values))<4
cmap=LinearSegmentedColormap.from_list('GF_SPF',[GF,'#FAFAF7',SPF]);cmap.set_bad('#E4E7EA')
W,H=510.236,145.333
fig=plt.figure(figsize=(W/72,H/72))
def rect(x,y,w,h):return [x/W,1-(y+h)/H,w/W,h/H]
ax=fig.add_axes(rect(118,17,357,72.7))
im=ax.imshow(values,cmap=cmap,vmin=-4,vmax=4,aspect='auto',interpolation='none')
short={'Oligodendroglial':'Oligodendroglia','Epithelial':'Epithelium'}
xlabels=[r.region_code+' | '+short.get(r.display_cell,r.display_cell) for r in e.itertuples()]
ax.set_xticks(range(15),labels=xlabels,rotation=48,ha='right',rotation_mode='anchor',fontsize=5.4)
ax.set_yticks(range(8),labels=[s.replace('TNF-alpha / NF-kB','TNF-NFkB response') for s in programs.display_label],fontsize=6)
ax.tick_params(axis='both',length=0,pad=3)
ax.set_xticks(np.arange(-.5,15,1),minor=True);ax.set_yticks(np.arange(-.5,8,1),minor=True)
ax.grid(which='minor',color='white',linewidth=.5);ax.tick_params(which='minor',length=0)
for s in ax.spines.values():s.set_visible(False)
yy,xx=np.where(q<.1);ax.scatter(xx,yy,s=5,color=INK,linewidths=0)
for y,x in zip(*np.where(~np.isfinite(values))):ax.text(x,y,'×',ha='center',va='center',fontsize=6,color='#6E7479')
for i,c in enumerate(e.region_colour):ax.add_patch(Rectangle((i-.49,-.99),.98,.28,facecolor=c,edgecolor='none',clip_on=False))
for a,b,s in [(0,4,'Brain non-neuronal'),(5,9,'Brain neuronal states'),(10,14,'Peripheral')]:ax.text((a+b)/2,-1.32,s,ha='center',va='bottom',fontsize=6)
for x in [4.5,9.5]:ax.axvline(x,color='white',linewidth=1.8)
cax=fig.add_axes(rect(485,17,6,72.7));cb=fig.colorbar(im,cax=cax,ticks=[-4,0,4]);cb.ax.tick_params(labelsize=5,length=2,pad=2);cb.outline.set_visible(False)
fig.text(482.5/W,1-10/H,'NES',fontsize=6)
fig.text(484.5/W,1-16/H,'SPF',fontsize=5.5,color=SPF)
fig.text(485/W,1-97/H,'GF',fontsize=5.5,color=GF)
fig.text(360/W,1-142/H,'Dot: within-context BH q < 0.10',fontsize=5.5)
fig.savefig(OUT/'panel_f.pdf',transparent=True);plt.close(fig)

