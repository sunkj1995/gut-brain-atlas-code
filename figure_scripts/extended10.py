"""Reflow frozen disease figures into two vector Extended Data pages; no fitting."""
from pathlib import Path
import os, json, hashlib, ast
from plot_paths import DATA, OUTPUT
ROOT=OUTPUT
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
import pymupdf as fitz
SRC=OLD=DATA/'disease'
OUT=ROOT
QA=ROOT
SPF,GF,AD,CTRL,INK='#D55E00','#0072B2','#8C65A8','#818A91','#25282B'
CMAP=LinearSegmentedColormap.from_list('signed',[GF,'#F7F7F5',SPF]);CMAP.set_bad('#DCDCDC')
ORDER=['Excitatory neuron','Inhibitory neuron','Astrocyte','Microglia','Vascular composite','Endothelial','Oligodendrocyte','COP','OPC','Ependymal','Pericyte']
SHORT={'Excitatory neuron':'Excitatory','Inhibitory neuron':'Inhibitory','Vascular composite':'Vascular','Oligodendrocyte':'Oligodendrocyte'}
# Reuse pure display functions without importing an authoring script's top-level work.
def sortrows(df,disease=True):
 d=df.copy();d['_ct']=d.human_cell_type.map({c:i for i,c in enumerate(ORDER)});d['_sg']=d.signature.map({'disease_up':0,'disease_down':1})
 d=d.sort_values((['disease'] if disease else [])+['_ct','_sg']);return d.drop(columns=['_ct','_sg']).reset_index(drop=True)

def lab(r,dis=True):return (r.disease+' | ' if dis else '')+SHORT.get(r.human_cell_type,r.human_cell_type)+(' ↑' if r.signature=='disease_up' else ' ↓')

def clean(ax,grid=None):
 ax.spines[['top','right']].set_visible(False);ax.tick_params(length=2.4,width=.5,pad=2);ax.set_axisbelow(True)
 if grid:ax.grid(axis=grid,color='#E8EAEC',lw=.45)

def qt(q):return '<0.001' if q<.001 else f'{q:.3f}'
plt.rcParams.update({'font.family':'Arial','font.size':5.7,'axes.labelsize':5.7,'xtick.labelsize':5.5,'ytick.labelsize':5.5,'axes.linewidth':.5,'axes.edgecolor':'#6F777D','text.color':INK,'axes.labelcolor':INK,'xtick.color':INK,'ytick.color':INK,'pdf.fonttype':42,'ps.fonttype':42,'savefig.facecolor':'white'})
manifest={};mapping=[];display={}
def read(name,old=False):
 p=(OLD if old else SRC)/(name+'.tsv');manifest[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest();return pd.read_csv(p,sep='\t')
def fig():return plt.figure(figsize=(180/25.4,247/25.4))
def ax(f,x,y,w,h):return f.add_axes([x/180,1-(y+h)/247,w/180,h/247])
def txt(f,x,y,s,**kw):return f.text(x/180,1-y/247,s,va=kw.pop('va','top'),fontsize=kw.pop('fontsize',5.5),**kw)
def letter(f,s,x,y):txt(f,x,y,s,fontsize=8,fontweight='bold')
def colorbar(f,im,x,y,w,ticks,label):
 c=f.colorbar(im,cax=ax(f,x,y,w,2),orientation='horizontal',ticks=ticks);c.outline.set_linewidth(.4);c.ax.tick_params(length=1.5,pad=1,labelsize=5.5);c.set_label(label,fontsize=5.5,labelpad=1)
 if c.solids is not None:c.solids.set_rasterized(False);c.solids.set_edgecolor('face')
 return c
def matrix(a,arr,lo,hi):
 a.spines[:].set_visible(False);a.tick_params(length=0,pad=1.5)
 return a.pcolormesh(np.arange(arr.shape[1]+1)-.5,np.arange(arr.shape[0]+1)-.5,arr,cmap=CMAP,vmin=lo,vmax=hi,edgecolors='face',linewidth=.1,rasterized=False,shading='flat')
def forest(a,d,effect,lo,hi,labels,color,xlim,xticks,xlabel):
 for i,r in d.iterrows():
  if not np.isfinite(r[effect]):a.text(0,i,'NT (7 genes)',ha='center',va='center',fontsize=5.5,color='#666');continue
  a.errorbar(r[effect],i,xerr=[[r[effect]-r[lo]],[r[hi]-r[effect]]],fmt='o',ms=2.5,color=color if isinstance(color,str) else (SPF if r[effect]>0 else GF),lw=.65,capsize=1.4)
 a.axvline(0,color='#AEB5BA',lw=.5);a.set(yticks=np.arange(len(d)),yticklabels=labels,ylim=(len(d)-.4,-.6),xlim=xlim,xticks=xticks,xlabel=xlabel);clean(a,'x');a.spines['left'].set_visible(False)
def dots(a,d,value,group,levels,colors,label):
 for i,(v,c) in enumerate(zip(levels,colors)):
  z=d.loc[d[group]==v,value].to_numpy();a.scatter(i+np.linspace(-.1,.1,len(z)),z,s=10,c=c,edgecolors='white',lw=.2,zorder=3);a.plot([i-.17,i+.17],[z.mean()]*2,c=INK,lw=.75)
 a.axhline(0,color='#D5DADD',lw=.45);a.set(xticks=[0,1],xticklabels=[f'{v}\nn={sum(d[group]==v)}' for v in levels],xlim=(-.4,1.4),xlabel=label);a.yaxis.set_major_locator(plt.MaxNLocator(3));clean(a,'y');a.xaxis.labelpad=1

def save(f,name):
 f.canvas.draw();ren=f.canvas.get_renderer();bad=[]
 for t in f.findobj(match=matplotlib.text.Text):
  if not t.get_visible() or not t.get_text().strip():continue
  bb=t.get_window_extent(ren)
  if bb.width and bb.height and (bb.x0<-.5 or bb.y0<-.5 or bb.x1>f.bbox.width+.5 or bb.y1>f.bbox.height+.5):bad.append(t.get_text())
 (QA/(name+'_text_bounds.json')).write_text(json.dumps(bad,indent=2,ensure_ascii=False),encoding='utf-8')
 assert not bad,(name,bad)
 p=OUT/(name+'.pdf');f.savefig(p,metadata={'Title':name.replace('_',' '),'Creator':'','Producer':''});plt.close(f)
 with fitz.open(p) as doc:
  page=doc[0];page.get_pixmap(dpi=180).save(QA/(name+'.png'))
  assert len(doc)==1 and abs(page.rect.width*25.4/72-180)<.01 and page.rect.height*25.4/72<=247.01
  fonts=page.get_fonts(full=True);assert all(doc.extract_font(x[0])[3] for x in fonts)
  spans=[s for b in page.get_text('dict')['blocks'] if 'lines' in b for l in b['lines'] for s in l['spans'] if s['text'].strip()]
  assert min(s['size'] for s in spans)>=5.49,(name,min(s['size'] for s in spans))
  assert len(page.get_images(full=True))==0,(name,'raster objects')
  return {'file':str(p),'width_mm':page.rect.width*25.4/72,'height_mm':page.rect.height*25.4/72,'minimum_text_pt':min(s['size'] for s in spans),'all_fonts_embedded':True,'raster_images':0,'text_bounds_pass':True,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}

comp=sortrows(read('Support1A_all_mouse_families'))
results=[]
unit=read('Support3B_existing_state_GWAS_all');meta=read('gwas_frozen_brain_units',True);cand=read('Support3C_display_genes');eff=read('Support3C_existing_recurrent_gene_effects');ms=read('gwas_module_background_sensitivity',True);us=read('gwas_unit_background_sensitivity',True);hs=read('human_stress_sensitivity_comparison',True);pdg=read('human_PD_donor_signatures_in_mouse_rank',True);pdr=read('human_PD_donor_signatures_mouse_test_registry',True);pdc=read('human_PD_donor_rank_sensitivity',True);co=read('Support2C_all_gene_concordance')
assert len(unit)==595 and len(ms)==40 and len(us)==595 and len(hs)==62 and len(pdr)==14 and len(pdg)==1 and len(pdc)==7 and len(co)==6
u=unit.assign(_abs_NES=unit.NES.abs()).sort_values(['FDR_global','_abs_NES','mast_unit_id'],ascending=[True,False,True],kind='stable').groupby('disease',sort=False).head(3).drop(columns='_abs_NES').merge(meta[['mast_unit_id','region_short','analysis_label_v1_2_1']],on='mast_unit_id');u['_dis']=u.disease.map({x:i for i,x in enumerate(['AD','MS','PD','MDD','SCZ'])});u=u.sort_values(['_dis','FDR_global']).reset_index(drop=True)
assert len(u)==15
f=fig();letter(f,'a',2,1.5);letter(f,'b',77,1.5)
a=ax(f,44,7,27,54)
for i,r in u.iterrows():
 c=CMAP(Normalize(-3,3)(r.NES));a.plot([0,r.NES],[i,i],c='#C3C8CC',lw=.5);a.scatter(r.NES,i,s=11,facecolor=c if r.FDR_global<.05 else 'white',edgecolor=c,lw=.6)
labels=[r.disease+' | '+r.region_short+' | '+r.analysis_label_v1_2_1 for r in u.itertuples()]
a.set(yticks=range(15),yticklabels=labels,ylim=(14.5,-.5),xlim=(-2.3,2.3),xticks=[-2,0,2],xlabel='State GWAS NES');clean(a,'x');a.spines['left'].set_visible(False)
registered_pairs=set(comp.disease+' | '+comp.human_cell_type);eff['pair']=eff.disease+' | '+eff.human_cell_type;eff=eff[eff.pair.isin(registered_pairs)]
pairs=eff[['disease','human_cell_type','pair']].drop_duplicates();pairs['_ct']=pairs.human_cell_type.map({x:i for i,x in enumerate(ORDER)});pairs=pairs.sort_values(['disease','_ct']).pair.tolist();genes=cand.gene.tolist();assert len(pairs)==17 and len(genes)==12
arr=eff.pivot(index='gene',columns='pair',values='mouse_effect').reindex(index=genes,columns=pairs).to_numpy();a=ax(f,89,7,88,42);im=matrix(a,arr,-1,1);a.set(ylim=(11.5,-.5),xlim=(-.5,16.5),yticks=range(12),yticklabels=genes,xticks=range(17),xticklabels=[p.replace(' neuron','').replace('Vascular composite','Vascular') for p in pairs]);plt.setp(a.get_xticklabels(),rotation=90,ha='center',fontsize=5.5);plt.setp(a.get_yticklabels(),fontstyle='italic')
for r in eff[eff.gene.isin(genes)&eff.supported_direction_leading_edge.astype(str).str.lower().eq('true')].itertuples():a.scatter(pairs.index(r.pair),genes.index(r.gene),s=4,marker='^' if r.human_effect>0 else 'v',c=INK,lw=0)
colorbar(f,im,89,80,33,[-1,0,1],'Mouse MAST effect (SPF - GF)')

def scatter(a,d,x,y,q):
 assert d[[x,y]].notna().all().all();lo=min(d[x].min(),d[y].min())-.15;hi=max(d[x].max(),d[y].max())+.15
 a.plot([lo,hi],[lo,hi],c='#999999',lw=.45,ls='--');a.scatter(d[x],d[y],c=np.where(d[x]>0,SPF,GF),s=7,alpha=.65,lw=0)
 z=d[d[q]<.05];a.scatter(z[x],z[y],s=15,facecolors='none',edgecolors=INK,lw=.5);a.set(xlim=(lo,hi),ylim=(lo,hi),xticks=[-2,0,2],yticks=[-2,0,2]);clean(a)
 rho=d[[x,y]].corr(method='spearman').iloc[0,1];a.text(.035,.96,f'ρ={rho:.3f}; n={len(d)}',transform=a.transAxes,va='top',fontsize=5.5);return rho
rhos={}
for k,d in enumerate([ms,us]):
 letter(f,chr(99+k),2+k*92,91);a=ax(f,16+k*94,99,64,34);rhos['background_'+str(k)]=scatter(a,d,'NES_primary','NES_all_mouse','FDR_global_primary');n=int(d.FDR_global_primary.lt(.05).sum());ret=int((d.FDR_global_primary.lt(.05)&d.FDR_global_all_mouse.lt(.05)).sum());a.text(.97,.04,f'{ret}/{n} retained',ha='right',transform=a.transAxes,fontsize=5.5);a.set_xlabel('NES, mapped-gene background');a.set_ylabel('NES, all ranked mouse genes')
for k,var in enumerate(['remove_HSP_DNAJ','remove_generic_stress']):
 letter(f,chr(101+k),2+k*92,150);a=ax(f,16+k*94,158,64,34);d=hs[hs.variant==var];assert len(d)==31;rhos[var]=scatter(a,d,'primary_aligned_NES','sensitivity_aligned_NES','primary_q');a.text(.97,.04,f'{int(d.retained_q05.sum())}/{int(d.primary_q.lt(.05).sum())} retained',ha='right',transform=a.transAxes,fontsize=5.5);a.set_xlabel('Primary full-background MAST aligned NES');a.set_ylabel('Aligned NES after '+('HSP/DNAJ' if k==0 else 'broader stress')+' removal')
letter(f,'g',2,212);letter(f,'h',62,212);letter(f,'i',121,212)
a=ax(f,23,220,19,20);cts=pdc.human_cell_type.tolist()
for r in pdr.itertuples():
 if not bool(r.eligible):a.text(['disease_up','disease_down'].index(r.pathway),cts.index(r.human_cell_type),'NT',color='#888',ha='center',va='center',fontsize=5.5)
for r in pdg.itertuples():a.scatter(['disease_up','disease_down'].index(r.pathway),cts.index(r.human_cell_type),s=15,facecolor='white',edgecolor=CMAP(Normalize(-3,3)(r.NES)),lw=.7)
a.set(xlim=(-.5,1.5),ylim=(len(cts)-.5,-.5),yticks=range(len(cts)),yticklabels=cts,xticks=[0,1],xticklabels=['Up','Down']);a.tick_params(length=0,pad=1.5);a.spines[:].set_visible(False)
a=ax(f,83,220,24,20)
for i,r in enumerate(pdc.itertuples()):a.plot([0,r.mouse_donor_rank_rho],[i,i],c='#BCC3C8',lw=.5);a.scatter(r.mouse_donor_rank_rho,i,s=9,c=SPF if r.mouse_donor_rank_rho>0 else GF,lw=0)
a.set(yticks=range(len(cts)),yticklabels=cts,ylim=(len(cts)-.5,-.5),xlim=(-.25,.25),xticks=[-.2,0,.2],xlabel='Mouse-PD rank ρ');a.axvline(0,c='#AAA',lw=.5);clean(a,'x');a.spines['left'].set_visible(False)
co['_ct']=co.human_cell_type.map({c:i for i,c in enumerate(ORDER)});co=co.sort_values('_ct').reset_index(drop=True);a=ax(f,145,220,23,20);a.barh(range(len(co)),co.rank_spearman,color='#A8BDC9',height=.55);a.set(yticks=range(len(co)),yticklabels=[SHORT.get(x,x) for x in co.human_cell_type],ylim=(len(co)-.5,-.5),xlim=(-.11,.11),xticks=[-.1,0,.1],xlabel='Mouse-AD rank ρ');a.axvline(0,c='#AAA',lw=.5);clean(a,'x');a.spines['left'].set_visible(False)
for i,r in co.iterrows():a.text(.118,i,f'{r.n_shared_genes:,}',ha='left',va='center',fontsize=5.5)
results.append(save(f,'Extended_Data_Figure_10'))
display['ED10']={'state_GWAS_all_tests':595,'state_GWAS_displayed':15,'recurrent_gene_matrix_shape':[12,17],'recurrent_gene_matrix_available_values':int(np.isfinite(arr).sum()),'recurrent_gene_matrix_missing_values':int(np.isnan(arr).sum()),'module_background_tests':40,'state_background_tests':595,'stress_tests_per_variant':{x:len(z) for x,z in hs.groupby('variant')},'primary_full_MAST_q05_per_variant':{x:int(z.primary_q.lt(.05).sum()) for x,z in hs.groupby('variant')},'PD_registered_directions':14,'PD_not_testable':int((~pdr.eligible).sum()),'PD_tested_NES':float(pdg.iloc[0].NES),'PD_tested_q':float(pdg.iloc[0].direction_FDR_global),'PD_rank_classes':7,'AD_rank_classes':6,'AD_rank_rho_range':[float(co.rank_spearman.min()),float(co.rank_spearman.max())],'descriptive_scatter_rhos':rhos}
