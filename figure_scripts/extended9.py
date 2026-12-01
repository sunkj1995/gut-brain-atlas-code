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

comp=sortrows(read('Support1A_all_mouse_families'));pe=read('Support1B_all_animal_models');pe['_ct']=pe.human_cell_type.map({c:i for i,c in enumerate(ORDER)});pe=pe.sort_values(['disease','_ct']).reset_index(drop=True)
pa=read('Support1C_all_animal_scores');s=sortrows(read('Support2AB_all_matched_score_models'),False)
animals=read('Figure7D_individual_mouse_animals');donor=read('Figure7E_individual_human_donors')
assert len(comp)==31 and len(pe)==17 and len(pa)==102 and len(s)==11
assert (s.status=='NOT_TESTABLE').sum()==1 and s.loc[s.status=='PASS','human_q_BH11'].ge(.05).all()
f=fig();letter(f,'a',2,1.5);letter(f,'b',92,1.5)
acols=['MAST_common_aligned_NES','PB_common_aligned_NES','PB_full_sensitivity_aligned_NES'];qcols=['MAST_common_direction_FDR_global','PB_common_direction_FDR_global','PB_full_sensitivity_direction_FDR_global']
a=ax(f,34,7,39,84);arr=comp[acols].to_numpy();im=matrix(a,arr,-3,3);a.set(ylim=(30.5,-.5),yticks=np.arange(31),yticklabels=[lab(r) for r in comp.itertuples()],xticks=[0,1,2],xticklabels=['MAST\ncommon','PB\ncommon','PB\nfull'])
for i in range(31):
 for j,c in enumerate(qcols):
  if comp.iloc[i][c]<.05:a.scatter(j,i,s=3,c=INK,linewidths=0)
colorbar(f,im,34,101,36,[-3,0,3],'Disease-aligned NES')
b=ax(f,125,7,51,84);forest(b,pe,'difference_SPF_minus_GF','CI95_lower','CI95_upper',[r.disease+' | '+SHORT.get(r.human_cell_type,r.human_cell_type) for r in pe.itertuples()],None,(-1.4,.7),[-1,0,.5],'SPF-GF aligned score difference')
letter(f,'c',2,111)
for k,(dis,ct) in enumerate([('AD','Oligodendrocyte'),('MS','COP'),('PD','OPC')]):
 a=ax(f,19+k*58,113,37,22);d=pa[(pa.disease==dis)&(pa.human_cell_type==ct)];assert len(d)==6
 dots(a,d,'aligned_score','condition',['GF','SPF'],[GF,SPF],dis+' | '+ct)
 if k==0:a.set_ylabel('Disease-aligned score')
letter(f,'d',2,152);letter(f,'e',92,152)
for species,x in [('mouse',40),('human',132)]:
 a=ax(f,x,156,43 if species=='mouse' else 44,44)
 forest(a,s,species+'_effect',species+'_CI95_lower',species+'_CI95_upper',[lab(r,False) for r in s.itertuples()],SPF if species=='mouse' else AD,(-1.1,1.3),[-1,0,1],('Mouse SPF-GF' if species=='mouse' else 'Human AD-control')+' score difference')
letter(f,'f',2,214);letter(f,'g',92,214)
for j,sig in enumerate(['disease_up','disease_down']):
 model=s[(s.human_cell_type=='Oligodendrocyte')&(s.signature==sig)].iloc[0]
 for species,x,d,group,levels,colors in [('mouse',19+j*37,animals,'condition',['GF','SPF'],[GF,SPF]),('human',111+j*37,donor,'Diagnosis',['Control','AD'],[CTRL,AD])]:
  a=ax(f,x,219,27,17);dots(a,d[d.signature==sig],'score',group,levels,colors,'AD-'+('up' if j==0 else 'down')+f' ({int(model.n_genes)} genes)')
  if j==0:a.set_ylabel(('Mouse' if species=='mouse' else 'Human')+' gene z score')
results=[save(f,'ED9_artwork')]
display['ED9']={'ranking_tests':int(arr.size),'ranking_rows':31,'ranking_significant_by_family':{c:int(comp[c].lt(.05).sum()) for c in qcols},'animal_domains':17,'all_domain_animal_values':102,'prespecified_domain_animal_values':18,'matched_direction_slots':11,'matched_testable_directions':10,'matched_NT_directions':1,'no_human_score_q05':True,'oligodendrocyte_mouse_points':len(animals),'oligodendrocyte_human_points':len(donor),'all_oligodendrocyte_CIs_cross_zero':bool(((s[s.human_cell_type=='Oligodendrocyte'][['mouse_CI95_lower','human_CI95_lower']]<0).all().all()) and ((s[s.human_cell_type=='Oligodendrocyte'][['mouse_CI95_upper','human_CI95_upper']]>0).all().all()))}

# Verify the complete seven-panel payload against the frozen corrected inputs.
assert [int(comp[c].lt(.05).sum()) for c in qcols]==[21,12,14]
assert s.loc[s.human_cell_type=='Oligodendrocyte','n_genes'].tolist()==[86,225]
for path,digest in manifest.items():assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==digest
