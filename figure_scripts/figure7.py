"""Draw the established Figure 7 layout from identifier-corrected result tables."""
from pathlib import Path
import os, json, hashlib, shutil, ast
from plot_paths import DATA, OUTPUT
ROOT=OUTPUT
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, FancyArrowPatch
import pymupdf
DATA=DATA/'disease'
QA=OUT=OUTPUT
read=lambda n:pd.read_csv(DATA/(n+'.tsv'),sep='\t')
SPF,GF,AD,CTRL,INK='#D55E00','#0072B2','#8C65A8','#818A91','#25282B'
CMAP=LinearSegmentedColormap.from_list('signed',[GF,'#F7F7F5',SPF]);CMAP.set_bad('#DCDCDC')
plt.rcParams.update({'font.family':'Arial','font.size':6.8,'axes.labelsize':6.8,'xtick.labelsize':6.0,'ytick.labelsize':6.0,'axes.linewidth':.55,'axes.edgecolor':'#6F777D','text.color':INK,'axes.labelcolor':INK,'xtick.color':INK,'ytick.color':INK,'pdf.fonttype':42,'ps.fonttype':42,'savefig.dpi':600})
ORDER=['Excitatory neuron','Inhibitory neuron','Astrocyte','Microglia','Vascular composite','Endothelial','Oligodendrocyte','COP','OPC','Ependymal','Pericyte']
SHORT={'Excitatory neuron':'Excitatory','Inhibitory neuron':'Inhibitory','Vascular composite':'Vascular','Oligodendrocyte':'Oligodendrocyte'}
# Reuse only plotting helpers; deliberately do not execute the old script's analysis/data assembly.
def sortrows(df,disease=True):
 d=df.copy();d['_ct']=d.human_cell_type.map({c:i for i,c in enumerate(ORDER)});d['_sg']=d.signature.map({'disease_up':0,'disease_down':1})
 d=d.sort_values((['disease'] if disease else [])+['_ct','_sg']);return d.drop(columns=['_ct','_sg']).reset_index(drop=True)

def lab(r,dis=True):return (r.disease+' | ' if dis else '')+SHORT.get(r.human_cell_type,r.human_cell_type)+(' ↑' if r.signature=='disease_up' else ' ↓')

def clean(ax,grid=None):
 ax.spines[['top','right']].set_visible(False);ax.tick_params(length=2.4,width=.5,pad=2);ax.set_axisbelow(True)
 if grid:ax.grid(axis=grid,color='#E8EAEC',lw=.45)

def qt(q):return '<0.001' if q<.001 else f'{q:.3f}'

def bounds_check(f,name):
 f.canvas.draw();rr=f.canvas.get_renderer();bad=[]
 for t in f.findobj(match=matplotlib.text.Text):
  if not t.get_visible() or not t.get_text().strip():continue
  bb=t.get_window_extent(rr)
  if bb.width and bb.height and (bb.x0 < -2 or bb.y0 < -2 or bb.x1>f.bbox.width+2 or bb.y1>f.bbox.height+2):bad.append(t.get_text())
 (QA/(name+'_text_bounds.json')).write_text(json.dumps(bad,ensure_ascii=False,indent=2),encoding='utf-8')
 if bad:raise RuntimeError((name,bad))

def paired_direction(ax,df):
 for i,r in df.iterrows():
  a=r.MAST_common_aligned_NES;b=r.PB_common_aligned_NES
  ax.plot([a,b],[i,i],color='#BCC2C7',lw=.65,zorder=1)
  for v,q,m in [(a,r.MAST_common_direction_FDR_global,'o'),(b,r.PB_common_direction_FDR_global,'D')]:
   c=CMAP(Normalize(-3,3)(v));ax.scatter(v,i,s=14,marker=m,facecolor=c if q<.05 else 'white',edgecolor=c,linewidth=.7,zorder=2)
 ax.axvline(0,color='#9EA5AA',lw=.6);ax.set(yticks=np.arange(len(df)),yticklabels=[lab(r) for r in df.itertuples()],ylim=(len(df)-.35,-.65),xlim=(-3.2,3.2),xticks=[-3,0,3],xlabel='Disease-aligned NES (SPF − GF)');clean(ax,'x');ax.spines['left'].set_visible(False)
 for y in np.where(df.disease.to_numpy()[1:]!=df.disease.to_numpy()[:-1])[0]:ax.axhline(y+.5,color='#CFD3D6',lw=.6)

def score_ax(ax,df,group_col,levels,colors,signature,model,species):
 z=df[df.signature==signature]
 for i,(v,c) in enumerate(zip(levels,colors)):
  vals=z.loc[z[group_col]==v,'score'].to_numpy();jitter=np.linspace(-.12,.12,len(vals))
  ax.scatter(i+jitter,vals,s=13,facecolor=c,edgecolor='white',linewidth=.25,zorder=3)
  ax.plot([i-.18,i+.18],[np.mean(vals)]*2,color=INK,lw=.9)
 ax.axhline(0,color='#D5DADD',lw=.55);ax.set(xticks=[0,1],xticklabels=[f'{v}\nn={sum(z[group_col]==v)}' for v in levels],xlim=(-.42,1.42));clean(ax,'y')
 ax.text(.5,1.07,'AD '+('up' if signature=='disease_up' else 'down')+f' signature\n{int(model.n_genes)} shared genes',ha='center',va='bottom',transform=ax.transAxes,fontsize=6.6)
 if species=='mouse':delta,lo,hi=model.mouse_effect,model.mouse_CI95_lower,model.mouse_CI95_upper
 else:delta,lo,hi=model.human_effect,model.human_CI95_lower,model.human_CI95_upper
 extra='' if species=='mouse' else f'\nAdjusted q={qt(model.human_q_BH11)}'
 ax.text(.5,-.32,f'Δ={delta:+.2f}\n95% CI [{lo:+.2f}, {hi:+.2f}]'+extra,ha='center',va='top',transform=ax.transAxes,fontsize=5.8)
def letter(f,s,x,y):f.text(x,y,s,fontsize=8,fontweight='bold',va='top')
comp=sortrows(read('Figure7B_mouse_direction_comparison'))
h=sortrows(read('Figure7C_independent_human_transfer'),False)

joint=read('AD_candidate_program_priority_registry')
animals=read('Figure7D_individual_mouse_animals');donor=read('Figure7E_individual_human_donors')
gen=read('Figure7F_shared_leading_edge_genes');mod=read('Support3A_existing_module_GWAS')
co=read('Support2C_all_gene_concordance');co['_ct']=co.human_cell_type.map({c:i for i,c in enumerate(ORDER)});co=co.sort_values('_ct').reset_index(drop=True)
assert (len(mod),len(comp),len(h))==(40,31,11)
assert len(gen)>0


fig=plt.figure(figsize=(180/25.4,240/25.4))
letter(fig,'a',.015,.985)
boxes=[(.06,.913,.255,.066,'Mouse brain atlas','119 region–cell states\n3 GF + 3 SPF per modality'),(.373,.913,.255,.066,'Cross-disease comparisons','GWAS and fixed signatures\nMAST and animal pseudobulk'),(.686,.913,.29,.066,'Independent human PFC','11 AD + 7 control donors\nAD signature transfer')]
for x,y,w,hh,t,sub in boxes:
 fig.patches.append(Rectangle((x,y),w,hh,transform=fig.transFigure,facecolor='#F2F5F7',edgecolor='#8DA4B4',lw=.6));fig.text(x+w/2,y+hh*.70,t,ha='center',fontsize=7.1,fontweight='bold');fig.text(x+w/2,y+hh*.18,sub,ha='center',va='bottom',fontsize=6.5)
for x1,x2 in [(.32,.369),(.634,.682)]:fig.patches.append(FancyArrowPatch((x1,.946),(x2,.946),transform=fig.transFigure,arrowstyle='-|>',mutation_scale=8,color='#8B9398',lw=.7))

letter(fig,'b',.015,.885)
dis_col='disease' if 'disease' in mod else 'pathway';mo_col='response_module' if 'response_module' in mod else 'module'
diseases=['AD','MS','PD','MDD','SCZ'];modules=sorted(mod[mo_col].unique())
ax=fig.add_axes([.125,.677,.335,.19])
for r in mod.itertuples():
 q=r.FDR_global;ax.scatter(diseases.index(getattr(r,dis_col)),modules.index(getattr(r,mo_col)),s=12+min(-np.log10(max(q,1e-8)),5)*10,c=[CMAP(Normalize(-3,3)(r.NES))],edgecolors=INK if q<.05 else 'none',linewidths=.6)
ax.set(xticks=range(5),xticklabels=diseases,yticks=range(8),yticklabels=[str(x).replace('CRM0','CRM') for x in modules],ylim=(7.5,-.5),xlim=(-.6,4.6));ax.spines[:].set_visible(False);ax.tick_params(length=0,pad=3)
fig.text(.08,.643,'GWAS gene sets; outline: q < 0.05 (40 tests)\nPoint area: −log10(q), capped at 5',fontsize=5.9,linespacing=1.5)
bar=fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(-3,3),cmap=CMAP),cax=fig.add_axes([.125,.622,.21,.008]),orientation='horizontal',ticks=[-3,0,3]);bar.set_label('Gene-set NES (SPF − GF)',fontsize=6,labelpad=1);bar.outline.set_linewidth(.4);bar.ax.tick_params(length=2,labelsize=5.8)
bar.solids.set_rasterized(False)
bar.solids.set_edgecolor('face')

letter(fig,'c',.495,.885);axc=fig.add_axes([.742,.303,.223,.55]);paired_direction(axc,comp)
axc.legend(handles=[Line2D([],[],marker='o',ls='',color=INK,label='MAST',markersize=3.8),Line2D([],[],marker='D',ls='',color=INK,label='Pseudobulk',markersize=3.8)],frameon=False,loc='lower center',bbox_to_anchor=(.38,1.015),ncol=2,fontsize=6,handletextpad=.3,columnspacing=.8)
fig.text(.54,.255,'Filled: q < 0.05; open: q ≥ 0.05\nCommon tested genes; 31-test BH family per method',fontsize=5.9,linespacing=1.5)

letter(fig,'d',.015,.568);axd=fig.add_axes([.249,.303,.215,.237])
for i,r in h.iterrows():
 c=CMAP(Normalize(-3,3)(r.aligned_NES));axd.plot([0,r.aligned_NES],[i,i],color='#C5CBD0',lw=.65);axd.scatter(r.aligned_NES,i,marker='^' if r.signature=='disease_up' else 'v',s=22,facecolor=c if r.q_BH11<.05 else 'white',edgecolor=c,lw=.7)
axd.axvline(0,color='#9EA5AA',lw=.6);axd.set(yticks=np.arange(len(h)),yticklabels=[lab(r,False) for r in h.itertuples()],ylim=(len(h)-.35,-.7),xlim=(-3,3),xticks=[-3,0,3],xlabel='Transfer-aligned NES (AD − control)');clean(axd,'x');axd.spines['left'].set_visible(False)
prioritized=set(zip(joint.loc[joint.rank_supported_candidate_program,'human_cell_type'],joint.loc[joint.rank_supported_candidate_program,'signature']))
for tick,r in zip(axd.get_yticklabels(),h.itertuples()):
 if (r.human_cell_type,r.signature) in prioritized:tick.set_fontweight('bold')
fig.text(.08,.244,'Positive: original AD direction reproduced\nFilled: q < 0.05 across 11 signatures\nBold: joint mouse and human ranking support',fontsize=5.9,linespacing=1.5)

letter(fig,'e',.015,.202);axe=fig.add_axes([.17,.123,.798,.055]);arr=gen[['MAST_rank','PB_rank','human_rank']].to_numpy().T
im=axe.pcolormesh(np.arange(len(gen)+1)-.5,np.arange(4)-.5,arr,cmap=CMAP,vmin=-3,vmax=3,shading='flat',edgecolors='face',linewidth=.1,rasterized=False);axe.set(ylim=(2.5,-.5),xlim=(-.5,len(gen)-.5),yticks=[0,1,2],yticklabels=['Mouse MAST','Mouse pseudobulk','Human AD'],xticks=np.arange(len(gen)),xticklabels=gen.symbol);axe.tick_params(axis='both',length=0,pad=3);plt.setp(axe.get_xticklabels(),rotation=90,ha='center',fontsize=6,fontstyle='italic');axe.spines[:].set_visible(False)
fig.text(.17,.187,f'{len(gen)} shared leading-edge genes in the AD oligodendrocyte-down signature',fontsize=6.2)
bar=fig.colorbar(im,cax=fig.add_axes([.17,.042,.22,.008]),orientation='horizontal',ticks=[-3,0,3]);bar.outline.set_linewidth(.4);bar.ax.tick_params(length=2,labelsize=5.7);bar.set_label('Signed P rank (colour clipped at ±3)',fontsize=5.8,labelpad=1)
bar.solids.set_rasterized(False)
bar.solids.set_edgecolor('face')
fig.text(.45,.034,'Mouse: SPF − GF; human: AD − control\nCandidate prioritization from shared leading edges',fontsize=5.9,va='center')
bounds_check(fig,'Figure_07');fig.savefig(OUT/'Figure_07.pdf',metadata={'Title':'Cross-disease and independent-human applications of the atlas'});plt.close(fig)