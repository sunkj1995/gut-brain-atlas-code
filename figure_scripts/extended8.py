"""Compact S11-S14 from frozen result tables; no model fitting or threshold changes."""
from pathlib import Path
import os, json, hashlib
from plot_paths import DATA, OUTPUT
ROOT=OUTPUT
SRC=DATA
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.colors import LinearSegmentedColormap, Normalize
import pymupdf as fitz

for p in ['artwork','data','qa']: (ROOT/p).mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'Arial','font.size':6,'axes.labelsize':6,
    'xtick.labelsize':5.7,'ytick.labelsize':5.7,'axes.linewidth':.45,
    'xtick.major.width':.45,'ytick.major.width':.45,'xtick.major.size':2,
    'ytick.major.size':2,'pdf.fonttype':42,'savefig.facecolor':'white'})
GF,SPF='#0072B2','#D55E00'
W=180/25.4*72
CMAP=LinearSegmentedColormap.from_list('GF_SPF',[GF,'#f7f7f7',SPF])
TISSUES=['feces','plasma','prefrontal_cortex','hippocampus','striatum','hypothalamus','brainstem','cerebellum']
SHORT=['Feces','Plasma','PFC','HIP','STR','HYP','BS','CB']
exports=[]; checks={}; mapping=[]

def read(rel): return pd.read_csv(SRC/rel,sep='\t')
def export(rel,name,expected=None):
    frame=read(rel)
    if expected is not None: assert len(frame)==expected,(rel,len(frame),expected)
    dest=ROOT/'data'/name
    frame.to_csv(dest,index=False)
    archive='Supplementary_Data_4_Metabolomics.zip' if rel.startswith('Figure6/') else ('Supplementary_Data_2_Disease_integration.zip' if rel.startswith('Figure7/') else 'Supplementary_Data_3_Transcriptomics.zip')
    exports.append({'output':str(dest),'rows':len(frame),'columns':len(frame.columns),'source':str(SRC/rel),'source_archive':archive,'source_member':rel,'source_sha256':hashlib.sha256((SRC/rel).read_bytes()).hexdigest()})
    return frame
def fig(height):return plt.figure(figsize=(W/72,height/72))
def ax(f,x,y,w,h):
    height=f.get_figheight()*72
    return f.add_axes([x/W,1-(y+h)/height,w/W,h/height])
def text(f,x,y,s,**kw):
    return f.text(x/W,1-y/(f.get_figheight()*72),s,va=kw.pop('va','top'),**kw)
def letter(f,x,y,s):text(f,x,y,s,fontsize=8,fontweight='bold')
def clean(a):
    a.spines[['top','right']].set_visible(False);a.tick_params(pad=2)
def fmt(q):return f'{q:.1e}' if q<.001 else f'{q:.3f}'
def save(f,n):
    path=ROOT/({11:'ED8a-c',12:'ED8d-e'}[n]+'.pdf')
    f.savefig(path);plt.close(f)
    with fitz.open(path) as d:
        assert len(d)==1 and abs(d[0].rect.width-W)<.01
        sizes=[s['size'] for b in d[0].get_text('dict')['blocks'] for l in b.get('lines',[]) for s in l['spans'] if s['text'].strip()]
        assert min(sizes)>=5-1e-3,(n,min(sizes))
        d[0].get_pixmap(matrix=fitz.Matrix(2,2)).save(ROOT/'qa'/f'S{n}_compact.png')
        checks[f'S{n}_layout']={'pages':1,'width_mm':d[0].rect.width/72*25.4,'height_mm':d[0].rect.height/72*25.4,'minimum_font_pt':min(sizes),'sha256':hashlib.sha256(path.read_bytes()).hexdigest()}

# S11: retain all feature-coverage and candidate-distribution information.
ret=export('Figure6/panels/Supplementary_Figure9a_feature_retention.tsv','S11a_feature_retention.csv',4)
rec=export('Figure6/panels/Supplementary_Figure9b_counts.tsv','S11b_recurrence_counts.csv')
export('Figure6/panels/Supplementary_Figure9b_feature_recurrence.tsv','S11b_all_feature_recurrence.csv')
can=export('Figure6/panels/Supplementary_Figure9c_candidates.tsv','S11c_all108_candidates.csv',108)
f=fig(304);letter(f,4,4,'a');letter(f,271,4,'b');letter(f,4,159,'c')
a=ax(f,122,19,126,87)
labels=['Quantified features','Level 1/2 annotation','Within-batch QC retained','Supported in >=1 compartment']
a.barh(range(4),ret.feature_count,color='#555555',height=.60)
a.set_yticks(range(4),labels,fontsize=5.5);a.invert_yaxis();a.set_xlim(0,2600)
for i,v in enumerate(ret.feature_count):a.text(v+38,i,f'{v:,}',va='center',fontsize=5.7,fontweight='bold')
a.set_xticks([0,1000,2000],['0','1,000','2,000']);a.set_xlabel('Features retained');a.tick_params(axis='y',length=0);clean(a)
a=ax(f,313,19,185,87);bottom=np.zeros(8)
for direction,color in [('SPF higher',SPF),('Mixed','#aaaaaa'),('GF higher',GF)]:
    vals=rec[rec.direction.eq(direction)].set_index('supported_compartments').feature_count.reindex(range(1,9),fill_value=0).to_numpy()
    a.bar(range(1,9),vals,bottom=bottom,width=.76,color=color,edgecolor='white',linewidth=.3);bottom+=vals
for i,v in enumerate(bottom):a.text(i+1,v+4,str(int(v)),ha='center',fontsize=5.7,fontweight='bold')
a.set_ylim(0,355);a.set_xticks(range(1,9));a.set_ylabel('Feature count');a.set_xlabel('Supported compartments');clean(a)
a.legend(handles=[Patch(fc=GF,label='GF higher'),Patch(fc='#aaaaaa',label='Mixed'),Patch(fc=SPF,label='SPF higher')],loc='upper center',bbox_to_anchor=(.50,-.36),ncol=3,frameon=False,fontsize=5.6,handlelength=1,columnspacing=1.4)
a=ax(f,55,173,443,76)
colors={'Feces + plasma':'#8d8d8d','Feces only':'#c3c3c3','Plasma only':'#B98ACA'}
rng=np.random.default_rng(20261021)
can['_x']=can.supported_comparisons+rng.uniform(-.085,.085,len(can));can['_y']=can.supported_brain_regions+rng.uniform(-.07,.07,len(can))
for i,r in can.iterrows():
    a.scatter(r['_x'],r['_y'],s=11,marker='^' if r.response_direction=='GF-higher' else 'o',facecolors='none',edgecolors=colors[r.source_class],linewidths=.4)
for key,label,dx in [('DPA_outline','DPA',-.35),('unresolved_C27_cross','C27',.38)]:
    z=can[can.display_highlight.eq(key)]
    if key=='unresolved_C27_cross' and z.empty:z=can[can.metabolite.str.contains('7alpha',na=False)]
    assert len(z)==1,(key,len(z));r=z.iloc[0]
    a.scatter(r['_x'],r['_y'],s=29,marker='o' if key=='DPA_outline' else 'x',facecolors='none' if key=='DPA_outline' else '#222222',edgecolors='#222222',linewidths=.7,zorder=4)
    a.annotate(label,(r['_x'],r['_y']),xytext=(r['_x']+dx,6.55),fontsize=6,ha='center',arrowprops={'arrowstyle':'-','lw':.45,'color':'#333333'})
a.axvline(7.5,color='#aaaaaa',lw=.55,ls=(0,(4,3)));a.axhline(5.5,color='#aaaaaa',lw=.55,ls=(0,(4,3)))
a.set_xlim(2.5,8.65);a.set_ylim(1.7,6.75);a.set_xticks(range(3,9));a.set_yticks(range(2,7));a.set_xlabel('Supported compartments');a.set_ylabel('Supported brain regions');a.grid(color='#e7e7e7',lw=.4);a.set_axisbelow(True);clean(a)
handles=[Line2D([],[],marker='o',ls='',ms=3,color=c,label=l) for l,c in colors.items()]+[Line2D([],[],marker='^',ls='',ms=3,mfc='none',color='#777777',label='GF-higher'),Line2D([],[],marker='o',ls='',ms=3,mfc='none',color='#777777',label='SPF-higher')]
f.legend(handles=handles,loc='lower center',bbox_to_anchor=(.55,.003),ncol=5,frameon=False,fontsize=5.6,handletextpad=.5,columnspacing=1.4)
save(f,11);checks['S11']={'retention_counts':ret.feature_count.tolist(),'recurrence_total':int(rec.feature_count.sum()),'candidate_count':len(can),'display_jitter_seed':20261021}
can[['feature_key','supported_comparisons','supported_brain_regions','source_class','response_direction','display_highlight','_x','_y']].rename(columns={'_x':'display_x','_y':'display_y'}).to_csv(ROOT/'data/S11c_display_coordinates.csv',index=False)
assert rec.feature_count.sum()==907
mapping += [{'figure':'S11','old_panel':p,'new_panel':p,'action':'compact redraw; all entries retained'} for p in 'abc']

# S12: 57 pathways in two consecutive blocks, and all 25 PFC states.
quant=export('Figure6/pathway_rerun/quantitative_enrichment_all.tsv','S12a_all454_metabolite_pathway_tests.csv',454)
order=read('Figure6/selection/Supplementary_Figure10a_pathway_order.tsv').pathway_id.tolist();assert len(order)==57
pfc=export('Figure6/panels/Supplementary_Figure10b.tsv','S12b_all25_PFC_states.csv',25)
f=fig(497);letter(f,4,4,'a');letter(f,4,305,'b')
qm=quant.pivot(index='pathway_id',columns='tissue',values='q_within_compartment').reindex(index=order,columns=TISSUES)
names=quant.drop_duplicates('pathway_id').set_index('pathway_id').pathway_name
teal=LinearSegmentedColormap.from_list('teal',['#f5f5f5','#216472']);teal.set_bad('white')
for j,ids in enumerate([order[:29],order[29:]]):
    a=ax(f,164+j*253,17,84,len(ids)*8.0)
    vals=-np.log10(qm.loc[ids].to_numpy())
    im=a.imshow(np.ma.masked_invalid(vals),aspect='auto',cmap=teal,vmin=0,vmax=6,interpolation='none')
    for i,pid in enumerate(ids):
        for k,t in enumerate(TISSUES):
            z=quant[quant.pathway_id.eq(pid)&quant.tissue.eq(t)]
            if len(z) and z.q_within_compartment.iloc[0]<.05 and z.permutation_q_within_compartment.iloc[0]<.05:a.plot(k,i,'o',ms=1.9,color='white' if vals[i,k]>3 else '#444444')
    a.set_yticks(range(len(ids)),[names[p] for p in ids],fontsize=5.5)
    a.set_xticks(range(8),SHORT,rotation=50,ha='right',fontsize=5.5);a.tick_params(length=0,pad=2)
    a.set_xticks(np.arange(-.5,8,1),minor=True);a.set_yticks(np.arange(-.5,len(ids),1),minor=True);a.grid(which='minor',color='white',lw=.25);a.tick_params(which='minor',length=0)
    for sp in a.spines.values():sp.set_visible(False)
cb=f.colorbar(im,cax=ax(f,364,278,129,5),orientation='horizontal',extend='max');cb.set_ticks([0,2,4,6]);cb.ax.tick_params(labelsize=5.5,pad=1);cb.set_label('-log10 analytical FDR',fontsize=5.7,labelpad=1)
text(f,9,275,'Dot: analytical and exact-permutation FDR < 0.05',fontsize=5.5)
text(f,9,285,'Blank: fewer than three variable measured compounds',fontsize=5.5)
for j,(lo,hi) in enumerate([(0,13),(13,25)]):
    z=pfc.iloc[lo:hi].copy();a=ax(f,143+j*254,328,42,len(z)*9.7)
    labs=[]
    for i,r in enumerate(z.itertuples()):
        color=(SPF if r.NES>0 else GF) if r.RNA_pooled else '#aaaaaa'
        a.plot([0,r.NES],[i,i],color='#cccccc',lw=.6);a.scatter(r.NES,i,s=10,c=color,zorder=3)
        label=r.analysis_label_v1_2_1
        if label=='Intratelencephalic glutamatergic neurons':label=f'Intratelencephalic Glut ({r.mast_unit_id})'
        label=label.replace('Inflammatory-like microglia','Inflammatory-like microglia')
        labs.append(label+('*' if r.assay_modality=='snRNA' else ''))
        a.text(1.40,i,fmt(r.padj_within_unit),transform=a.get_yaxis_transform(),ha='center',va='center',fontsize=5.5)
        a.text(2.25,i,fmt(r.padj_global),transform=a.get_yaxis_transform(),ha='center',va='center',fontsize=5.5)
    a.set_yticks(range(len(z)),labs,fontsize=5.5);a.set_ylim(len(z)-.5,-.5);a.set_xlim(-1.3,3.5);a.set_xticks([-1,0,1,2,3]);a.axvline(0,color='#777777',lw=.4);a.tick_params(axis='y',length=0,pad=2);clean(a);a.spines['left'].set_visible(False)
    a.set_xlabel('NES (SPF - GF)',fontsize=5.7,labelpad=2)
    a.text(1.40,1.04,'Within-state\nFDR',transform=a.transAxes,ha='center',va='bottom',fontsize=5.5)
    a.text(2.25,1.04,'Pooled\nFDR',transform=a.transAxes,ha='center',va='bottom',fontsize=5.5)
text(f,9,482,'*snRNA-seq; other states: scRNA-seq. Orange: pooled FDR < 0.05; gray: FDR >= 0.05.',fontsize=5.5)
save(f,12);checks['S12']={'pathways':len(order),'tested_pairs':len(quant),'planned_pairs':456,'untested_pairs':int(qm.isna().sum().sum()),'pfc_states':len(pfc),'pfc_supported':int(pfc.padj_global.lt(.05).sum()),'pathway_order_unchanged':True}
assert qm.isna().sum().sum()==2 and pfc.padj_global.lt(.05).sum()==8
mapping += [{'figure':'S12','old_panel':p,'new_panel':p,'action':'split into consecutive blocks, all original rows retained'} for p in 'ab']

