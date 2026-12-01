"""Compact Fig. 6 using the frozen publication panel tables; no model fitting."""
from pathlib import Path
import os, json, hashlib
from plot_paths import DATA, OUTPUT
ROOT=OUTPUT
SRC=DATA/'Figure6'
OUT=ROOT
DATA=ROOT/'source_checks'
QA=ROOT
DATA.mkdir(exist_ok=True)
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
from matplotlib.patches import Rectangle
import pymupdf as fitz
GF,SPF='#0072B2','#D55E00'
W,H=180/25.4*72,700
TISSUES=['feces','plasma','prefrontal_cortex','hippocampus','striatum','hypothalamus','brainstem','cerebellum']
SHORT=['Feces','Plasma','PFC','HIP','STR','HYP','BS','CB']
DPA='FT07773NR||LCMS-neg||329.24847||13.14'
EPA='FT06561NR||LCMS-neg||301.21776||12.072'
CMAP=LinearSegmentedColormap.from_list('GF_SPF',[GF,'#f7f7f7',SPF])
plt.rcParams.update({'font.family':'Arial','font.size':5.7,'pdf.fonttype':42,
 'axes.linewidth':.45,'xtick.major.width':.45,'ytick.major.width':.45,
 'xtick.major.size':2,'ytick.major.size':2,'savefig.facecolor':'white'})
comparisons=[];label_changes=[]
def read_panel(name,label_col=None):
    source=SRC/'panels'/name;before=pd.read_csv(source,sep='\t');z=before.copy()
    if label_col:
        old=z[label_col].copy();z[label_col]=z[label_col].replace({'DPA (22n-3)':'DPA (22:5n-3)'})
        for oldlabel,newlabel in zip(old,z[label_col]):
            if oldlabel!=newlabel:label_changes.append({'file':name,'column':label_col,'before':oldlabel,'after':newlabel})
    z.to_csv(DATA/name,sep='\t',index=False)
    differences=[]
    for col in before:
        if label_col==col:
            assert before[col].replace({'DPA (22n-3)':'DPA (22:5n-3)'}).equals(z[col])
        else:assert before[col].equals(z[col]),(name,col)
    after=pd.read_csv(DATA/name,sep='\t')
    for col in z:
        if pd.api.types.is_numeric_dtype(z[col]):assert np.allclose(z[col],after[col],rtol=1e-13,atol=1e-14,equal_nan=True),(name,col)
        else:assert z[col].fillna('').astype(str).tolist()==after[col].fillna('').astype(str).tolist(),(name,col)
    comparisons.append({'source':str(source),'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'output':str(DATA/name),'rows':len(z),'columns':len(z.columns),'all_numeric_and_statistical_fields_unchanged':True,'label_column_change_only':label_col,'roundtrip':'PASS'})
    return z
def axes(f,x,y,w,h):return f.add_axes([x/W,1-(y+h)/H,w/W,h/H])
def text(f,x,y,s,**kw):return f.text(x/W,1-y/H,s,va=kw.pop('va','top'),**kw)
def letter(f,x,y,s):text(f,x,y,s,fontsize=8,fontweight='bold')
def clean(a):a.spines[['top','right']].set_visible(False);a.tick_params(pad=2)
def qstr(q):return 'q < 0.001' if q<.001 else f'q = {q:.3f}'
def fmt(q):return f'{q:.1e}' if q<.001 else f'{q:.3f}'
a=read_panel('Figure6a.tsv')
b=read_panel('Figure6b.tsv','display_label')
c=read_panel('EPA_DPA_all_animal_abundances.tsv','metabolite')
d=read_panel('Figure6d.tsv')
e=read_panel('Figure6e.tsv');ff=read_panel('Figure6f.tsv')
g=read_panel('Figure6g_gene_effects.tsv');hh=read_panel('Figure6h_gene_effects.tsv')
curves_path=SRC/'panels/enrichment_curves.json'
curve_document=json.loads(curves_path.read_text());curves=curve_document['curves']
(DATA/'enrichment_curves.json').write_bytes(curves_path.read_bytes())
assert all(abs(v['verification']['ES_error'])<1e-12 for v in curves.values())
order=b.sort_values('display_order').drop_duplicates('feature_key')
keys=order.feature_key.tolist();classes=order.display_group.tolist();names=dict(zip(order.feature_key,order.display_label))
assert len(keys)==26 and len(b)==208 and len(e)==8 and len(ff)==3
fig=plt.figure(figsize=(W/72,H/72))

letter(fig,5,5,'a');ax=axes(fig,48,18,210,63)
for j,t in enumerate(TISSUES):
 for direction,color,sign in [('GF-higher',GF,-1),('SPF-higher',SPF,1)]:
    r=a[a.tissue.eq(t)&a.direction.eq(direction)].iloc[0];value=sign*100*abs(r.fraction)
    ax.barh(j,value,color=color,height=.72)
    ax.text(value+sign*.35,j,str(int(r.supported)),ha='left' if sign>0 else 'right',va='center',fontsize=5.5)
ax.set_yticks(range(8),SHORT);ax.invert_yaxis();ax.set_xlim(-17,17)
ax.set_xticks([-15,-10,-5,0,5,10,15],['15','10','5','0','5','10','15'])
ax.axvline(0,color='#333333',lw=.5);ax.set_xlabel('Supported features (% quantified)',fontsize=5.7,labelpad=2)
ax.spines[['left','top','right']].set_visible(False);ax.tick_params(axis='y',length=0)
text(fig,142,6,'GF',color=GF,fontsize=5.8);text(fig,184,6,'SPF',color=SPF,fontsize=5.8)

letter(fig,270,5,'b');ax=axes(fig,355,18,148,175)
positions=[];y=0;last=None;group_ranges={}
for k,group in zip(keys,classes):
 if last is not None and group!=last:y+=.7
 positions.append(y);group_ranges.setdefault(group,[]).append(y);last=group;y+=1
for k,yy in zip(keys,positions):
 for j,t in enumerate(TISSUES):
    r=b[b.feature_key.eq(k)&b.tissue.eq(t)].iloc[0]
    ax.add_patch(Rectangle((j-.49,yy-.46),.98,.92,facecolor=CMAP(np.clip((r.effect_SPF_minus_GF+3)/6,0,1)),edgecolor='white',lw=.25))
    if r.supported_FDR10_effect1p2_level1_2_QC:ax.plot(j,yy,'o',ms=2,color='#333333')
 ax.text(-.65,yy,names[k],ha='right',va='center',fontsize=5.5,fontweight='bold' if k in [DPA,EPA] else 'normal')
for group,ys in group_ranges.items():
 label={'Shared across compartments':'Across\ncompartments','Brain-selective':'Brain-\nselective','Peripheral-restricted':'Peripheral','Directionally mixed':'Mixed\ndirection'}[group]
 ax.text(-4.7,np.mean(ys),label,rotation=90,ha='center',va='center',fontsize=5.5,fontweight='bold')
ax.set_xlim(-.5,7.5);ax.set_ylim(y-.5,-.5);ax.set_yticks([])
ax.set_xticks(range(8),SHORT,rotation=45,ha='right',fontsize=5.5);ax.tick_params(length=0,pad=2)
for sp in ax.spines.values():sp.set_visible(False)
ax.axvline(1.5,color='#555555',lw=.5)
cb=fig.colorbar(plt.cm.ScalarMappable(norm=TwoSlopeNorm(0,-3,3),cmap=CMAP),cax=axes(fig,390,225,90,5),orientation='horizontal',extend='both')
cb.set_ticks([-3,0,3]);cb.ax.tick_params(labelsize=5.5,pad=1,length=1.5)
text(fig,435,215,'log2(SPF/GF)',ha='center',fontsize=5.5)

letter(fig,5,108,'c')
for j,label in enumerate(SHORT[:3]):text(fig,79+j*73,110,label,ha='center',fontsize=6,fontweight='bold')
text(fig,9,178,'Centred log2 abundance',rotation=90,ha='center',va='center',fontsize=5.5)
for row,(key,label) in enumerate([(DPA,'DPA (22:5n-3)'),(EPA,'EPA')]):
 sub=c[c.feature_key.eq(key)&c.displayed_in_main_c];lo,hi=sub.centred_log2_abundance.min(),sub.centred_log2_abundance.max();pad=(hi-lo)*.15
 text(fig,29,145+row*62,label,rotation=90,ha='center',va='center',fontsize=5.7,fontweight='bold')
 for j,t in enumerate(TISSUES[:3]):
    ax=axes(fig,50+j*73,128+row*62,57,34);zz=sub[sub.tissue.eq(t)]
    for x,(condition,color) in enumerate([('GF',GF),('SPF',SPF)]):
      v=zz[zz.condition.eq(condition)].centred_log2_abundance.to_numpy()
      ax.scatter(x+np.array([-.15,-.09,-.03,.03,.09,.15]),v,s=9,c=color,edgecolors='white',linewidths=.25,zorder=3)
      ax.plot([x-.25,x+.25],[v.mean()]*2,color='#333333',lw=.8,zorder=4)
    ax.set_ylim(lo-pad,hi+pad);ax.set_xlim(-.55,1.55);ax.set_xticks([0,1],['GF','SPF'],fontsize=5.5)
    ax.tick_params(axis='y',labelsize=5.5);clean(ax)
    if j:ax.set_yticklabels([])
    ax.axhline(0,color='#cccccc',lw=.35,zorder=0)
    ax.text(.5,1.10,qstr(zz.BH_FDR.iloc[0]),transform=ax.transAxes,ha='center',fontsize=5.5)

letter(fig,5,247,'d');ax=axes(fig,158,264,105,114)
path_order=d.pathway_id.drop_duplicates().tolist();pnames=d.drop_duplicates('pathway_id').set_index('pathway_id').pathway_name
assert len(path_order)==16
for i,pid in enumerate(path_order):
 if pid in ['mmu00190','mmu00600']:ax.axhspan(i-.48,i+.48,color='#f0f0f0',zorder=0)
 for j,t in enumerate(TISSUES[2:]):
  for direction,color,delta in [('GF',GF,-.06),('SPF',SPF,.06)]:
   r=d[d.pathway_id.eq(pid)&d.tissue.eq(t)&d.direction.eq(direction)].iloc[0]
   if r.n_RNA:ax.scatter(j+delta,i,s=3.0*r.n_RNA,c=color,edgecolor='#222222' if r.met_supported else 'none',lw=.45,zorder=3)
ax.set_xlim(-.5,5.5);ax.set_ylim(15.5,-.5);ax.set_yticks(range(16),[pnames[p] for p in path_order],fontsize=5.5)
ax.set_xticks(range(6),SHORT[2:],fontsize=5.5);ax.tick_params(length=0,pad=3);ax.grid(color='#dedede',lw=.35,zorder=0)
for sp in ax.spines.values():sp.set_visible(False)
for tick,pid in zip(ax.get_yticklabels(),path_order):
 if pid in ['mmu00190','mmu00600']:tick.set_fontweight('bold')
text(fig,40,394,'GF direction',color=GF,fontsize=5.5);text(fig,112,394,'SPF direction',color=SPF,fontsize=5.5)
text(fig,40,409,'RNA-enriched states',fontsize=5.5)
for n,x in [(1,149),(5,177),(10,205),(19,237)]:
 axl=axes(fig,x-4,405,8,8);axl.scatter([0],[0],s=3.0*n,c='#888888',clip_on=False);axl.set_xlim(-1,1);axl.set_ylim(-1,1);axl.axis('off');text(fig,x+5,409,str(n),va='center',fontsize=5.5)

def lollipop(letter_,pid,y,h,z):
 letter(fig,279,y-16,letter_)
 order=['OPC','COP','MFOL','MOL','CTX-CGE GABA','Arterial EC','Capillary EC','Inflammatory-like microglia'] if pid=='mmu00190' else ['COP','MOL','Astrocyte']
 z=z.copy();z['_order']=z.analysis_label_v1_2_1.map({k:i for i,k in enumerate(order)}).fillna(99);z=z.sort_values('_order')
 ax=axes(fig,362,y,91,h)
 for i,r in enumerate(z.itertuples()):
  ax.plot([0,r.NES],[i,i],color='#c5c5c5',lw=.6);ax.scatter(r.NES,i,s=13,c=SPF if r.NES>0 else GF)
  ax.text(1.16,i,fmt(r.padj_global),transform=ax.get_yaxis_transform(),ha='center',va='center',fontsize=5.5)
 labels=z.analysis_label_v1_2_1.str.replace('Inflammatory-like microglia','Inflamm. microglia',regex=False).str.replace('CTX-CGE GABA','CTX-CGE GABA*',regex=False)
 ax.set_yticks(range(len(z)),labels,fontsize=5.7);ax.set_ylim(len(z)-.5,-.5);ax.tick_params(axis='y',length=0,pad=3)
 ax.set_xlim((-.1,3.5) if pid=='mmu00190' else (-3.4,.1));clean(ax);ax.spines['left'].set_visible(False)
 name='Oxidative phosphorylation' if pid=='mmu00190' else 'Sphingolipid metabolism'
 ax.set_xlabel(f'{name}\nNES (SPF - GF)',fontsize=5.7,labelpad=3)
 text(fig,362,y-14,'PFC',fontsize=6,fontweight='bold');text(fig,468,y-17,'Pooled\nGSEA FDR',fontsize=5.5)
lollipop('e','mmu00190',264,63,e)
lollipop('f','mmu00600',374,28,ff)

curve_checks=[]
def genes_and_curves(letter_,pid,y,z):
 letter(fig,5,y-15,letter_)
 genes=z.sort_values('display_rank').gene.drop_duplicates().tolist();states=z.sort_values('state_order').analysis_label_v1_2_1.drop_duplicates().tolist()
 mat=z.pivot(index='gene',columns='analysis_label_v1_2_1',values='effect_SPF_minus_GF').reindex(index=genes,columns=states)
 height=110 if pid=='mmu00190' else 70
 ax=axes(fig,65,y,135,height)
 im=ax.imshow(np.ma.masked_invalid(mat.values),aspect='auto',cmap=CMAP,vmin=-1.2,vmax=1.2,interpolation='nearest')
 ax.set_yticks(range(len(genes)),genes,fontstyle='italic',fontsize=5.7)
 ax.set_xticks(range(len(states)),[s+'*' if s=='CTX-CGE GABA' else s for s in states],rotation=48,ha='right',fontsize=5.5)
 ax.set_xticks(np.arange(-.5,len(states),1),minor=True);ax.set_yticks(np.arange(-.5,len(genes),1),minor=True);ax.grid(which='minor',color='white',lw=.35);ax.tick_params(which='both',length=0,pad=2)
 for sp in ax.spines.values():sp.set_visible(False)
 for r in z.itertuples():
  if r.primary_microbiota_DE:ax.plot(states.index(r.analysis_label_v1_2_1),genes.index(r.gene),'o',ms=1.8,c='#333333')
 name='Oxidative phosphorylation' if pid=='mmu00190' else 'Sphingolipid metabolism'
 ax.set_ylabel(name,fontsize=6,labelpad=8);text(fig,131,y-10,'PFC',ha='center',fontsize=6)
 cb=fig.colorbar(im,cax=axes(fig,216,y+12,5,62 if pid=='mmu00190' else 47));cb.set_ticks([-1.2,0,1.2]);cb.ax.tick_params(labelsize=5.5,pad=2);cb.set_label('MAST effect (SPF - GF)',fontsize=5.5,labelpad=5)
 curve_height=78 if pid=='mmu00190' else 54
 for i,cell in enumerate(['COP','MOL']):
  entry=next(v for v in curves.values() if v['pathway']==pid and v['cell_label']==cell)
  ax=axes(fig,286+i*116,y+5,91,curve_height);color=SPF if pid=='mmu00190' else GF
  ax.plot(entry['curve']['x'],entry['curve']['y'],color=color,lw=1)
  ax.set_xlim(0,entry['N']);ax.set_ylim(-.8,.85);ax.set_yticks([-.6,0,.6]);ax.grid(axis='y',color='#dddddd',lw=.4);ax.axhline(0,color='#aaaaaa',lw=.45);clean(ax);ax.set_xticks([])
  if i:ax.set_yticklabels([])
  else:ax.set_ylabel('Running enrichment score',fontsize=5.5,labelpad=3)
  text(fig,331+i*116,y-10,cell,ha='center',fontsize=6.6,fontweight='bold')
  rug=axes(fig,286+i*116,y+curve_height+11,91,5)
  rug.vlines(entry['hit_ranks'],0,1,color=color,lw=.35);rug.set_ylim(0,1);rug.set_xlim(0,entry['N']);rug.set_yticks([])
  vals=[1,round(entry['N']/2),entry['N']];rug.set_xticks(vals,[f'{v:,}' for v in vals],fontsize=5.5);rug.spines[['left','right','top']].set_visible(False)
  text(fig,286+i*116,y+curve_height+29,'SPF',color=SPF,fontsize=5.5);text(fig,377+i*116,y+curve_height+29,'GF',ha='right',color=GF,fontsize=5.5)
  curve_checks.append({'pathway':pid,'cell':cell,'N':entry['N'],'curve_points':len(entry['curve']['x']),'hit_ranks':len(entry['hit_ranks']),'ES_error':entry['verification']['ES_error'],'input_unchanged':True})
 text(fig,390,y+curve_height+40,'Gene rank (SPF to GF)',ha='center',fontsize=5.5)
 return {'genes':len(genes),'states':len(states),'entries':len(z),'primary_dots':int(z.primary_microbiota_DE.sum())}
g_scope=genes_and_curves('g','mmu00190',436,g)
h_scope=genes_and_curves('h','mmu00600',596,hh)
path=OUT/'Figure_06.pdf';fig.savefig(path);plt.close(fig)
with fitz.open(path) as doc:
 page=doc[0];page.get_pixmap(matrix=fitz.Matrix(2,2)).save(QA/'main6_compact.png')
 spans=[s for block in page.get_text('dict')['blocks'] for line in block.get('lines',[]) for s in line['spans'] if s['text'].strip()]
 outside=[{'text':s['text'],'bbox':s['bbox']} for s in spans if s['bbox'][0]<-.3 or s['bbox'][1]<-.3 or s['bbox'][2]>W+.3 or s['bbox'][3]>H+.3]
 minimum=min(s['size'] for s in spans);assert minimum>=5.49,minimum
 text_pdf=page.get_text();assert 'DPA (22n-3)' not in text_pdf and text_pdf.count('DPA (22:5n-3)')==2
 assert not outside,outside
 scope={'a_rows':len(a),'b_features':len(keys),'b_cells':len(b),'c_displayed_sample_points':int(c.displayed_in_main_c.sum()),'d_pathways':len(path_order),'d_records':len(d),'d_met_supported_records':int(d.met_supported.sum()),'e_states':len(e),'f_states':len(ff),'g':g_scope,'h':h_scope,'curves':curve_checks}
 report={'status':'AWAITING_VISUAL_QA','source_plotting_entry':'06_Analysis_Code/Figure6/build_figures.py','input_kind':'unchanged frozen publication panel tables','model_refits':False,'thresholds_changed':False,'panel_relationships':'a/c left, b right; d left, e/f right; g then h full width','width_mm':page.rect.width/72*25.4,'height_mm':page.rect.height/72*25.4,'minimum_font_pt':minimum,'page_count':1,'out_of_page_text':outside,'source_table_comparisons':comparisons,'label_changes':{'unique_before':'DPA (22n-3)','unique_after':'DPA (22:5n-3)','source_display_rows_changed':len(label_changes),'figure_occurrences':2},'scope':scope,'enrichment_curves_json_sha256':hashlib.sha256(curves_path.read_bytes()).hexdigest(),'removed_in_plot_explanatory_text':['Sample points and mean bars (caption retained)','RNA modality note (caption retained)','Dot primary MAST call (caption retained)','Metabolite support outlines and RNA q threshold (caption retained)','Selected-state count footers (8 and 3 rows retained in e/f; full oxidative-phosphorylation state comparison in S12b and complete RNA tests in original Data4)'],'PDF_sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
 (QA/'main6_report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
 print(json.dumps(report,indent=2))
