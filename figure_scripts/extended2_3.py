"""Compact current S1-S5 from frozen published tables; no model fitting."""
from pathlib import Path
import csv, hashlib, json, os, textwrap, zipfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import pymupdf as fitz

from plot_paths import DATA, OUTPUT
ROOT=OUTPUT
SRC=DATA
ARCHIVE='plot_data'
OUT=ROOT
QA=ROOT
ONLY=''
(ROOT/'data').mkdir(exist_ok=True)
GF, SPF, INK = '#0072B2', '#D55E00', '#27313A'
MM = 72/25.4
plt.rcParams.update({'font.family':'Arial', 'font.size':6, 'pdf.fonttype':42,
    'axes.spines.top':False, 'axes.spines.right':False, 'axes.linewidth':.45,
    'axes.labelsize':6, 'xtick.labelsize':5.5, 'ytick.labelsize':5.5,
    'xtick.major.width':.45, 'ytick.major.width':.45,
    'xtick.major.size':2, 'ytick.major.size':2, 'xtick.major.pad':2, 'ytick.major.pad':2})
exports, checks = [], {}
def read(n): return pd.read_csv(SRC/n, sep='\t')
def export(n, dest, reason):
    frame = read(n)
    path = ROOT/'data'/dest
    frame.to_csv(path, index=False, encoding='utf-8-sig', float_format='%.17g')
    reloaded = pd.read_csv(path)
    assert frame.shape == reloaded.shape
    for col in frame.select_dtypes('number'):
        assert np.allclose(frame[col], reloaded[col], equal_nan=True, rtol=1e-12, atol=1e-12), (n,col)
    exports.append({'file':str(path), 'source_archive':str(ARCHIVE), 'member':n,
        'rows':len(frame), 'columns':len(frame.columns), 'reason':reason,
        'source_sha256':hashlib.sha256((SRC/n).read_bytes()).hexdigest(),
        'csv_sha256':hashlib.sha256(path.read_bytes()).hexdigest(), 'numeric_roundtrip':'PASS'})
    return frame
def figure(height): return plt.figure(figsize=(180/25.4, height/25.4))
def axes(fig, x, y, w, h):
    height=fig.get_figheight()*25.4
    return fig.add_axes([x/180, 1-(y+h)/height, w/180, h/height])
def txt(fig, x, y, s, **kw):
    height=fig.get_figheight()*25.4
    fig.text(x/180, 1-y/height, s, va=kw.pop('va','top'), fontsize=kw.pop('fontsize',6), **kw)
def letter(fig, x, y, s): txt(fig,x,y,s,fontsize=8,fontweight='bold')
def save(fig, number):
    path=OUT/({2:'ED2a-d', 3:'ED2e-g', 4:'ED3a-c', 5:'ED3d-g'}[number]+'.pdf')
    if ONLY and ONLY != str(number):
        plt.close(fig)
        return path
    fig.savefig(path); plt.close(fig)
    d=fitz.open(path); assert len(d)==1
    d[0].get_pixmap(matrix=fitz.Matrix(2.5,2.5),alpha=False).save(QA/f'S{number:02d}.png')
    return path

labels=read('Figure2/context_labels.tsv').set_index('mast_unit_id')
regions={'brainstem':'BS','cerebellum':'CB','hippocampus':'HIP','hypothalamus':'HYP',
    'prefrontal_cortex':'PFC','striatum':'STR','cecum':'CE','colon':'CO','ileum':'IL',
    'PBMC':'PBMC','skull_bone_marrow':'SkBM'}
def state(mid):
    r=labels.loc[mid]
    return regions[r.tissue_or_region]+' | '+r.compatible_analysis_display_name

# S2: every previously shown animal and all seven examples are retained.
con=export('Figure2/Supplementary12a_all157_concordance.tsv','S02a_all157_concordance.csv','Full concordance source')
ef=export('Figure2/Supplementary12_core_model_effects.tsv','S02bcd_all7_model_effects.csv','Complete model estimates and omission diagnostics').sort_values('selection_order')
an=export('Figure2/Supplementary12_core_animal_expression.tsv','S02b_all42_animal_expression.csv','All seven examples and six animals each')
ti=export('Figure2/TI_input.tsv','S02d_complete_TI_sensitivity.csv','Complete TI sensitivity source').set_index('mast_unit_id')
assert len(con)==157 and len(ef)==7 and len(an)==42 and (ef.PB_FDR_within_context>=.1).all()
fig=figure(193)
arms=['scRNA_brain_non_neuronal','snRNA_brain_neuronal','scRNA_peripheral']
arm_names=['Brain non-neuronal | scRNA','Brain neuronal | snRNA','Peripheral | scRNA']
letter(fig,1,1,'a')
for x,arm,name in zip([13,74,135],arms,arm_names):
    ax=axes(fig,x,11,40,29); d=con[con.analysis_arm.eq(arm)]
    ax.scatter(d.spearman_rho,d.direction_agreement,s=7,c='#4D718A',alpha=.8,linewidths=0)
    ax.set(xlim=(-.05,1),ylim=(0,1),xticks=[0,.5,1],yticks=[0,.5,1],xlabel='Effect-rank correlation')
    if x==13:ax.set_ylabel('Same-direction fraction')
    txt(fig,x+20,3,name+'\n'+str(len(d))+' states',ha='center',fontsize=5.7)
letter(fig,1,52,'b')
for k,r in enumerate(ef.itertuples()):
    col,row=k%4,k//4; x=11+44*col; y=69+39*row
    ax=axes(fig,x,y,31,20)
    for j,cond,color in [(0,'GF',GF),(1,'SPF',SPF)]:
        vals=an[(an.mast_unit_id==r.mast_unit_id)&an.condition.eq(cond)].sort_values('animal').TMM_log2CPM.to_numpy()
        assert len(vals)==3
        ax.scatter(j+np.array([-.08,0,.08]),vals,c=color,s=10,edgecolors='white',linewidths=.25,zorder=3)
        ax.plot([j-.18,j+.18],[np.median(vals)]*2,color=color,lw=.7)
    ax.set_xticks([0,1],['GF','SPF']); ax.set_xlim(-.4,1.4)
    ax.yaxis.set_major_locator(plt.MaxNLocator(3))
    if col==0:ax.set_ylabel('TMM log2CPM')
    title=f'{k+1}  '+textwrap.fill(state(r.mast_unit_id),28)+'\n'+r.gene+f' | PB q = {r.PB_FDR_within_context:.3f}'
    txt(fig,x+15.5,y-13,title,ha='center',fontsize=5.5)
txt(fig,144,113,'3 GF + 3 SPF animals\nBars: group medians\nAll seven examples retained',fontsize=5.8)
letter(fig,1,140,'c');letter(fig,100,140,'d')
yy=np.arange(7)
ax=axes(fig,29,148,59,32)
ax.hlines(yy,ef.LOAO_min_effect,ef.LOAO_max_effect,color='#8D979F',lw=1)
ax.scatter(ef.LOAO_reference_effect,yy,c=INK,s=11,zorder=3)
ax.axvline(0,color='#A1A6AC',lw=.5)
ax.set_yticks(yy,[f'{k+1}  {r.gene}' for k,r in enumerate(ef.itertuples())],fontsize=5.7)
ax.set_ylim(6.5,-.5);ax.set_xlabel('Pseudobulk log2FC (SPF - GF)')
for i,r in enumerate(ef.itertuples()):ax.text(1.02,i,f'{int(r.LOAO_same_direction)}/{int(r.LOAO_gene_retained)}',transform=ax.get_yaxis_transform(),va='center',fontsize=5.5)
ax=axes(fig,111,148,64,32);tt=ti.loc[ef.mast_unit_id]
ax.hlines(yy,tt.loao_min_ti,tt.loao_max_ti,color='#8D979F',lw=1);ax.scatter(tt.ti,yy,c=INK,s=11,zorder=3)
ax.set_xscale('symlog',linthresh=1e-4);ax.set_yticks(yy,[]);ax.set_ylim(6.5,-.5);ax.set_xlabel('Transcriptome-wide impact (TI)')
ax.set_xticks([0,1e-4,1e-3,1e-2,1e-1],['0','1e-4','1e-3','1e-2','1e-1'],fontsize=5.5)
txt(fig,29,190,'Segments: six animal-omission fits; numbers: direction-matching / retained fits.',fontsize=5.5)
save(fig,2)
checks['S2']={'contexts':157,'analysis_arm_counts':con.groupby('analysis_arm').size().to_dict(),'examples':7,'animal_points':42,'all_seven_PB_q_at_least_0_10':True,'omission_refits_not_independent_animals':True}

# S3: the multisite panel and three paired animal/site examples; full 93-group table exported.
all93=export('Supplementary13/support_all93_DE_counts.tsv','S03_all93_groups_complete_counts.csv','Replaces previous S3d-f graphical lists, including every zero and single-site group')
a=export('Supplementary13/panel_A_multisite_DE_counts.tsv','S03a_all25_multisite_counts.csv','Current panel a source')
animals=export('Supplementary13/panel_B_all_example_animals.tsv','S03b_all_example_animals.csv','Current panel b source')
examples=export('Supplementary13/panel_BC_example_selection_and_tests.tsv','S03bc_example_models.csv','All fixed model effects and tests')
sites=export('Supplementary13/panel_C_all_example_site_effects.tsv','S03c_all_site_effects.csv','Current panel c source')
assert len(all93)==93 and len(a)==25 and len(examples)==3 and len(animals)==18
palette=json.loads((SRC/'Supplementary13/region_palette.json').read_text())
fig=figure(189);letter(fig,1,1,'a')
ax=axes(fig,92,9,61,75); lab=axes(fig,3,9,87,75); siteax=axes(fig,164,9,12,75)
for aa in [lab,siteax]:aa.set_xlim(0,1);aa.axis('off')
rows=[]; y=0
for arm,name in zip(arms,arm_names):
    rows.append(('header',y,name,None));y+=1.1
    for r in a[a.analysis_arm.eq(arm)].itertuples():rows.append(('data',y,r.label,r));y+=1
for aa in [ax,lab,siteax]:aa.set_ylim(y-.4,-1.2)
for kind,yy,label,r in rows:
    if kind=='header':lab.text(0,yy,label,fontsize=6.2,fontweight='bold',va='center');continue
    if int(yy)%2==0:
        for aa in [ax,lab,siteax]:aa.axhspan(yy-.45,yy+.45,color='#F2F4F6',zorder=-1)
    lab.text(0,yy,label+(' *' if r.n_gene_failed>0 else ''),fontsize=5.9,va='center')
    low,high=r.GF_higher,r.SPF_higher
    ax.barh(yy,-np.log10(low+1),height=.52,color=GF)
    ax.barh(yy,np.log10(high+1),height=.52,color=SPF)
    ax.text(-np.log10(low+1)-.035,yy,str(low),ha='right',va='center',fontsize=5.5,color=GF)
    ax.text(np.log10(high+1)+.035,yy,str(high),va='center',fontsize=5.5,color=SPF)
    siteax.text(.5,yy,str(r.n_sites),ha='center',va='center',fontsize=5.7)
ax.axvline(0,color='#AFBAC5',lw=.4);ax.set_xlim(-.82,.82);ax.set_yticks([])
ticks=np.log10(np.array([0,1,2,5])+1)
ax.set_xticks(np.r_[-ticks[:0:-1],ticks],['5','2','1','0','1','2','5'])
ax.set_xlabel('DE genes (joint BH q < 0.10; log-scaled count axis)',labelpad=3)
ax.spines['left'].set_visible(False)
txt(fig,100,4,'GF higher',color=GF,fontsize=6);txt(fig,132,4,'SPF higher',color=SPF,fontsize=6);txt(fig,170,4,'Sites',ha='center',fontsize=6)
letter(fig,1,99,'b');letter(fig,1,140,'c')
for k,r in enumerate(examples.itertuples()):
    x=14+k*59;ax=axes(fig,x,112,39,20)
    for j,cond,color in [(0,'GF',GF),(1,'SPF',SPF)]:
        vals=animals[(animals.celltype_id==r.celltype_id)&animals.condition.eq(cond)].mean_site_log2CPM.to_numpy();assert len(vals)==3
        ax.scatter(j+np.array([-.1,0,.1]),vals,s=12,c=color,zorder=3)
        ax.plot([j-.17,j+.17],[np.mean(vals)]*2,color=color,lw=.7)
    ax.set_xticks([0,1],['GF (n = 3)','SPF (n = 3)']);ax.set_xlim(-.35,1.35)
    ax.yaxis.set_major_locator(plt.MaxNLocator(3))
    if k==0:ax.set_ylabel('Mean site log2CPM')
    txt(fig,x+19.5,101,r.gene,fontsize=6.5,ha='center',fontstyle='italic')
    txt(fig,x+19.5,105,r.label,fontsize=5.8,ha='center')
    ax=axes(fig,x,155,39,24)
    zz=sites[sites.celltype_id.eq(r.celltype_id)].copy()
    for j,s in enumerate(zz.itertuples()):
        overall=s.kind!='region';c=INK if overall else palette[regions[s.tissue_or_region]]
        ax.plot([s.ci_low,s.ci_high],[j,j],color=c,lw=.65)
        ax.scatter(s.effect_SPF_minus_GF,j,s=12 if overall else 8,c=c,marker='D' if overall else 'o',zorder=3)
        if overall:ax.axhspan(j-.45,j+.45,color='#F2F4F6',zorder=-1)
    ax.set_yticks(range(len(zz)),[regions.get(s.tissue_or_region,'Overall') if s.kind=='region' else 'Overall' for s in zz.itertuples()])
    ax.invert_yaxis();ax.axvline(0,color='#AAB7C3',lw=.5,ls='--');ax.spines['left'].set_visible(False)
    ax.set_xlabel('SPF - GF effect (log2; 95% CI)',fontsize=5.5)
    ax.xaxis.set_major_locator(plt.MaxNLocator(4))
    txt(fig,x,143,f'q = {r.q_primary:.3f}; qhet = {r.q_heterogeneity:.2f}',fontsize=5.6)
    txt(fig,x,148,f'Same {r.n_same_direction}/{r.n_sites}; opposite {r.n_opposite_direction}/{r.n_sites}',fontsize=5.6)
save(fig,3)
checks['S3']={'multisite_groups':25,'all_groups_exported':93,'single_site_groups_exported':int(all93.n_sites.eq(1).sum()),'examples':3,'animal_points':18,'preserved_site_effects':len(sites)}

# S4: retain complete composition family, every nominal candidate and the independent broad-class estimates.
z=export('Figure2/Supplementary2a_all157_composition.tsv','S04a_complete157_composition.csv','All composition models')
an=export('Figure2/Supplementary2b_individual_animals.tsv','S04b_all_individual_composition.csv','All available per-animal fractions')
broad=export('Figure2/Supplementary2c_broad15.tsv','S04c_broad15_composition.csv','Distinct composition estimates for the same broad-class groups as main Figure 2e')
selected=z[z.P_value.lt(.05)].sort_values('log2FC_SPF_vs_GF');assert len(selected)==7 and z.BH_global157.lt(.1).sum()==2
fig=figure(174);letter(fig,1,1,'a');letter(fig,66,1,'b')
ax=axes(fig,12,12,42,57)
ax.scatter(z.log2FC_SPF_vs_GF,-np.log10(z.P_value),s=7,c=np.where(z.log2FC_SPF_vs_GF>0,SPF,GF),alpha=.65,linewidths=0)
sig=z[z.BH_global157.lt(.1)]
ax.scatter(sig.log2FC_SPF_vs_GF,-np.log10(sig.P_value),s=18,facecolors='none',edgecolors=INK,linewidths=.65)
for r in sig.itertuples():ax.annotate(r.mast_unit_id,(r.log2FC_SPF_vs_GF,-np.log10(r.P_value)),xytext=(3,4),textcoords='offset points',fontsize=5.5)
ax.axhline(-np.log10(.05),color='#999999',lw=.45,ls=':');ax.axvline(0,color='#999999',lw=.45)
ax.set_xlabel('Composition log2FC (SPF / GF)');ax.set_ylabel('-log10 raw P')
ax=axes(fig,112,12,26,57);ax2=axes(fig,148,12,29,57)
for i,r in enumerate(selected.itertuples()):
    color=SPF if r.log2FC_SPF_vs_GF>0 else GF
    ax.plot([0,r.log2FC_SPF_vs_GF],[i,i],color=color,lw=.6)
    ax.scatter(r.log2FC_SPF_vs_GF,i,c=color,s=14,edgecolors=INK if r.BH_global157<.1 else color,linewidths=.6)
    for cond,c,shift in [('GF',GF,-.12),('SPF',SPF,.12)]:
        vals=an[(an.mast_unit_id==r.mast_unit_id)&an.condition.eq(cond)].sort_values('canonical_animal_id').fraction.to_numpy()*100;assert len(vals)==3
        ax2.scatter(vals,np.full(3,i+shift),c=c,s=7,edgecolors='white',linewidths=.2,zorder=3)
        ax2.plot([vals.min(),vals.max()],[i+shift,i+shift],color=c,lw=.5)
        ax2.scatter([vals.mean()],[i+shift],c=c,marker='|',s=30)
ax.set_yticks(np.arange(7),[state(r.mast_unit_id)+(' *' if r.BH_global157<.1 else '') for r in selected.itertuples()],fontsize=5.5)
for aa in [ax,ax2]:aa.set_ylim(6.5,-.5)
ax2.set_yticks([]);ax.axvline(0,color='#999999',lw=.45);ax.set_xlabel('Model log2FC');ax2.set_xlabel('Recovered fraction (%)',fontsize=5.5)
ax2.xaxis.set_major_locator(plt.MaxNLocator(4))
txt(fig,150,5,'GF',color=GF);txt(fig,163,5,'SPF',color=SPF)
txt(fig,67,80,'* Complete-family BH q < 0.10; other rows: nominal P < 0.05.',fontsize=5.5)
txt(fig,67,84,'Model segments join zero to effects; animal ranges are descriptive.',fontsize=5.5)
letter(fig,1,96,'c')
effect_col=next(c for c in ['composition_log2FC','composition_log2FC_SPF_vs_GF','log2FC_composition_SPF_vs_GF','edgeR_composition_log2FC'] if c in broad)
ax=axes(fig,77,104,71,57); yy=np.arange(len(broad)); effects=broad[effect_col]
assert len(broad)==15
ax.hlines(yy,0,effects,color='#AEB7BE',lw=.6)
ax.scatter(effects,yy,c=np.where(effects>0,SPF,GF),s=12,zorder=3)
ax.set_yticks(yy,[r.region_code.replace('BST','BS')+' | '+r.broad_class for r in broad.itertuples()],fontsize=5.5)
ax.set_ylim(14.5,-.5);ax.axvline(0,color='#999999',lw=.45)
ax.set_xlabel('Broad-group composition log2FC (SPF / GF)')
save(fig,4)
checks['S4']={'complete_family':157,'BH_supported':2,'all_nominal_candidates':7,'candidate_animal_points':42,'model_segments_are_not_CI':True,'broad_groups_retained':15,'broad_group_scope':'Distinct composition effects for groups also used in main Figure 2e transcriptional comparison'}

# S5: unchanged 157 x 548 response features, all 50 Hallmarks, sensitivity counts, and both directions in every module.
rows=export('Figure2/Supplementary3a_row_annotations.tsv','S05a_matrix_rows.csv','All fixed module assignments').sort_values('context_index')
matrix=read('Figure2/Supplementary3a_response_matrix.tsv.gz').set_index('mast_unit_id').reindex(rows.mast_unit_id)
test=read('Figure2/Supplementary3a_testability_mask.tsv.gz').set_index('mast_unit_id').reindex(index=matrix.index,columns=matrix.columns).astype(bool)
assert matrix.shape==(157,548) and int((~test).sum().sum())==3814 and np.array_equal(matrix.isna(),~test)
export('Figure2/Supplementary3a_response_matrix.tsv.gz','S05a_response_matrix.csv','All 86,036 response matrix entries, including missingness')
export('Figure2/Supplementary3a_testability_mask.tsv.gz','S05a_testability_mask.csv','Complete availability matrix')
rs=export('Figure2/Supplementary3b_Hallmark_region_summary.tsv','S05b_complete_Hallmark_summary.csv','All 50 Hallmark sets')
mc=export('Figure2/Supplementary3c_Hallmark_sensitivity_counts.tsv','S05c_method_sensitivity.csv','All method sensitivity counts')
feat=export('Figure2/Figure2d_pathway_identity.tsv','S05d_pathway_identity.csv','Unchanged original pathway identities and overlap membership')
nn=export('Figure2/Figure2d_direction_support.tsv','S05d_both_direction_support.csv','Both directions and testable denominators for all modules')
export('Figure2/Fig2E_TI_vs_DEG_source.tsv','S05_previous_d_complete_TI_DEG_scatter.csv','Complete data from removed redundant scatter, no selection')
export('Figure2/Fig2E_arm_statistics.tsv','S05_previous_d_TI_DEG_statistics.csv','All scatter correlations and descriptive thresholds')
cmap=LinearSegmentedColormap.from_list('GF_SPF',[GF,'#FFFFFF',SPF]);cmap.set_bad('#BFC3C7')
fig=figure(194);letter(fig,1,1,'a')
ax=axes(fig,18,8,159,44)
im=ax.imshow(matrix,aspect='auto',cmap=cmap,vmin=-3,vmax=3,interpolation='nearest',rasterized=True)
ax.set_xticks([]);ax.set_yticks([])
for m,g in rows.groupby('response_module',sort=False):
    ix=[rows.index.get_loc(i) for i in g.index]
    ax.axhline(max(ix)+.5,color='#555555',lw=.35)
    ax.text(-5,np.mean(ix),m.replace('CRM0','CRM').replace('No recurrent signal','None'),ha='right',va='center',fontsize=5.5)
for db in ['GO_BP','Hallmark','KEGG','Reactome']:
    ids=[i for i,c in enumerate(matrix.columns) if c.startswith(db+'::')]
    if ids:ax.text(np.mean(ids),-4,db,ha='center',va='bottom',fontsize=5.5)
txt(fig,18,54,'157 cell states × 548 response features',fontsize=5.7)
txt(fig,18,59,'White: tested, q ≥ 0.10; grey: unavailable',fontsize=5.5)
ca=axes(fig,131,56,45,1.6);cb=fig.colorbar(im,cax=ca,orientation='horizontal',ticks=[-3,0,3]);cb.ax.tick_params(labelsize=5.5,pad=1,length=1.5)
cb.set_label('Supported NES (SPF - GF)',fontsize=5.5,labelpad=1)
letter(fig,1,69,'b');letter(fig,111,69,'c');letter(fig,109,119,'d')
paths=sorted(rs.pathway.unique());assert len(paths)==50 and len(rs)==318
region_order=['prefrontal_cortex','hippocampus','striatum','hypothalamus','brainstem','cerebellum']
ax=axes(fig,44,75,56,104)
for r in rs.itertuples():
    i=paths.index(r.pathway);j=region_order.index(r.region)+7*arms[:2].index(r.analysis_arm)
    ax.scatter(j,i,s=2+r.fraction*19,c=[r.direction_balance],cmap=cmap,vmin=-1,vmax=1,edgecolors='none')
ax.set_yticks(range(50),[p.replace('HALLMARK_','').replace('_',' ').replace('EPITHELIAL MESENCHYMAL TRANSITION','EPITHELIAL MESENCHYMAL TRANS.') for p in paths],fontsize=5.5)
ax.set_xticks(list(range(6))+list(range(7,13)),[regions[r] for r in region_order]*2,rotation=90,fontsize=5.5)
ax.set_xlim(-.6,12.6);ax.set_ylim(49.6,-.6);ax.axvline(6,color='#BBBBBB',lw=.4)
ax.grid(alpha=.14,linewidth=.4);ax.set_axisbelow(True);ax.tick_params(axis='y',length=0,pad=2)
txt(fig,56,186,'Non-neuronal\nscRNA',fontsize=5.5,ha='center');txt(fig,87,186,'Neuronal\nsnRNA',fontsize=5.5,ha='center')
ax=axes(fig,126,79,50,29)
for k,arm in enumerate(arms[:2]):
    r=mc.set_index('analysis_arm').loc[arm];values=[int(r[c]) for c in ['fgsea','camera_rho001','camera_rho005']]
    xs=np.arange(3)+(k-.5)*.3;ax.bar(xs,values,width=.27,color=['#768BA2','#BF9B72'][k])
    for x,v in zip(xs,values):ax.text(x,v+16,str(v),ha='center',fontsize=5.5)
ax.set_ylim(0,950);ax.set_ylabel('Supported gene-set / state tests',fontsize=5.5)
ax.set_xticks(range(3),['Preranked\nGSEA','CAMERA\nρ = 0.01','CAMERA\nρ = 0.05'],fontsize=5.5)
for i,(s,c) in enumerate([('Non-neuronal scRNA','#768BA2'),('Neuronal snRNA','#BF9B72')]):
    txt(fig,128,70+3*i,'■ '+s,color=c,fontsize=5.5)
ax=axes(fig,134,128,43,57);mods=[f'CRM{i:02d}' for i in range(1,9)]
short_labels=['SRP / translation\ngenes','Steroid / lipid\nresponse','Oxidative\nphosphorylation','Allograft-associated\nimmune genes','Cholesterol\nhomeostasis','Unfolded protein\nresponse (H)','Unfolded protein\nresponse (R)','mTORC1-associated\ngenes','Trans-synaptic\nsignalling','Synapse\norganization','Nigral-development\ngene set','KRAS-regulated\ngenes']
assert len(feat)==12
for i,r in enumerate(feat.itertuples()):
    for j,m in enumerate(mods):
        q=nn[nn.feature.eq(r.feature)&nn.response_module.eq(m)].iloc[0]
        ax.text(j,i-.2,f'{q.n_GF_negative}/{q.N_testable}',color=GF,fontsize=5.5,ha='center',va='center')
        ax.text(j,i+.2,f'{q.n_SPF_positive}/{q.N_testable}',color=SPF,fontsize=5.5,ha='center',va='center')
ax.set_yticks(range(12),short_labels,fontsize=5.5);ax.set_xticks(range(8),[str(i) for i in range(1,9)],fontsize=5.5)
ax.xaxis.tick_top();ax.set_ylim(11.5,-.5);ax.set_xlim(-.5,7.5);ax.tick_params(length=0,pad=2)
for x in np.arange(-.5,8,1):ax.axvline(x,color='#DDE1E4',lw=.35)
for y in np.arange(-.5,12,1):ax.axhline(y,color='#DDE1E4',lw=.35)
for spine in ax.spines.values():spine.set_visible(False)
txt(fig,154,120,'CRM',ha='center',fontsize=5.5)
txt(fig,115,188,'GF n/N',color=GF,fontsize=5.5);txt(fig,139,188,'SPF n/N',color=SPF,fontsize=5.5);txt(fig,159,188,'N: testable',fontsize=5.5)
save(fig,5)