"""Reflow S6-S10 from frozen submission tables; no model fitting or selection."""
from pathlib import Path
import os, sys, io, gzip, zipfile, json, hashlib, importlib.util
from plot_paths import DATA, OUTPUT
ROOT=OUTPUT
ART=QA=DATA_OUT=ROOT
INPUT=DATA
DATA=ROOT/'support_tables'
DATA.mkdir(exist_ok=True)
import numpy as np
import pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize,LogNorm,LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.text import Text
import pymupdf as fitz
W=180/25.4*72
GF,SPF='#0072B2','#D55E00'
CMAP=LinearSegmentedColormap.from_list('SPF_GF',[GF,'#F7F7F7',SPF])
FRAC=LinearSegmentedColormap.from_list('fraction',['#FFFFFF','#BBD7D3','#005B53'])
REGIONS=['prefrontal_cortex','hippocampus','striatum','hypothalamus','brainstem','cerebellum']
ABBR=dict(zip(REGIONS,['PFC','HIP','STR','HYP','BS','CB']))
COLORS=dict(zip(REGIONS,['#3B5BA9','#7A5195','#0087A8','#D95F5F','#4D908E','#F28E2B']))
SEGMENTS=['cecum','colon','ileum']; COLORS.update(cecum='#86B857',colon='#B98B1D',ileum='#2A9D62')
STAGES=['OPC','COP','NFOL','MFOL','MOL']
plt.rcParams.update({'font.family':'Arial','font.size':6,'axes.labelsize':6,
 'xtick.labelsize':5.8,'ytick.labelsize':5.8,'axes.linewidth':.5,
 'pdf.fonttype':42,'ps.fonttype':42,'figure.facecolor':'white','axes.facecolor':'white',
 'xtick.major.width':.5,'ytick.major.width':.5,'savefig.transparent':False})
reads=[]; exports=[]; checks={}; outputs=[]

def load(member,archive=None):
    cached=INPUT/member
    raw=cached.read_bytes()
    origin={'source':member}
    df=pd.read_csv(io.BytesIO(gzip.decompress(raw) if member.endswith('.gz') else raw),sep='\t')
    reads.append({**origin,'rows':len(df),'sha256':hashlib.sha256(raw).hexdigest(),'cached':str(cached)})
    return df

def export(df,name,source):
    path=DATA/name; df.to_csv(path,index=False)
    exports.append({'path':str(path),'rows':len(df),'source':source})
    return path

T3='Supplementary_Data_3_Transcriptomics.zip'; T6='Supplementary_Data_6_Composition.zip'
def fig(h):return plt.figure(figsize=(W/72,h/72))
def axat(f,x,y,w,h):
    H=f.get_size_inches()[1]*72
    return f.add_axes([x/W,(H-y-h)/H,w/W,h/H])
def txt(f,x,y,s,**kwargs):
    H=f.get_size_inches()[1]*72
    f.text(x/W,1-y/H,s,fontsize=kwargs.pop('fontsize',6),va=kwargs.pop('va','top'),**kwargs)
def letter(f,s,x,y):txt(f,x,y,s,fontsize=8,weight='bold')
def clean(ax,grid=False):
    ax.spines[['top','right']].set_visible(False)
    ax.tick_params(length=2,pad=2)
    if grid:ax.grid(axis='x',color='#ECECEC',lw=.4)
def blank(ax):
    for s in ax.spines.values():s.set_visible(False)
    ax.tick_params(length=0,pad=2)
def animallegend(f,x,y):
    hs=[Line2D([],[],marker='o',ls='',ms=2.5,color=GF),Line2D([],[],marker='o',ls='',ms=2.5,color=SPF),
        Line2D([],[],marker='D',ls='',ms=3,mfc='white',mec='#222222',mew=.7)]
    H=f.get_size_inches()[1]*72
    f.legend(hs,['GF','SPF','Group mean'],loc='upper left',bbox_to_anchor=(x/W,1-y/H),frameon=False,
             ncol=3,fontsize=5.8,handletextpad=.3,columnspacing=1,borderpad=0)
def save(f,n):
    # Enforce readability in the actual output, including imported legacy routines.
    for t in f.findobj(Text):
        if t.get_text() and t.get_fontsize()<5.5:t.set_fontsize(5.5)
    p=ART/({6:'ED4a-d',7:'ED5a-f',8:'ED5g-h_ED6a-b',9:'ED7a_b_d',10:'ED7e-f'}[n]+'.pdf')
    f.savefig(p,metadata={'CreationDate':None,'ModDate':None});plt.close(f)
    with fitz.open(p) as d:
        assert len(d)==1 and abs(d[0].rect.width-W)<.05 and d[0].rect.height<=200/25.4*72+.05
        d[0].get_pixmap(matrix=fitz.Matrix(2,2),alpha=False).save(QA/f'S{n:02d}_artwork.png')
        sizes=[s['size'] for b in d[0].get_text('dict')['blocks'] if 'lines'in b for l in b['lines'] for s in l['spans'] if s['text'].strip()]
        outputs.append({'figure':f'S{n}','pdf':str(p),'page_mm':[d[0].rect.width/72*25.4,d[0].rect.height/72*25.4],
                        'minimum_font_pt':min(sizes),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
        assert min(sizes)>=5.49

def animal_grid(f,box,lineage,states,regions,maxima,counts,result):
    x,y,w,h=box; left=58 if lineage=='Epithelium' else 31
    gap=12; cw=(w-left-gap*(len(regions)-1))/len(regions); rh=(h-22)/len(states)
    for j,region in enumerate(regions):
        xx=x+left+j*(cw+gap)
        txt(f,xx+cw/2,y,ABBR.get(region,region.title()),ha='center',fontsize=6.2,weight='bold')
        for i,state in enumerate(states):
            yy=y+18+i*rh
            if j==0:txt(f,x+left-5,yy+4,state,fontsize=5.8,ha='right')
            a=axat(f,xx,yy,cw,rh-10)
            rows=counts[(counts.lineage==lineage)&(counts.tissue_or_region==region)&(counts.analysis_label_v1_2_1==state)]
            rr=result[(result.lineage==lineage)&(result.tissue_or_region==region)&(result.analysis_label_v1_2_1==state)].iloc[0]
            assert len(rows)==6
            for condition,color,base in [('GF',GF,.70),('SPF',SPF,.30)]:
                sub=rows[rows.condition==condition].sort_values('canonical_animal_id');v=sub.fraction.to_numpy()*100
                assert len(v)==3 and abs(v.mean()/100-rr[condition+'_mean_fraction'])<1e-10
                a.scatter(v,base+np.array([-.06,0,.06]),s=5,c=color,zorder=3)
                a.scatter([v.mean()],[base],s=13,marker='D',facecolor='white',edgecolor=color,lw=.7,zorder=4)
            a.set(xlim=(-.025*maxima[i],1.025*maxima[i]),ylim=(0,1),yticks=[],xticks=[0,maxima[i]/2,maxima[i]])
            a.set_xticklabels([f'{v:g}' for v in [0,maxima[i]/2,maxima[i]]],fontsize=5.5)
            a.grid(axis='x',color='#EEEEEE',lw=.4);a.spines[['left','right','top']].set_visible(False)
            a.spines['bottom'].set_color('#DDDDDD');a.tick_params(length=0,pad=1)
            if not bool(rr.eligible):a.add_patch(Rectangle((0,0),1,1,transform=a.transAxes,fill=False,lw=.5,ls='--',clip_on=False))
    return len(states)*len(regions)

def stable_plots(f,boxes,lineage,results,counts,short=False):
    eligible=results[(results.lineage==lineage)&results.eligible].copy()
    regions=REGIONS if lineage!='Epithelium' else SEGMENTS
    eligible['_order']=eligible.tissue_or_region.map({s:i for i,s in enumerate(regions)})
    eligible=eligible.sort_values(['_order','analysis_label_v1_2_1','frozen_subcluster_v1_2_1']).reset_index(drop=True)
    chunks=np.array_split(np.arange(len(eligible)),len(boxes));labels=[]
    for ids,box in zip(chunks,boxes):
        a=axat(f,*box)
        for i,k in enumerate(ids):
            r=eligible.iloc[k];sid=r.frozen_subcluster_v1_2_1
            name=f"{ABBR.get(r.tissue_or_region,r.tissue_or_region.title())} {r.get('display_label',r.analysis_label_v1_2_1)} {sid.split('::')[-1]}"
            if short:name=sid.replace('::','-')
            labels.append({'display_id':name,'frozen_subcluster_v1_2_1':sid,'display_label':r.get('display_label',r.analysis_label_v1_2_1),'tissue_or_region':r.tissue_or_region})
            rows=counts[counts.frozen_subcluster_v1_2_1==sid]
            assert len(rows)==6
            for condition,color,dy in [('GF',GF,-.16),('SPF',SPF,.16)]:
                sub=rows[rows.condition==condition].sort_values('canonical_animal_id');v=sub.fraction.to_numpy()*100
                assert len(v)==3 and abs(v.mean()/100-r[condition+'_mean_fraction'])<1e-10
                a.scatter(v,i+dy+np.array([-.04,0,.04]),s=5,c=color,zorder=3)
                a.scatter([v.mean()],[i+dy],marker='D',s=13,facecolor='white',edgecolor=color,lw=.7,zorder=4)
        a.set(xlim=(-2,102),ylim=(len(ids)-.5,-.5),xticks=[0,50,100],yticks=range(len(ids)))
        a.set_yticklabels([labels[len(labels)-len(ids)+j]['display_id'] for j in range(len(ids))],fontsize=5.8)
        a.set_xlabel('Within-parent fraction (%)',fontsize=5.8,labelpad=3);clean(a,True);a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
    return eligible.drop(columns='_order'),pd.DataFrame(labels)

def build6():
    coverage=load('S4a_sampling_coverage.tsv');pb=load('S4b_non_neuronal_pseudobulk_summary.tsv')
    counts=load('S4c_animal_lineage_counts.tsv');res=load('S4c_composition_results.tsv')
    sr=load('S4d_subcluster_results.tsv');sc=load('S4d_subcluster_counts.tsv')
    f=fig(510);letter(f,'a',3,3);letter(f,'b',245,3)
    order=['brainstem','cerebellum','hippocampus','hypothalamus','prefrontal_cortex','striatum']
    vals=coverage.pivot(index='analysis_label_v1_2_1',columns='tissue_or_region',values='minimum_cells_per_animal').reindex(index=STAGES,columns=order).to_numpy()
    assert vals.shape==(5,6) and (vals>=50).sum()==24
    a=axat(f,32,28,165,104);norm=LogNorm(vals.min(),vals.max());im=a.imshow(vals,aspect='auto',norm=norm,cmap='Greens')
    for y,x in np.ndindex(vals.shape):
        a.text(x,y,str(vals[y,x]),ha='center',va='center',fontsize=5.8,color='white' if norm(vals[y,x])>.62 else '#222222')
        if vals[y,x]<50:a.add_patch(Rectangle((x-.48,y-.48),.96,.96,fill=False,lw=.7,ls='--'))
    a.set_xticks(range(6),[ABBR[r] for r in order]);a.set_yticks(range(5),STAGES);blank(a)
    cb=f.colorbar(im,cax=axat(f,203,28,5,104),ticks=[20,100,500,2000]);cb.set_ticklabels(['20','100','500','2,000']);cb.ax.minorticks_off();cb.ax.tick_params(labelsize=5.5,length=1)
    txt(f,33,146,'Minimum cells per animal',fontsize=5.8)
    txt(f,33,158,'Dashed: fewer than 50 in an animal',fontsize=5.5,color='#666666')
    names=['Astrocyte','Bergmann glial cell','Ependymal cells','Homeostatic Microglia','Inflammatory-like microglia','Macrophage','Arterial EC','Capillary EC','Pericyte','SMC']+STAGES
    mat=pb.pivot(index='analysis_label_v1_2_1',columns='tissue_or_region',values='n_FDR10').reindex(index=names,columns=REGIONS).to_numpy()
    assert np.isfinite(mat).sum()==63 and np.nansum(mat)==10 and pb.n_arm_FDR10.sum()==0
    cmap=plt.get_cmap('Blues').copy();cmap.set_bad('#E0E0E0');b=axat(f,343,23,161,144)
    b.imshow(np.ma.masked_invalid(mat),aspect='auto',cmap=cmap,vmin=0,vmax=3)
    short={'Homeostatic Microglia':'Homeostatic MG','Inflammatory-like microglia':'Inflammatory-like MG'}
    b.set_yticks(range(len(names)),[short.get(s,s) for s in names],fontsize=5.8);b.set_xticks(range(6),[ABBR[r] for r in REGIONS]);blank(b)
    for y,x in np.ndindex(mat.shape):b.text(x,y,str(int(mat[y,x])) if np.isfinite(mat[y,x]) else '-',fontsize=5.8,ha='center',va='center',color='white' if mat[y,x]>=2 else '#222222')
    txt(f,263,185,'Within-context q < 0.10; gray/dash: ineligible',fontsize=5.5)
    letter(f,'c',3,202);n=animal_grid(f,(12,217,492,132),'Oligodendroglia',STAGES,REGIONS,[50,10,3,100,30],counts,res)
    animallegend(f,32,354);txt(f,260,359,'Within-lineage fraction (%)',fontsize=5.8)
    letter(f,'d',3,380)
    selected,mapping=stable_plots(f,[(101,397,143,72),(363,397,140,72)],'Oligodendroglia',sr,sc)
    assert n==30 and len(selected)==14
    for df,name in [(coverage,'sampling_coverage'),(pb,'pseudobulk_all63'),(counts,'animal_lineage_counts'),(res,'composition_results'),(selected,'subcluster_results'),(sc[sc.frozen_subcluster_v1_2_1.isin(selected.frozen_subcluster_v1_2_1)],'subcluster_animal_counts')]:export(df,f'S06_{name}.csv','Figure3/inputs; see input_read_log.json')
    checks['S6']={'eligible_expression_contexts':24,'pseudobulk_contexts_displayed':63,'within_context_calls':10,'armwide_calls':0,'composition_contexts':30,'subclusters':14,'no_models_refit':True}
    save(f,6)

def build7():
    registry=load('Figure4/S5_neuronal_marker_registry.tsv',T3);display=load('Figure4/S5_fixed_display_markers.tsv',T3);dot=load('Figure4/S5_marker_expression.tsv.gz',T3)
    import marker_plot_routines as m
    m.REGION_COLORS=COLORS
    f=fig(482)
    for i,r in enumerate(REGIONS):
        col,row=i%2,i//2;x=43+255*col;y=20+145*row
        letter(f,chr(97+i),4+255*col,3+145*row);a=axat(f,x,y,199,105)
        m.marker_region_axis(a,r,registry,display,dot,False)
        for loc in ['left','center','right']:a.set_title('',loc=loc)
        a.tick_params(labelsize=5.8,pad=2)
        for t in a.get_xticklabels():t.set_fontstyle('italic')
    cb=f.colorbar(plt.cm.ScalarMappable(norm=Normalize(-1.5,2.5),cmap=m.MARKER_CMAP),cax=axat(f,52,454,130,5),orientation='horizontal',ticks=[-1.5,0,2.5])
    cb.ax.tick_params(labelsize=5.5,length=1,pad=1);cb.set_label('Mean expression (within-region/gene z-score)',fontsize=5.5,labelpad=1)
    hs=[Line2D([],[],marker='o',ls='',ms=np.sqrt(m.marker_size(p)),mfc='#77B5A8',mec='#A8A8A8',mew=.28) for p in [.25,.5,.75]]
    f.legend(hs,['25%','50%','75%'],title='Nuclei expressing',loc='lower right',bbox_to_anchor=(.99,.006),ncol=3,frameon=False,fontsize=5.8,title_fontsize=5.8,columnspacing=1,handletextpad=.3)
    assert len(registry)==56 and registry.selected12.sum()==12
    for df,name in [(registry,'state_registry'),(display,'fixed_display_markers'),(dot,'complete_marker_expression')]:export(df,f'S07_{name}.csv',f'{T3}:Figure4/S5_*')
    checks['S7']={'contexts':56,'highlighted_contexts':12,'fixed_display_marker_rows':len(display),'marker_rows':len(dot),'original_marker_routine_reused':True}
    save(f,7)

def build8():
    burden=load('Brain119_Pseudobulk/neuronal_PB_56_context_summary.tsv',T3)
    pairs=load('Neuronal_similarity/Figure5D_pairwise_similarity_source_data.tsv.gz',T3);loao=load('Neuronal_similarity/LOAO_similarity_matrix_stability.tsv',T3)
    counts=load('Neuronal_composition/animal_lineage_counts.tsv',T6);res=load('Neuronal_composition/within_lineage_composition_all_contexts.tsv',T6)
    sr=load('Neuronal_composition/frozen_state_composition_all_contexts.tsv',T6);sc=load('Neuronal_composition/frozen_state_animal_counts.tsv',T6)
    ids=load('Neuronal_composition/Supplementary_Figure6c_display_identifiers.tsv',T6)
    nres=res[res.lineage=='Neurons'].copy();nres['_region']=nres.tissue_or_region.map({r:i for i,r in enumerate(REGIONS)})
    nres=nres.sort_values(['_region','display_label','analysis_label_v1_2_1']).reset_index(drop=True)
    nres['display_code']=[f"{ABBR[r.tissue_or_region]}-{i+1:02d}" for _,g in nres.groupby('_region',sort=True) for i,r in enumerate(g.itertuples())]
    nres=nres.merge(ids[['context','display_identifier','identifier_kind','complete_original_key']],on='context',how='left',validate='one_to_one')
    assert len(nres)==98 and nres.context.nunique()==98 and nres.eligible.sum()==97
    f=fig(550);letter(f,'a',3,3);letter(f,'b',275,3)
    a=axat(f,35,19,224,91)
    for j,region in enumerate(REGIONS):
        d=burden[burden.tissue_or_region==region].sort_values('mast_unit_id');ys=d.n_FDR10/d.n_tested*100;xs=j+np.linspace(-.16,.16,len(d))
        a.scatter(xs,ys,s=13,c='#55788A',edgecolor='white',lw=.3)
        for x,y,r in zip(xs,ys,d.itertuples()):
            if y>1:
                label_y={'M289':4.50,'M288':2.65,'M290':2.12,'M286':1.63}[r.mast_unit_id]
                a.annotate(r.mast_unit_id,(x,y),xytext=(.42,label_y),textcoords='data',fontsize=5.5,
                           arrowprops={'arrowstyle':'-','color':'#999999','lw':.35,'shrinkA':1,'shrinkB':2})
        a.text(j,.15,f'n={len(d)}',fontsize=5.5,ha='center',va='bottom',transform=a.get_xaxis_transform())
    a.set_xticks(range(6),[ABBR[r] for r in REGIONS]);a.set(ylim=(-.15,5),xlim=(-.5,5.5));a.set_ylabel('Genes at within-context q < 0.10 (%)',fontsize=5.8);clean(a);a.grid(axis='y',color='#EEEEEE',lw=.4)
    b=axat(f,325,19,173,91)
    arr=[pairs.loc[pairs.within_region==v,'composite'].to_numpy() for v in [False,True]]
    vp=b.violinplot(arr,positions=[0,1],widths=.60,showmeans=False,showmedians=False,showextrema=False)
    for body,c in zip(vp['bodies'],['#D0D3D5','#55585A']):body.set_facecolor(c);body.set_edgecolor('none');body.set_alpha(.92)
    for j,v in enumerate(arr):
        med=np.median(v);q1,q3=np.quantile(v,[.25,.75]);b.plot([j,j],[q1,q3],c='white' if j else '#222222',lw=1.2);b.plot([j-.11,j+.11],[med,med],c='#222222',lw=.8)
    b.set(ylim=(-.08,.88),xticks=[0,1],xticklabels=['Between regions','Within region']);b.set_ylabel('Composite response similarity',fontsize=5.8);clean(b)
    txt(f,329,124,'1,273 between-region; 267 within-region pairs',fontsize=5.5)
    letter(f,'c',3,142)
    animal_order=['GF_sn_1','GF_sn_2','GF_sn_3','SPF_sn_1','SPF_sn_2','SPF_sn_3']
    nc=counts[counts.lineage=='Neurons'].copy();actual=nc.canonical_animal_id.unique().tolist()
    animal_order=sorted(actual,key=lambda x:('SPF' in x,x))
    assert len(animal_order)==6 and len(nc)==98*6
    merged=nc.merge(nres[['tissue_or_region','analysis_label_v1_2_1','context','display_code']],on=['tissue_or_region','analysis_label_v1_2_1'],validate='many_to_one')
    fractions=merged.pivot(index='context',columns='canonical_animal_id',values='fraction').reindex(index=nres.context,columns=animal_order)*100
    assert fractions.shape==(98,6) and np.isfinite(fractions).all().all()
    for k,indexes in enumerate(np.array_split(np.arange(98),3)):
        x=42+k*169.5;y=163;rh=6.15;h=len(indexes)*rh;a=axat(f,x,y,103,h)
        v=fractions.iloc[indexes].to_numpy();im=a.imshow(np.ma.masked_less_equal(v,0),aspect='auto',cmap=FRAC,norm=LogNorm(.001,100))
        a.set_yticks(range(len(indexes)),nres.iloc[indexes].display_code,fontsize=5.8)
        for t,r in zip(a.get_yticklabels(),nres.iloc[indexes].itertuples()):t.set_color(COLORS[r.tissue_or_region])
        a.set_xticks(range(6),['GF1','GF2','GF3','SPF1','SPF2','SPF3'],rotation=90,fontsize=5.5);a.xaxis.tick_top();blank(a)
        for pos in np.arange(-.5,len(indexes),1):a.axhline(pos,color='white',lw=.15)
        a.axvline(2.5,color='white',lw=1)
        e=axat(f,x+107,y,13,h);ev=nres.iloc[indexes].log2FC_SPF_vs_GF.to_numpy().reshape(-1,1)
        ei=e.imshow(np.ma.masked_invalid(ev),aspect='auto',cmap=CMAP,vmin=-3,vmax=3);e.set_xticks([0],['FC'],fontsize=5.5);e.xaxis.tick_top();e.set_yticks([]);blank(e)
        for j,z in enumerate(ev[:,0]):
            if np.isfinite(z):e.text(0,j,f'{z:.1f}',ha='center',va='center',fontsize=5.5,color='#222222')
            else:e.add_patch(Rectangle((-.5,j-.5),1,1,facecolor='#EEEEEE',edgecolor='#AAAAAA',lw=.3,hatch='///'))
    c=f.colorbar(im,cax=axat(f,42,379,177,4),orientation='horizontal',ticks=[.001,.01,.1,1,10,100]);c.set_ticklabels(['0.001','0.01','0.1','1','10','100']);c.ax.minorticks_off();c.ax.tick_params(labelsize=5.5,length=1);c.set_label('Within-region neuronal fraction (%)',fontsize=5.5,labelpad=1)
    c=f.colorbar(ei,cax=axat(f,300,379,160,4),orientation='horizontal',ticks=[-3,0,3]);c.ax.tick_params(labelsize=5.5,length=1);c.set_label('FC: model log2(SPF/GF)',fontsize=5.5,labelpad=1)
    letter(f,'d',3,409)
    selected,mapping=stable_plots(f,[(77,426,167,85),(332,426,167,85)],'Neurons',sr,sc,short=True)
    animallegend(f,25,537)
    assert len(burden)==56 and len(pairs)==1540 and int(pairs.within_region.sum())==267 and len(selected)==22
    for df,name,src in [(burden,'expression_burden',T3),(pairs,'all_similarity_metrics',T3),(loao,'LOAO_matrix_stability',T3),(nres.drop(columns='_region'),'all98_state_name_map_and_effects',T6),(merged,'all98_individual_animal_fractions',T6),(selected,'all22_subcluster_results',T6),(mapping,'all22_subcluster_name_map',T6),(sc[sc.frozen_subcluster_v1_2_1.isin(selected.frozen_subcluster_v1_2_1)],'all22_subcluster_animal_fractions',T6)]:export(df,f'S08_{name}.csv',src)
    checks['S8']={'expression_contexts':56,'composition_contexts':98,'composition_tested':97,'low_coverage':1,'all_animal_records':len(merged),'subclusters':22,'within_region_pairs':267,'between_region_pairs':1273,'other_metrics_retained_in_csv':True,'display_codes_are_presentation_only':True}
    save(f,8)

def build9():
    counts=load('Figure5/composition/animal_lineage_counts.tsv',T3);res=load('Figure5/composition/within_lineage_composition_all_contexts.tsv',T3)
    sr=load('Figure5/composition/frozen_state_composition_all_contexts.tsv',T3);sc=load('Figure5/composition/frozen_state_animal_counts.tsv',T3)
    d=load('Figure5/SuppFigureS6D_Early_Hallmark_full_150_test_landscape.tsv',T3)
    f=fig(418);letter(f,'a',3,3);letter(f,'b',3,244);letter(f,'c',256,3)
    states=['Early enterocyte','Mature enterocyte','TA','Goblet','Enteroendocrine','Tuft']
    animal_grid(f,(3,20,245,190),'Epithelium',states,SEGMENTS,[100,70,25,20,2.5,2.5],counts,res)
    animallegend(f,7,216);txt(f,153,221,'Fraction (%)',fontsize=5.8)
    selected,mapping=stable_plots(f,[(125,267,123,92)],'Epithelium',sr,sc)
    ce=d[d.segment=='cecum'].set_index('pathway');sig=set(d.loc[d.FDR_global_150<.05,'pathway'])
    order=sorted(d.pathway.unique(),key=lambda p:(0 if p in sig else 1,-abs(float(ce.loc[p,'NES'])),p))
    values=d.pivot(index='pathway',columns='segment',values='NES').reindex(index=order,columns=SEGMENTS)
    q=d.pivot(index='pathway',columns='segment',values='FDR_global_150').reindex(index=order,columns=SEGMENTS)
    import gut_pathway_labels as m
    a=axat(f,406,33,95,325);im=a.imshow(values,aspect='auto',cmap=CMAP,vmin=-2.5,vmax=2.5)
    a.set_yticks(range(50),[m.clean_pathway(p) for p in order],fontsize=5.5)
    a.set_xticks(range(3),['Cecum','Colon','Ileum'],rotation=90,fontsize=5.8);a.xaxis.tick_top();blank(a)
    rr,cc=np.where(q.to_numpy()<.05);a.scatter(cc,rr,s=8,facecolor='none',edgecolor='#222222',lw=.5);a.axhline(38.5,c='#777777',lw=.5)
    c=f.colorbar(im,cax=axat(f,406,375,95,5),orientation='horizontal',ticks=[-2.5,0,2.5]);c.ax.tick_params(labelsize=5.5,length=1);c.set_label('NES (SPF - GF)',fontsize=5.8,labelpad=2)
    txt(f,274,401,'Circle: global FDR < 0.05 (55/150 tests)',fontsize=5.5)
    assert len(d)==150 and len(sig)==39 and (d.FDR_global_150<.05).sum()==55 and len(selected)==5
    for df,name in [(counts[counts.lineage=='Epithelium'],'animal_composition'),(res[res.lineage=='Epithelium'],'composition_results'),(selected,'subcluster_results'),(sc[sc.frozen_subcluster_v1_2_1.isin(selected.frozen_subcluster_v1_2_1)],'subcluster_animal_counts'),(d,'complete_Hallmark150')]:export(df,f'S09_{name}.csv',f'{T3}:Figure5')
    checks['S9']={'composition_contexts':18,'composition_tested':16,'low_coverage':2,'subclusters':5,'pathway_tests':150,'supported_tests':55,'supported_sets':39,'running_ES_curves_removed_only_from_display':True}
    save(f,9)

def build10():
    expression=load('Figure5/Figure4E1_cecum_Early_62_gene_animal_expression.tsv.gz',T3)
    context=load('Figure5/SuppFigureS6B_cecum_Early_62_gene_unit_context.tsv.gz',T3)
    trade=load('Figure5/Figure4B_transcriptome_wide_impact_source_data.tsv',T3)
    meta=expression.drop_duplicates('gene').sort_values('gene_order');genes=meta.gene.tolist();samples=['GF1','GF2','GF3','SPF1','SPF2','SPF3']
    z=expression.pivot(index='gene',columns='display_id',values='row_z').reindex(index=genes,columns=samples)
    units=list(trade.loc[trade.trade_status=='assessed',['tissue_or_region','analysis_label_v1_2_1']].itertuples(index=False,name=None))
    effect=context.pivot(index='gene',columns=['tissue_or_region','analysis_label_v1_2_1'],values='pseudobulk_effect_SPF_minus_GF').reindex(index=genes,columns=units)
    q=context.pivot(index='gene',columns=['tissue_or_region','analysis_label_v1_2_1'],values='pseudobulk_FDR').reindex(index=genes,columns=units)
    did=meta.formal_early_vs_goblet_DID.astype(str).str.lower().eq('true').to_numpy()
    assert z.shape==(62,6) and effect.shape==(62,10) and did.sum()==13
    assert np.isfinite(z).all().all() and np.isfinite(effect).all().all()
    assert np.allclose(context.pseudobulk_effect_SPF_minus_GF,-context.pseudobulk_log2FC_GF_vs_SPF)
    assert (meta.log2FC>0).sum()==44 and (meta.log2FC<0).sum()==18
    f=fig(525);letter(f,'a',3,3);letter(f,'b',264,3)
    a=axat(f,88,52,141,414);im=a.imshow(z,aspect='auto',cmap=CMAP,vmin=-2.5,vmax=2.5)
    a.set_yticks(range(62),genes,fontsize=6,fontstyle='italic');a.set_xticks(range(6),samples,rotation=90,fontsize=6);a.xaxis.tick_top();blank(a)
    for t,c in zip(a.get_xticklabels(),[GF]*3+[SPF]*3):t.set_color(c)
    a.axvline(2.5,color='white',lw=1)
    da=axat(f,236,52,15,414);da.scatter(np.zeros(did.sum()),np.flatnonzero(did),s=7,marker='s',c='#222222');da.set(xlim=(-.5,.5),ylim=(61.5,-.5),yticks=[],xticks=[0],xticklabels=['DID']);da.xaxis.tick_top();blank(da)
    b=axat(f,273,52,231,414);bi=b.imshow(effect,aspect='auto',cmap=CMAP,vmin=-4,vmax=4)
    short={'Early enterocyte':'Early','Mature enterocyte':'Mature','Goblet':'Goblet','TA':'TA'}
    b.set_xticks(range(10),[short[s] for _,s in units],rotation=90,fontsize=6);b.xaxis.tick_top();b.set_yticks([]);blank(b)
    for seg in SEGMENTS:
        positions=[i for i,(s,_) in enumerate(units) if s==seg];l,r=min(positions),max(positions)
        b.plot([l-.4,r+.4],[-4.8,-4.8],c=COLORS[seg],lw=2.5,clip_on=False)
        b.text((l+r)/2,-5.6,seg.title(),ha='center',fontsize=6.2,clip_on=False)
        if r<9:b.axvline(r+.5,color='white',lw=1)
    rr,cc=np.where(q.to_numpy()<.1);b.scatter(cc,rr,s=7,facecolor='none',edgecolor='#222222',lw=.45)
    for ax in [a,b,da]:ax.axhline(17.5,c='#777777',lw=.5);ax.set_ylim(61.5,-.5)
    c=f.colorbar(im,cax=axat(f,88,482,141,5),orientation='horizontal',ticks=[-2.5,0,2.5]);c.set_label('Per-gene z-score',fontsize=6,labelpad=2);c.ax.tick_params(labelsize=5.8,length=1)
    c=f.colorbar(bi,cax=axat(f,290,482,195,5),orientation='horizontal',ticks=[-4,0,4]);c.set_ticklabels(['-4 GF higher','0','+4 SPF higher']);c.set_label('Pseudobulk log2 effect (SPF - GF)',fontsize=6,labelpad=2);c.ax.tick_params(labelsize=5.8,length=1)
    txt(f,88,514,'Square: Early-vs-Goblet DID (13/62)',fontsize=5.5)
    txt(f,273,514,'Circle: pseudobulk FDR < 0.10',fontsize=5.5)
    for df,name in [(expression,'all62_animal_expression'),(context,'all62_context_effects'),(trade,'fixed_context_eligibility')]:export(df,f'S10_{name}.csv',f'{T3}:Figure5')
    checks['S10']={'genes':62,'animal_columns':6,'context_columns':10,'formal_DID_genes':13,'SPF_higher':44,'GF_higher':18,'selection_unchanged':True}
    save(f,10)


if __name__=='__main__':
    for render in (build6,build7,build8,build9,build10):
        render()
