import hashlib
from plot_paths import DATA, OUTPUT
import extended4_7 as m
DEST=WORK=OUTPUT
np,pd,plt,fitz=m.np,m.pd,m.plt,m.fitz
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

def letter(f,s,x,y):m.txt(f,x,y,s,fontsize=8,weight='bold')
def save(fig,number):
    path=DEST/f'Extended_Data_Figure_{number:02}.pdf'
    fig.savefig(path,dpi=600,metadata={'CreationDate':None,'ModDate':None});plt.close(fig)
    return path

def ed7():
    counts=m.load('Figure5/composition/animal_lineage_counts.tsv',m.T3)
    res=m.load('Figure5/composition/within_lineage_composition_all_contexts.tsv',m.T3)
    sr=m.load('Figure5/composition/frozen_state_composition_all_contexts.tsv',m.T3)
    sc=m.load('Figure5/composition/frozen_state_animal_counts.tsv',m.T3)
    hall=m.load('Figure5/SuppFigureS6D_Early_Hallmark_full_150_test_landscape.tsv',m.T3)
    expression=m.load('Figure5/Figure4E1_cecum_Early_62_gene_animal_expression.tsv.gz',m.T3)
    context=m.load('Figure5/SuppFigureS6B_cecum_Early_62_gene_unit_context.tsv.gz',m.T3)
    trade=m.load('Figure5/Figure4B_transcriptome_wide_impact_source_data.tsv',m.T3)
    meta=expression.drop_duplicates('gene').sort_values('gene_order');genes=meta.gene.tolist()
    samples=['GF1','GF2','GF3','SPF1','SPF2','SPF3']
    z=expression.pivot(index='gene',columns='display_id',values='row_z').reindex(index=genes,columns=samples)
    units=list(trade.loc[trade.trade_status=='assessed',['tissue_or_region','analysis_label_v1_2_1']].itertuples(index=False,name=None))
    effect=context.pivot(index='gene',columns=['tissue_or_region','analysis_label_v1_2_1'],values='pseudobulk_effect_SPF_minus_GF').reindex(index=genes,columns=units)
    q=context.pivot(index='gene',columns=['tissue_or_region','analysis_label_v1_2_1'],values='pseudobulk_FDR').reindex(index=genes,columns=units)
    did=meta.formal_early_vs_goblet_DID.astype(str).str.lower().eq('true').to_numpy()
    ce=hall[hall.segment=='cecum'].set_index('pathway');sig=set(hall.loc[hall.FDR_global_150<.05,'pathway'])
    order=sorted(hall.pathway.unique(),key=lambda p:(0 if p in sig else 1,-abs(float(ce.loc[p,'NES'])),p))
    hv=hall.pivot(index='pathway',columns='segment',values='NES').reindex(index=order,columns=m.SEGMENTS)
    hq=hall.pivot(index='pathway',columns='segment',values='FDR_global_150').reindex(index=order,columns=m.SEGMENTS)
    import gut_pathway_labels as gut
    f=m.fig(700)
    letter(f,'a',3,3);letter(f,'b',301,3)
    states=['Early enterocyte','Mature enterocyte','TA','Goblet','Enteroendocrine','Tuft']
    m.animal_grid(f,(3,19,278,184),'Epithelium',states,m.SEGMENTS,[100,70,25,20,2.5,2.5],counts,res)
    selected,_=m.stable_plots(f,[(420,41,83,128)],'Epithelium',sr,sc)
    m.animallegend(f,3,206);m.txt(f,194,211,'Fraction (%)',fontsize=5.8)
    # Same encodings and row orders; narrower axes free space for three complete matrices.
    letter(f,'c',3,244);letter(f,'d',224,244);letter(f,'e',357,244)
    a=m.axat(f,147,281,64,325);hi=a.imshow(hv,aspect='auto',cmap=m.CMAP,vmin=-2.5,vmax=2.5)
    a.set_yticks(range(50),[gut.clean_pathway(p) for p in order],fontsize=5.5)
    a.set_xticks(range(3),['Cecum','Colon','Ileum'],rotation=90,fontsize=5.8);a.xaxis.tick_top();m.blank(a)
    rr,cc=np.where(hq.to_numpy()<.05);a.scatter(cc,rr,s=8,facecolor='none',edgecolor='#222222',lw=.5);a.axhline(38.5,c='#777777',lw=.5)
    cb=f.colorbar(hi,cax=m.axat(f,147,620,64,5),orientation='horizontal',ticks=[-2.5,0,2.5]);cb.ax.tick_params(labelsize=5.5,length=1);cb.set_label('NES (SPF - GF)',fontsize=5.8,labelpad=2)
    m.txt(f,13,659,'Circle: global FDR < 0.05',fontsize=5.5);m.txt(f,13,669,'55/150 tests; all 50 pathways shown',fontsize=5.5)
    a=m.axat(f,282,281,59,372);im=a.imshow(z,aspect='auto',cmap=m.CMAP,vmin=-2.5,vmax=2.5)
    a.set_yticks(range(62),genes,fontsize=5.5,fontstyle='italic');a.set_xticks(range(6),samples,rotation=90,fontsize=6);a.xaxis.tick_top();m.blank(a)
    for t,c in zip(a.get_xticklabels(),[m.GF]*3+[m.SPF]*3):t.set_color(c)
    a.axvline(2.5,color='white',lw=1)
    da=m.axat(f,344,281,10,372);da.scatter(np.zeros(did.sum()),np.flatnonzero(did),s=7,marker='s',c='#222222')
    da.set(xlim=(-.5,.5),ylim=(61.5,-.5),yticks=[],xticks=[0],xticklabels=['DID']);da.xaxis.tick_top();m.blank(da)
    b=m.axat(f,365,281,139,372);bi=b.imshow(effect,aspect='auto',cmap=m.CMAP,vmin=-4,vmax=4)
    short={'Early enterocyte':'Early','Mature enterocyte':'Mature','Goblet':'Goblet','TA':'TA'}
    b.set_xticks(range(10),[short[s] for _,s in units],rotation=90,fontsize=6);b.xaxis.tick_top();b.set_yticks([]);m.blank(b)
    for seg in m.SEGMENTS:
        pos=[i for i,(s,_) in enumerate(units) if s==seg];l,r=min(pos),max(pos)
        b.plot([l-.4,r+.4],[-4.8,-4.8],c=m.COLORS[seg],lw=2.5,clip_on=False)
        b.text((l+r)/2,-5.6,seg.title(),ha='center',fontsize=6.2,clip_on=False)
        if r<9:b.axvline(r+.5,color='white',lw=1)
    rr,cc=np.where(q.to_numpy()<.1);b.scatter(cc,rr,s=7,facecolor='none',edgecolor='#222222',lw=.45)
    for a in (a,b,da):a.axhline(17.5,c='#777777',lw=.5);a.set_ylim(61.5,-.5)
    cb=f.colorbar(im,cax=m.axat(f,282,665,59,5),orientation='horizontal',ticks=[-2.5,0,2.5]);cb.ax.tick_params(labelsize=5.8,length=1);cb.set_label('Per-gene z-score',fontsize=6,labelpad=2)
    cb=f.colorbar(bi,cax=m.axat(f,368,665,120,5),orientation='horizontal',ticks=[-4,0,4]);cb.set_ticklabels(['-4 GF higher','0','+4 SPF higher']);cb.ax.tick_params(labelsize=5.8,length=1);cb.set_label('Pseudobulk log2 effect (SPF - GF)',fontsize=5.5,labelpad=2)
    m.txt(f,303,203,'Square: Early-vs-Goblet DID (13/62)',fontsize=5.5)
    m.txt(f,303,215,'Circle: pseudobulk FDR < 0.10',fontsize=5.5)
    assert z.shape==(62,6) and effect.shape==(62,10) and did.sum()==13 and len(selected)==5
    assert len(hall)==150 and len(sig)==39 and (hall.FDR_global_150<.05).sum()==55
    assert np.isfinite(z).all().all() and np.isfinite(effect).all().all()
    assert (meta.log2FC>0).sum()==44 and (meta.log2FC<0).sum()==18
    return save(f,7),{'all_genes':62,'animal_columns':6,'context_columns':10,'DID_genes':13,'GF_higher':18,'SPF_higher':44,'all_Hallmark_tests':150,'all_Hallmark_sets':50,'significant_Hallmark_tests':55,'subclusters':5,'animal_composition_contexts':18}

def ed8():
    def read(member):
        return pd.read_csv(DATA/member,sep='\t')
    ret=read('Figure6/panels/Supplementary_Figure9a_feature_retention.tsv')
    rec=read('Figure6/panels/Supplementary_Figure9b_counts.tsv')
    can=read('Figure6/panels/Supplementary_Figure9c_candidates.tsv')
    f=m.fig(202);letter(f,'a',4,3);letter(f,'b',271,3);letter(f,'c',4,104)
    a=m.axat(f,122,16,126,49)
    labels=['Quantified features','Level 1/2 annotation','Within-batch QC retained','Supported in >=1 compartment']
    a.barh(range(4),ret.feature_count,color='#555555',height=.60);a.set_yticks(range(4),labels,fontsize=5.5);a.invert_yaxis();a.set_xlim(0,2600)
    for i,v in enumerate(ret.feature_count):a.text(v+38,i,f'{v:,}',va='center',fontsize=5.7,fontweight='bold')
    a.set_xticks([0,1000,2000],['0','1,000','2,000']);a.set_xlabel('Features retained',fontsize=6);a.tick_params(axis='y',length=0);m.clean(a)
    a=m.axat(f,313,16,185,49);bottom=np.zeros(8)
    for direction,color in [('SPF higher',m.SPF),('Mixed','#aaaaaa'),('GF higher',m.GF)]:
        vals=rec[rec.direction.eq(direction)].set_index('supported_compartments').feature_count.reindex(range(1,9),fill_value=0).to_numpy()
        a.bar(range(1,9),vals,bottom=bottom,width=.76,color=color,edgecolor='white',linewidth=.3);bottom+=vals
    for i,v in enumerate(bottom):a.text(i+1,v+4,str(int(v)),ha='center',fontsize=5.7,fontweight='bold')
    a.set_ylim(0,355);a.set_xticks(range(1,9));a.set_ylabel('Feature count',fontsize=6);a.set_xlabel('Supported compartments',fontsize=6);m.clean(a)
    f.legend(handles=[Patch(fc=m.GF,label='GF higher'),Patch(fc='#aaaaaa',label='Mixed'),Patch(fc=m.SPF,label='SPF higher')],loc='upper center',bbox_to_anchor=(.80,.565),ncol=3,frameon=False,fontsize=5.6,handlelength=1,columnspacing=1.4,borderpad=0)
    a=m.axat(f,55,116,443,47)
    colors={'Feces + plasma':'#8d8d8d','Feces only':'#c3c3c3','Plasma only':'#B98ACA'}
    rng=np.random.default_rng(20261021);can['_x']=can.supported_comparisons+rng.uniform(-.085,.085,len(can));can['_y']=can.supported_brain_regions+rng.uniform(-.07,.07,len(can))
    for _,r in can.iterrows():a.scatter(r['_x'],r['_y'],s=11,marker='^' if r.response_direction=='GF-higher' else 'o',facecolors='none',edgecolors=colors[r.source_class],linewidths=.4)
    for key,label,dx in [('DPA_outline','DPA',-.35),('unresolved_C27_cross','C27',.38)]:
        z=can[can.display_highlight.eq(key)]
        if key=='unresolved_C27_cross' and z.empty:z=can[can.metabolite.str.contains('7alpha',na=False)]
        assert len(z)==1;r=z.iloc[0]
        a.scatter(r['_x'],r['_y'],s=29,marker='o' if key=='DPA_outline' else 'x',facecolors='none' if key=='DPA_outline' else '#222222',edgecolors='#222222',linewidths=.7,zorder=4)
        a.annotate(label,(r['_x'],r['_y']),xytext=(r['_x']+dx,6.55),fontsize=6,ha='center',arrowprops={'arrowstyle':'-','lw':.45,'color':'#333333'})
    a.axvline(7.5,color='#aaaaaa',lw=.55,ls=(0,(4,3)));a.axhline(5.5,color='#aaaaaa',lw=.55,ls=(0,(4,3)))
    a.set_xlim(2.5,8.65);a.set_ylim(1.7,6.75);a.set_xticks(range(3,9));a.set_yticks(range(2,7));a.set_xlabel('Supported compartments',fontsize=6);a.set_ylabel('Supported brain regions',fontsize=6);a.grid(color='#e7e7e7',lw=.4);a.set_axisbelow(True);m.clean(a)
    hs=[Line2D([],[],marker='o',ls='',ms=3,color=c,label=l) for l,c in colors.items()]+[Line2D([],[],marker='^',ls='',ms=3,mfc='none',color='#777777',label='GF-higher'),Line2D([],[],marker='o',ls='',ms=3,mfc='none',color='#777777',label='SPF-higher')]
    f.legend(handles=hs,loc='lower center',bbox_to_anchor=(.55,.004),ncol=5,frameon=False,fontsize=5.6,handletextpad=.5,columnspacing=1.4,borderpad=0)
    top=WORK/'ED8_abc.pdf';f.savefig(top,dpi=600,metadata={'CreationDate':None,'ModDate':None});plt.close(f)
    bottom=fitz.open(OUTPUT.parent/'extended8/ED8d-e.pdf');page=bottom[0]
    renamed=[]
    for block in page.get_text('dict')['blocks']:
        for line in block.get('lines',[]):
            for s in line['spans']:
                if s['text'] in ['a','b'] and abs(s['size']-8)<.01:
                    rect=fitz.Rect(s['bbox']);page.add_redact_annot(rect,fill=False);renamed.append({'old':s['text'],'new':{'a':'d','b':'e'}[s['text']],'rect':list(rect),'origin':s['origin']})
    assert len(renamed)==2;page.apply_redactions(images=0,graphics=0)
    for r in renamed:page.insert_text(r['origin'],r['new'],fontname='hebo',fontsize=8)
    out=fitz.open();p=out.new_page(width=m.W,height=202+page.rect.height)
    with fitz.open(top) as t:p.show_pdf_page(fitz.Rect(0,0,m.W,202),t,0)
    p.show_pdf_page(fitz.Rect(0,202,m.W,202+page.rect.height),bottom,0)
    path=DEST/'Extended_Data_Figure_08.pdf';out.save(path,garbage=4,deflate=True);out.close();bottom.close()
    assert len(can)==108 and int(rec.feature_count.sum())==907
    return path,{'retention_counts':ret.feature_count.tolist(),'candidate_count':len(can),'recurrence_total':907,'jitter_seed':20261021,'S12_vector_scale':1.0,'S12_vertical_translation_pt':202,'S12_renamed_letters':renamed,'all_pathways':57,'all_RNA_states':25}


ed7()
ed8()
