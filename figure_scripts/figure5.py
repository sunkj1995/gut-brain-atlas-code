"""Figure 5 from the frozen plotting tables; no statistical fits or FDR updates.

Draw calls and encodings follow the original epithelial panel builders. The final
legacy figure was flattened to one raster; this file restores its a-g geometry.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm
from matplotlib.patches import Rectangle, FancyBboxPatch
from matplotlib.lines import Line2D

SEGMENTS=['cecum','colon','ileum']
COLORS={'cecum':'#86B857','colon':'#B98B1D','ileum':'#2A9D62'}
STATES=['Early enterocyte','Mature enterocyte','Goblet','TA','Enteroendocrine','Tuft']
STATE_COLORS=dict(zip(STATES,['#4D4D4D','#59A14F','#A64D79','#7B6FD0','#2A9D8F','#B08D57']))
SHORT=dict(zip(STATES,['Early ent.','Mature ent.','Goblet','TA','EEC','Tuft']))
GF,SPF='#0072B2','#D55E00'
CMAP=LinearSegmentedColormap.from_list('effect',[GF,'#F7F7F7',SPF])
GRAY=LinearSegmentedColormap.from_list('marker',['#F4F4F4','#A0A0A0','#202020'])

def read(source,name): return pd.read_csv(source/name,sep='\t')
def yes(s): return s if s.dtype==bool else s.astype(str).str.lower().eq('true')
def fdr(q): return '<0.001' if q<.001 else f'{q:.3f}'
def clean(ax):
    ax.tick_params(length=0,pad=1)
    for spine in ax.spines.values(): spine.set_visible(False)

def build(source,output):
    mpl.rcParams.update({'font.family':'Arial','font.size':5.5,'pdf.fonttype':42,
        'axes.linewidth':.45,'axes.labelsize':5.5,'xtick.labelsize':5.2,'ytick.labelsize':5.2,
        'axes.titleweight':'normal','savefig.facecolor':'white'})
    fig=plt.figure(figsize=(510.23622/72,731.8225/72),facecolor='white')
    for letter,x,y in [('a',.013,.995),('b',.013,.849),('c',.013,.596),('d',.537,.596),
                         ('e',.013,.414),('f',.576,.414),('g',.013,.255)]:
        fig.text(x,y,letter,fontsize=10,weight='bold',va='top',color='black')
    points=read(source,'gut_epithelial_frozen_umap_v1_2_1.tsv.gz')
    ti=read(source,'Figure4B_transcriptome_wide_impact_source_data.tsv')
    assessed=ti[ti.trade_status.eq('assessed')].copy()
    assert len(points)==87987 and len(assessed)==10 and len(ti)==18
    # a: exact condition-blind coordinates and original deterministic priority calls.
    for left,segment in zip([.065,.355,.645],SEGMENTS):
        ax=fig.add_axes([left,.864,.23,.124]); subset=points[points.tissue_or_region.eq(segment)]
        for state in STATES:
            z=subset[subset.analysis_label_v1_2_1.eq(state)]
            ax.scatter(z.UMAP_1,z.UMAP_2,s=.22,alpha=.42,linewidth=0,color=STATE_COLORS[state],rasterized=True)
        priority=assessed[assessed.tissue_or_region.eq(segment)].sort_values('log10_ti_display',ascending=False).head(2)
        xmin,xmax=subset.UMAP_1.min(),subset.UMAP_1.max(); ymin,ymax=subset.UMAP_2.min(),subset.UMAP_2.max()
        callouts=[]
        for rank,row in enumerate(priority.itertuples(),1):
            cloud=subset[subset.analysis_label_v1_2_1.eq(row.analysis_label_v1_2_1)]
            cx,cy=cloud[['UMAP_1','UMAP_2']].median()
            callouts.append((rank,row,cx,cy,(cx-xmin)/(xmax-xmin),(cy-ymin)/(ymax-ymin)))
        positions=[((.01,.91),'left','top'),((.99,.08),'right','bottom')]
        score=lambda pos:sum((c[4]-p[0][0])**2+(c[5]-p[0][1])**2 for c,p in zip(callouts,pos))
        if score(positions[::-1])<score(positions): positions.reverse()
        for (rank,row,cx,cy,_,_),(xy,ha,va) in zip(callouts,positions):
            ax.annotate(f'#{rank} | {SHORT[row.analysis_label_v1_2_1]}',xy=(cx,cy),xytext=xy,
                textcoords='axes fraction',ha=ha,va=va,fontsize=5.1,
                arrowprops={'arrowstyle':'-','color':'#555555','lw':.3},
                bbox={'boxstyle':'square,pad=.08','facecolor':'white','edgecolor':'#D0D0D0','linewidth':.25,'alpha':.92})
        ax.set_title(f'{segment.title()} | {len(subset):,}',fontsize=5.5,pad=1)
        ax.set_xticks([]);ax.set_yticks([]);clean(ax);ax.set_aspect('equal',adjustable='datalim')
    handles=[Line2D([],[],marker='o',linestyle='',markersize=4,color=STATE_COLORS[s],label=s) for s in STATES]
    fig.legend(handles,STATES,frameon=False,ncol=1,loc='upper left',bbox_to_anchor=(.818,.983),fontsize=5.2,
        handletextpad=.3,labelspacing=.6,borderaxespad=0)
    # b: the full two-marker-per-state identity panel, using frozen scaled means.
    dot=read(source,'SuppFigureS4B_marker_dotplot_source_data.tsv')
    registry=read(source,'SuppFigureS4B_marker_registry.tsv')
    for left,segment in zip([.114,.405,.696],SEGMENTS):
        ax=fig.add_axes([left,.636,.161,.206])
        reg=registry[registry.tissue_or_region.eq(segment)].sort_values('marker_order')
        genes=reg.gene.tolist(); owner=reg.set_index('gene').analysis_label_v1_2_1.to_dict()
        gene_y={g:len(genes)-1-i for i,g in enumerate(genes)}
        z=dot[dot.tissue_or_region.eq(segment)].copy()
        for state in STATES:
            ys=[gene_y[g] for g in genes if owner[g]==state]
            ax.axhspan(min(ys)-.5,max(ys)+.5,color=STATE_COLORS[state],alpha=.035,zorder=0)
        ax.scatter(z.analysis_label_v1_2_1.map(dict(zip(STATES,range(6)))),z.gene.map(gene_y),
            s=(3+48*z.pct_expressed)*.48,c=z.scaled_avg_expression_clipped,cmap=GRAY,norm=Normalize(-2,2),
            edgecolor='white',linewidth=.25,zorder=3)
        for xx in range(6): ax.axvline(xx,color='#E8E8E8',lw=.35,zorder=0)
        for yy in range(12):ax.axhline(yy,color='#EEEEEE',lw=.3,zorder=0)
        for yy in [1.5,3.5,5.5,7.5,9.5]:ax.axhline(yy,color='#C8C8C8',lw=.55,zorder=1)
        ax.set(xlim=(-.55,5.55),ylim=(-.55,11.55))
        ax.set_xticks(range(6),[SHORT[s] for s in STATES],rotation=52,ha='right')
        ax.set_yticks([gene_y[g] for g in genes],genes,fontsize=5.4,fontstyle='italic')
        ax.set_title(segment.title(),fontsize=5.5,pad=3);clean(ax)
    cax=fig.add_axes([.869,.729,.014,.087]);cb=fig.colorbar(mpl.cm.ScalarMappable(norm=Normalize(-2,2),cmap=GRAY),cax=cax)
    cb.set_ticks([-2,0,2]);cb.set_label('Scaled average\nexpression',fontsize=5,labelpad=2);cb.ax.tick_params(length=1.5,labelsize=4.8);cb.outline.set_linewidth(.35)
    sizeax=fig.add_axes([.854,.633,.10,.068]);sizeax.axis('off');sizeax.set(xlim=(0,1),ylim=(0,1))
    sizeax.text(0,1,'% expressing',fontsize=5.2)
    for yy,pct in zip([.78,.48,.18],[.1,.5,.9]):
        sizeax.scatter(.17,yy,s=(3+48*pct)*.48,color='#707070',edgecolor='white',lw=.25)
        sizeax.text(.43,yy,str(int(pct*100)),fontsize=5.1,va='center')
    # c: ten assessed TRADE units; no substitute estimates for eight unassessed units.
    order=assessed.assign(seg=assessed.tissue_or_region.map(dict(zip(SEGMENTS,range(3))))).sort_values(['seg','log10_ti_display'],ascending=[True,False])
    ax=fig.add_axes([.18,.449,.312,.131]); yy=np.arange(10)[::-1]
    for i,row in enumerate(order.itertuples()):
        ax.scatter(row.log10_ti_display,yy[i],s=16,color=COLORS[row.tissue_or_region],edgecolor='white',lw=.35)
        if row.within_segment_TI_leader:ax.scatter(row.log10_ti_display,yy[i],s=46,facecolors='none',edgecolors=COLORS[row.tissue_or_region],lw=.8)
    ax.set_yticks(yy,[f'{dict(cecum="CEC",colon="COL",ileum="ILE")[r.tissue_or_region]} | {r.analysis_label_v1_2_1}' for r in order.itertuples()],fontsize=5.3)
    ax.set(xlim=(-3.1,-.32),ylim=(-.65,9.65),xlabel='TRADE transcriptome-wide impact, log10(TI)')
    ax.set_xticks([-3,-2.5,-2,-1.5,-1,-.5]);ax.axhline(6.5,color='#D9D9D9',lw=.5);ax.axhline(3.5,color='#D9D9D9',lw=.5)
    ax.spines[['top','right']].set_visible(False);ax.tick_params(length=1.8,width=.4,pad=1)
    # d: all original pairwise correlations and all 45 off-diagonal pairs.
    sim=read(source,'Figure4D_pairwise_pseudobulk_similarity.tsv')
    units=list(dict.fromkeys(zip(sim.row_state,sim.row_segment)))
    rank={'Early enterocyte':0,'Goblet':1,'TA':2,'Mature enterocyte':3}
    units.sort(key=lambda u:(SEGMENTS.index(u[1]),rank[u[0]]))
    lookup=sim.set_index(['row_state','row_segment','column_state','column_segment']).spearman_rho
    corr=np.array([[lookup.loc[a[0],a[1],b[0],b[1]] for b in units] for a in units])
    ax=fig.add_axes([.575,.447,.18,.125]);cmap=LinearSegmentedColormap.from_list('similarity',['#4D6D91','#F7F7F5','#C1843E'])
    ax.pcolormesh(np.arange(11)-.5,np.arange(11)-.5,np.ma.masked_where(np.eye(10,dtype=bool),corr),
        cmap=cmap,norm=TwoSlopeNorm(vmin=-.75,vcenter=0,vmax=.75),edgecolors='white',lw=.45)
    ax.set(xlim=(-.5,9.5),ylim=(9.5,-.5));short={'Early enterocyte':'Early','Mature enterocyte':'Mature','Goblet':'Goblet','TA':'TA'}
    ax.set_xticks(range(10),[short[s] for s,_ in units],rotation=48,ha='right',fontsize=5.1)
    ax.set_yticks(range(10),[short[s] for s,_ in units],fontsize=5.1);clean(ax)
    for segment in SEGMENTS:
        positions=[i for i,u in enumerate(units) if u[1]==segment];left,right=min(positions),max(positions)
        ax.plot([left-.5,right+.5],[-1,-1],c=COLORS[segment],lw=2.2,clip_on=False)
        ax.plot([-2.8,-2.8],[left-.5,right+.5],c=COLORS[segment],lw=1.2,clip_on=False)
        ax.text((left+right)/2,-1.3,segment.title(),fontsize=5,ha='center',va='bottom')
    cax=fig.add_axes([.758,.447,.008,.125]);cb=fig.colorbar(mpl.cm.ScalarMappable(norm=TwoSlopeNorm(vmin=-.75,vcenter=0,vmax=.75),cmap=cmap),cax=cax)
    cb.set_ticks([-.75,0,.75]);cb.ax.tick_params(labelsize=4.6,length=1);cb.outline.set_linewidth(.3)
    cb.ax.yaxis.set_label_coords(4,.5)
    within=[];between=[]
    for i in range(10):
        for j in range(i+1,10):(within if units[i][1]==units[j][1] else between).append(corr[i,j])
    ax=fig.add_axes([.839,.455,.15,.10]);vals=[between,within]
    for body,color in zip(ax.violinplot(vals,positions=[0,1],widths=.78,showextrema=False)['bodies'],['#C9CDD0','#5F6366']):
        body.set(facecolor=color,edgecolor='none',alpha=.95)
    for xx,v in enumerate(vals):
        q1,med,q3=np.percentile(v,[25,50,75]);ax.vlines(xx,q1,q3,color='white',lw=2.3);ax.hlines(med,xx-.18,xx+.18,color='#202124',lw=.7)
        ax.text(xx,.79,f'{med:.2f}',ha='center',fontsize=5)
    ax.set(xlim=(-.55,1.55),ylim=(-.13,.84));ax.set_ylabel('')
    ax.yaxis.set_label_coords(-.12,.5)
    ax.set_xticks([0,1],['Between\nsegments','Within\nsegment']);ax.set_yticks([0,.2,.4,.6,.8]);ax.axhline(0,color='#E3E6E8',lw=.4)
    ax.spines[['top','right']].set_visible(False);ax.tick_params(length=1,pad=1);ax.set_title('Response similarity',fontsize=5.5,pad=3)
    # e: 54 frozen model effects; the two q columns and DID outlines are original.
    mat=read(source,'Figure4D_formal_condition_state_effect_matrix_source.tsv')
    genes=['Krt7','Gsdme','S100a13','Plaat3','Gstt2','Glul'];assert len(mat)==54
    ax=fig.add_axes([.09,.274,.255,.109]);
    for i,segment in enumerate(SEGMENTS): ax.axvspan(i*3-.5,i*3+2.5,color=COLORS[segment],alpha=.045,lw=0)
    for row in mat.itertuples():
        ax.scatter(row.segment_order*3+row.state_order,row.gene_order,s=25,c=[CMAP(Normalize(-4,4)(row.log2FC))],
            edgecolors='#111111' if row.formal_reference_DID else '#AEB4B9',lw=.85 if row.formal_reference_DID else .35,zorder=3)
    for yy in np.arange(-.5,6):ax.axhline(yy,color='#DDE1E4',lw=.3)
    for xx in [2.5,5.5]:ax.axvline(xx,color='#B9C0C5',lw=.5)
    ax.set(xlim=(-.5,8.5),ylim=(5.5,-.5));ax.set_yticks(range(6),genes,fontsize=5.8,fontstyle='italic');ax.set_xticks(range(9),['Early','Gob','TA']*3,fontsize=4.2);ax.xaxis.tick_top();clean(ax)
    for i,seg in enumerate(SEGMENTS):
        ax.plot([i*3-.5,i*3+2.5],[-1.5,-1.5],c=COLORS[seg],lw=1.8,clip_on=False);ax.text(i*3+1,-1.7,seg.title(),ha='center',va='bottom',fontsize=5)
    ax.axhline(1.5,color='#7F878D',lw=.6)
    # The two global test columns retain the interaction definitions.

    annotations=mat.drop_duplicates('gene').set_index('gene')
    for xpos,column,label in [(.36,'primary_FDR_frozen','Condition x state 6-df FDR'),(.435,'triple_FDR_frozen','Segment modulation 4-df FDR')]:
        axis=fig.add_axes([xpos,.274,.036,.109]);axis.set_facecolor('#F7F8F9')
        for i,g in enumerate(genes):axis.text(.5,i,fdr(annotations.loc[g,column]),ha='center',va='center',fontsize=5.4,color='#202124' if annotations.loc[g,column]<.05 else '#8B9196')
        axis.set(xlim=(0,1),ylim=(5.5,-.5));axis.set_xticks([]);axis.set_yticks([])
        for spine in axis.spines.values():spine.set_visible(False)
        axis.text(-.35,2.5,label,rotation=90,ha='center',va='center',fontsize=4.8)
    cax=fig.add_axes([.491,.276,.009,.10]);cb=fig.colorbar(mpl.cm.ScalarMappable(norm=Normalize(-4,4),cmap=CMAP),cax=cax)
    cb.set_ticks([-4,0,4],labels=['-4','0','+4']);cb.ax.tick_params(labelsize=4.7,length=1);cb.outline.set_linewidth(.3)
    cax.text(.5,1.06,'SPF higher',transform=cax.transAxes,ha='center',fontsize=5);cax.text(.5,-.08,'GF higher',transform=cax.transAxes,ha='center',fontsize=5)
    cax.set_ylabel('SPF - GF log2 fold change',fontsize=4.8,labelpad=1)
    fig.text(.034,.263,'○ SPF - GF effect differs from Goblet (DID; global FDR < 0.05)',fontsize=5.4)
    # f: five displayed Hallmark rows retain the global family of 150 tests.
    hall=read(source,'Figure4E3_cecum_Early_Hallmark_ranked_GSEA_display.tsv').sort_values('NES',ascending=False)
    assert len(hall)==5 and hall.FDR_global_150.lt(.05).all()
    names=['Adipogenesis','Oxidative phosphorylation','Fatty-acid metabolism','Estrogen response, late','Apoptosis']
    ax=fig.add_axes([.699,.28,.186,.117]);ax.axvspan(-2.25,0,color='#F4F8FB');ax.axvspan(0,2.25,color='#FDF6F1')
    for i,row in enumerate(hall.itertuples()):ax.plot([0,row.NES],[i,i],color=SPF,lw=1.3);ax.scatter(row.NES,i,s=21,color=SPF,zorder=3)
    ax.set(xlim=(-2.25,2.25),ylim=(4.9,-.6));ax.set_yticks(range(5),names,fontsize=5.4)
    ax.set_xticks([-2,-1,0,1,2]);ax.set_xlabel('Normalized enrichment score (SPF - GF ranking)',fontsize=5.2,labelpad=1);clean(ax)
    ax.grid(axis='x',color='#DDE1E4',lw=.4);ax.set_axisbelow(True)
    ax.text(-1.1,-.8,'GF-enriched',fontsize=5.2,ha='center');ax.text(1.1,-.8,'SPF-enriched',fontsize=5.2,ha='center')
    for i,row in enumerate(hall.itertuples()):
        ax.text(2.95,i,f'{row.NES:.2f}',ha='center',va='center',fontsize=5.5);ax.text(4.05,i,fdr(row.FDR_global_150),ha='center',va='center',fontsize=5.5,weight='bold')
    ax.text(2.95,-.8,'NES',ha='center',fontsize=5.2);ax.text(4.05,-.8,'BH FDR',ha='center',fontsize=5.2)
    # g: all six registered IDs for each frozen exemplar, means, effects and CIs.
    expr=read(source,'Figure4F_cecum_Early_leading_edge_animal_evidence_source.tsv')
    assert len(expr)==24 and expr.groupby(['gene','condition']).size().eq(3).all()
    subtitle={'Plaat3':'Late estrogen response','Por':'Adipogenesis / OXPHOS','Hadhb':'OXPHOS / Fatty-acid metabolism','Dap':'Apoptosis'}
    for gene,(left,bottom) in zip(['Plaat3','Por','Hadhb','Dap'],[(.06,.126),(.54,.126),(.06,.005),(.54,.005)]):
        rows=expr[expr.gene.eq(gene)];meta=rows.iloc[0]
        fig.patches.append(FancyBboxPatch((left,bottom),.425,.118,boxstyle='round,pad=.001,rounding_size=.006',transform=fig.transFigure,fc='white',ec='#ECEEF0',lw=.45,zorder=-1))
        fig.text(left+.018,bottom+.105,gene,fontstyle='italic',fontsize=6)
        fig.text(left+.018,bottom+.092,subtitle[gene],fontsize=5.5)
        ax=fig.add_axes([left+.038,bottom+.021,.205,.055]);vals=rows.logCPM.astype(float);pad=max(.35,.12*(vals.max()-vals.min()));lo,hi=vals.min()-pad,vals.max()+pad
        for xx,(condition,color) in enumerate([('GF',GF),('SPF',SPF)]):
            z=rows[rows.condition.eq(condition)].sort_values('animal');ax.plot([xx-.17,xx+.17],[z.logCPM.mean()]*2,c='#272B2E',lw=.7)
            ax.scatter(xx+np.array([-.12,0,.12]),z.logCPM,s=35,color=color,edgecolor='white',lw=.4,zorder=3)
        ax.set(xlim=(-.5,1.5),ylim=(lo,hi));ax.set_yticks([lo,(lo+hi)/2,hi],[f'{x:.1f}' for x in [lo,(lo+hi)/2,hi]],fontsize=5.2)
        ax.set_xticks([0,1],['GF','SPF']);ax.set_ylabel('Pseudobulk log2CPM',fontsize=5.2,labelpad=2);clean(ax);ax.grid(axis='y',color='#DDE1E4',lw=.3)
        ex=fig.add_axes([left+.26,bottom+.059,.15,.001]);ex.set(xlim=(0,5),ylim=(-1,1));ex.set_yticks([]);ex.set_xticks([0,2,4]);ex.spines[['top','right','left']].set_visible(False);ex.spines['bottom'].set_position(('data',0));ex.spines['bottom'].set_color('#AEB4B9');ex.tick_params(length=1.5,pad=2,labelsize=5)
        ex.errorbar(meta.log2FC,0,xerr=[[meta.log2FC-meta.CI_low],[meta.CI_high-meta.log2FC]],fmt='o',ms=6,color=SPF,ecolor='#4B5054',capsize=2,lw=.7,clip_on=False)
        fig.text(left+.26,bottom+.078,'SPF - GF effect (95% CI)',fontsize=5.4)
        fig.text(left+.26,bottom+.031,f'{meta.log2FC:.2f}  [{meta.CI_low:.2f}, {meta.CI_high:.2f}]',fontsize=5.4)
        fig.text(left+.26,bottom+.017,'Global FDR '+('< 0.001' if meta.FDR_frozen_all_contrasts<.001 else '= '+fdr(meta.FDR_frozen_all_contrasts)),fontsize=5.4)
    # The source panel builders were assembled at different scales in the legacy
    # raster. Restore their final display size without changing axis coordinates.
    for text in fig.findobj(mpl.text.Text):
        if text.get_fontsize()<10:text.set_fontsize(max(5.2,text.get_fontsize()*1.2))
    for axis in fig.axes[3:]:
        for artist in axis.collections:
            if isinstance(artist,mpl.collections.PathCollection):artist.set_sizes(artist.get_sizes()*1.75)
    target=output/'Figure_05.pdf';fig.savefig(target,dpi=600);plt.close(fig)
    return target

if __name__ == '__main__':
    from plot_paths import DATA, OUTPUT
    build(DATA/'Figure5', OUTPUT)
