"""Rebuild current Fig. 3 and S4 from packaged numerical sources, without fitting models."""
from pathlib import Path
import argparse, csv, hashlib, json, os, sys

from plot_paths import DATA, OUTPUT
ROOT=Path(__file__).resolve().parent
OUT=OUTPUT
SRC=DATA/'Figure3'
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import Normalize, LogNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import pymupdf as fitz
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
import style as st
import plot_corrected_panels as corrected
import composition_panels as composition

fonts = {k:str(font_manager.findfont(font_manager.FontProperties(family=['Arial','DejaVu Sans'],weight=v),fallback_to_default=False))
         for k,v in [('Arial','normal'),('ArialBold','bold')]}
for k,v in fonts.items(): pdfmetrics.registerFont(TTFont(k,v))
plt.rcParams.update({'font.family':'Arial','font.size':6.3,'axes.labelsize':6.2,
                    'xtick.labelsize':5.4,'ytick.labelsize':5.4,'axes.linewidth':.55,
                    'pdf.fonttype':42,'ps.fonttype':42,'savefig.facecolor':'white'})
PANELS=OUT/'panels';PANELS.mkdir(exist_ok=True)
W, TOP, BASE = 510.2362060546875, 143.60870361328125, 623.6087036132812
data_log=[]
def read(name):
    p=SRC/name
    if not p.exists(): p=SRC/'reproduction'/name
    d=pd.read_csv(p,sep='\t')
    data_log.append({'file':str(p.relative_to(SRC)),'rows':len(d),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
    return d
def panel(width,height): return plt.figure(figsize=(width/72,height/72),facecolor='white')
def ax_at(fig,x,y,w,h):
    fw,fh=fig.get_size_inches()*72
    return fig.add_axes([x/fw,(fh-y-h)/fh,w/fw,h/fh])
def clean(ax):
    ax.spines[['top','right']].set_visible(False)
    ax.tick_params(length=2,pad=2,width=.45)
def blank(ax):
    ax.tick_params(length=0,pad=2)
    for sp in ax.spines.values():sp.set_visible(False)
def save(fig,name):
    target=PANELS/name
    fig.savefig(target,metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)
    return target

def draw_a():
    d=read('Figure3A_frozen_scRNA_lineage_UMAP_source_data.tsv')
    assert len(d)==1500 and set(d.assay_modality)=={'scRNA'}
    fig=panel(150,TOP);ax=ax_at(fig,14,17,125,104)
    for state in st.STAGE_ORDER:
        s=d[d.stage.eq(state)]
        ax.scatter(s.UMAP_1,s.UMAP_2,s=1.45,c=st.STAGE_COLORS[state],alpha=.88,linewidth=0)
        ax.text(s.UMAP_1.median(),s.UMAP_2.median(),state,ha='center',va='center',fontsize=5.5,fontweight='bold',color=st.TEXT,
                bbox=dict(boxstyle='round,pad=.12',facecolor='white',edgecolor='none',alpha=.80))
    ax.set_axis_off()
    for i,state in enumerate(st.STAGE_ORDER):
        x=9+i*28.5
        fig.add_artist(Rectangle((x/150,7/TOP),6/150,4/TOP,transform=fig.transFigure,color=st.STAGE_COLORS[state],lw=0))
        fig.text((x+7)/150,9/TOP,state,fontsize=5.3,va='center')
    return save(fig,'a.pdf')

def draw_b():
    d=read('Figure3B_canonical_marker_dotplot_source_data.tsv')
    genes=['Pdgfra','Cspg4','Gpr17','Bcas1','Enpp6','Tcf7l2','Mbp','Plp1','Mog','Mal','Mobp']
    assert len(d)==50
    fig=panel(150,TOP);ax=ax_at(fig,17,30,111,91)
    for r in d.itertuples():
        ax.scatter(genes.index(r.gene),st.STAGE_ORDER.index(r.analysis_label_v1_2_1),s=3.7+27*r.fraction_expressing,
                   c=[r.scaled_mean_expression],cmap='Blues',vmin=-1.8,vmax=1.8,edgecolor='#404040',linewidth=.12)
    ax.set(xlim=(-.6,10.6),ylim=(4.6,-.6))
    ax.set_xticks(range(11),genes,rotation=55,ha='right',rotation_mode='anchor',fontsize=5.0)
    for t in ax.get_xticklabels():t.set_fontstyle('italic')
    ax.set_yticks(range(5),st.STAGE_ORDER,fontsize=5.5);ax.grid(color=st.GRID,lw=.25);blank(ax)
    for start,end,label,col in [(0,2,'Precursor','#2A9D8F'),(3,5,'Transition','#E1BF61'),(6,10,'Myelin / mature','#6B58A5')]:
        ax.plot([start-.42,end+.42],[-.86,-.86],color=col,lw=2.4,clip_on=False)
        ax.text((start+end)/2,-1.15,label,ha='center',va='center',fontsize=4.7,clip_on=False)
    cb=fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(-1.8,1.8),cmap='Blues'),cax=ax_at(fig,132,38,3,39),ticks=[-1.5,0,1.5])
    cb.ax.tick_params(labelsize=4.8,length=1,pad=1);cb.ax.set_title('Scaled\nmean',fontsize=5,pad=2)
    hs=[Line2D([],[],marker='o',ms=np.sqrt(3.7+27*v),linestyle='',mfc='#C7DCEF',mec='#444444',mew=.15) for v in [.25,.6,1]]
    fig.legend(hs,['25%','60%','100%'],title='Fraction\nexpressing',frameon=False,loc='lower right',bbox_to_anchor=(1.02,.15),fontsize=4.9,title_fontsize=5,labelspacing=.1,handletextpad=.3,borderpad=0)
    return save(fig,'b.pdf')

def draw_c():
    d=read('Figure3C_context_specific_DE_burden_SPFminusGF_source_data.tsv')
    assert len(d)==24 and int(d.primary_DE_genes.sum())==1674
    fig=panel(W-300,TOP);ax=ax_at(fig,30,15,139,108);maximum=d.primary_DE_genes.max()
    for r in d.itertuples():
        x=st.REGION_ORDER.index(r.tissue_or_region);y=st.STAGE_ORDER.index(r.analysis_label_v1_2_1)
        effect=r.direction_balance_SPF_minus_GF
        ax.scatter(x,y,s=6+58*np.sqrt(r.primary_DE_genes/maximum),c=[effect],cmap=st.EFFECT_CMAP,vmin=-1,vmax=1,edgecolor='#333333',linewidth=.2)
        if r.primary_DE_genes>=100:ax.text(x,y,str(r.primary_DE_genes),ha='center',va='center',fontsize=3.8,color='white' if abs(effect)>.32 else st.TEXT,fontweight='bold')
    ax.set(xlim=(-.55,5.55),ylim=(4.55,-.55));ax.set_yticks(range(5),st.STAGE_ORDER,fontsize=5.8)
    ax.set_xticks(range(6),[st.REGION_ABBR[x] for x in st.REGION_ORDER],rotation=45,ha='right',fontsize=5.8)
    ax.grid(color=st.GRID,lw=.25);blank(ax)
    cb=fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(-1,1),cmap=st.EFFECT_CMAP),cax=ax_at(fig,177,17,4,71),ticks=[-1,0,1])
    cb.set_ticklabels(['-1 GF','0','+1 SPF']);cb.ax.tick_params(labelsize=4.5,length=1,pad=1);cb.set_label('DE balance (SPF - GF)',fontsize=5.5,labelpad=3)
    hs=[Line2D([],[],marker='o',ms=np.sqrt(6+58*np.sqrt(v/maximum)),linestyle='',mfc='#D0D0D0',mec='#444',mew=.2) for v in [10,100,maximum]]
    fig.legend(hs,['10','100',str(maximum)],title='DE genes',frameon=False,loc='lower right',bbox_to_anchor=(1.0,.025),fontsize=4.9,title_fontsize=5.3,labelspacing=.6,handletextpad=.5,borderpad=0)
    return save(fig,'c.pdf')

def draw_d():
    d=read('ED2B_C_E_composition_robustness_statistics.tsv')
    assert len(d)==30 and (d.nb_fdr_within_tier_modality>=.10).all()
    target=PANELS/'d.pdf';c=canvas.Canvas(str(target),pagesize=(208,166),invariant=1)
    def label(x,y,t,size=6,align='center',bold=False):
        c.setFillColor(HexColor('#242424'));c.setFont('ArialBold' if bold else 'Arial',size)
        {'left':c.drawString,'center':c.drawCentredString,'right':c.drawRightString}[align](x,166-y,t)
    for i,region in enumerate(st.REGION_ORDER):
        col,row=i%3,i//3;left,right=32.5+61*col,82.5+61*col
        rt,first,at=168-TOP+69*row,179-TOP+69*row,219-TOP+69*row
        xx=lambda v:left+(v+1.5)/3*(right-left)
        label((left+right)/2,rt,st.REGION_ABBR[region],6.2,bold=True)
        for v in [-1,0,1]:
            c.setStrokeColor(HexColor('#D0D0D0' if v else '#666666'));c.setLineWidth(.3 if v else .5)
            c.line(xx(v),166-first+5,xx(v),166-at);label(xx(v),at+8,str(v),5.6)
        for j,state in enumerate(st.STAGE_ORDER):
            r=d[d.region.eq(region)&d.label.eq(state)].iloc[0];y=166-first-8*j
            if col==0:label(left-4,first+8*j+2,state,5.8,'right')
            c.setStrokeColor(HexColor('#7C7C7C'));c.setLineWidth(.7);c.line(xx(r.nb_ci_low),y,xx(r.nb_ci_high),y)
            c.setFillColor(HexColor(st.SPF if r.nb_log2FC_SPF_vs_GF>=0 else st.GF));c.setStrokeColor(HexColor('#FFFFFF'));c.setLineWidth(.25)
            c.circle(xx(r.nb_log2FC_SPF_vs_GF),y,1.8,stroke=1,fill=1)
    label(120,307-TOP,'NB log2(SPF/GF) (95% CI)',6.2);c.save();return target

GROUPS={'Lineage / myelin':['Olig1','Cnp','Mal','Plp1'],'Cholesterol / lipid':['Hmgcs1','Fasn','Dhcr24','Srebf2'],
        'Immediate-early':['Fosb','Egr1','Jun','Kdm6b'],'Mitochondrial / redox':['Cox7a2','Ndufa4','Atp5g2','Prdx1'],
        'Proteostasis':['Ppia','Cryab','Hsp90b1','Hspa5']}
def draw_f():
    d=read('Figure3F_core_gene_effects_SPFminusGF_source_data.tsv');units=st.ordered_units(d)
    genes=sum(GROUPS.values(),[]);assert len(d)==480
    values=d.pivot(index='gene',columns='column_index',values='mast_effect_log2_SPF_minus_GF').reindex(index=genes,columns=range(24)).to_numpy()
    fig=panel(W,154);ax=ax_at(fig,94,12,377,109)
    im=ax.imshow(np.clip(values,-1.5,1.5),aspect='auto',cmap=st.EFFECT_CMAP,vmin=-1.5,vmax=1.5,interpolation='none')
    sig=d[d.p_adj_BH_within_unit<.10];ax.scatter(sig.column_index,sig.gene.map({g:i for i,g in enumerate(genes)}),s=3.5,c='#151515',linewidth=0)
    ax.set_yticks(range(20),genes,fontsize=5.7)
    for t in ax.get_yticklabels():t.set_fontstyle('italic')
    ax.set_xticks(range(24),units.unit_short.str.replace('HC-','HIP-',regex=False).str.replace('HY-','HYP-',regex=False),rotation=90,fontsize=5.2);blank(ax)
    for j,(label,gg) in enumerate(GROUPS.items()):
        ax.add_patch(Rectangle((-.086,j*4-.5),.018,4,transform=ax.get_yaxis_transform(),facecolor=['#7A9E9F','#D7A64A','#C66A5B','#477AA8','#86639C'][j],clip_on=False,lw=0))
        ax.text(-.095,j*4+1.5,label,transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=5.1,clip_on=False)
        if j<4:ax.axhline(j*4+3.5,c='white',lw=.7)
    for i,r in enumerate(units.itertuples()):
        ax.plot([i-.5,i+.5],[-.92,-.92],c=st.STAGE_COLORS[r.analysis_label_v1_2_1],lw=1.6,clip_on=False)
        ax.plot([i-.5,i+.5],[-1.22,-1.22],c=st.REGION_COLORS[r.tissue_or_region],lw=1.6,clip_on=False)
        if i and units.iloc[i-1].tissue_or_region!=r.tissue_or_region:ax.axvline(i-.5,c='#666666',lw=.35)
    cb=fig.colorbar(im,cax=ax_at(fig,477,31,6,80),ticks=[-1.5,0,1.5]);cb.set_ticklabels(['-1.5 GF','0','+1.5 SPF'])
    cb.ax.tick_params(labelsize=4.5,length=1,pad=1)
    fig.text(505/W,.52,'MAST log2 effect (SPF - GF)',fontsize=5.3,rotation=90,ha='center',va='center')
    return save(fig,'f.pdf')

def draw_h():
    d=read('panel_h_individual_animals.tsv');est=read('panel_h_existing_effects.tsv');genes=['Hmgcs1','Fasn','Dhcr24','Cldn11']
    assert len(d)==24 and d.animal.nunique()==6 and set(d.region)=={'HIP'}
    fig=panel(W,142)
    for i,gene in enumerate(genes):
        x=[34,152,277,410][i];ax=ax_at(fig,x,35,78,49);s=d[d.gene.eq(gene)]
        for j,cond,col in [(0,'GF',st.GF),(1,'SPF',st.SPF)]:
            vals=s[s.condition.eq(cond)].sort_values('animal').log2CPM.to_numpy();assert len(vals)==3
            ax.scatter(j+np.array([-.12,0,.12]),vals,s=13,color=col,edgecolor='white',linewidth=.3,zorder=3)
            ax.hlines(vals.mean(),j-.24,j+.24,color=col,lw=.9)
        ax.set_xticks([0,1],['GF','SPF']);ax.set_xlim(-.55,1.55);ax.margins(y=.2);clean(ax);ax.locator_params(axis='y',nbins=3)
        if i==0:ax.set_ylabel('Pseudobulk log2CPM',fontsize=6.2,labelpad=3)
        fig.text((x+39)/W,1-18/142,'HIP lineage',ha='center',fontsize=6.2,color=st.REGION_COLORS['hippocampus'])
        fig.text((x+39)/W,1-28/142,gene,ha='center',fontsize=7,fontstyle='italic')
        r=est[est.gene.eq(gene)].iloc[0];ci=ax_at(fig,x,101,78,9)
        ci.plot([r.CI_low,r.CI_high],[0,0],c='#666666',lw=.85);ci.scatter([r.effect],[0],s=13,c=st.GF,zorder=3)
        ci.axvline(0,c='#999999',lw=.45);ci.set(ylim=(-.5,.5),xlim=(-1.65,.12),yticks=[],xticks=[-1.5,-.75,0]);ci.set_xticklabels(['−1.5','−0.75','0']);clean(ci);ci.spines['left'].set_visible(False)
    fig.text(.53,.025,'Model log2(SPF/GF), 95% CI',ha='center',fontsize=6.2)
    return save(fig,'h.pdf')

def draw_s4a():
    d=read('S4a_sampling_coverage.tsv');assert len(d)==30
    vals=d.pivot(index='analysis_label_v1_2_1',columns='tissue_or_region',values='minimum_cells_per_animal').reindex(index=st.STAGE_ORDER,columns=st.REGION_ORDER).to_numpy()
    fig=panel(268,194);ax=ax_at(fig,26,26,202,123);norm=LogNorm(vals.min(),vals.max())
    im=ax.imshow(vals,aspect='auto',cmap='Greens',norm=norm)
    for y,x in np.ndindex(vals.shape):
        v=vals[y,x];ax.text(x,y,str(v),ha='center',va='center',fontsize=5.5,color='white' if norm(v)>.62 else '#25282B')
        if v<50:ax.add_patch(Rectangle((x-.48,y-.48),.96,.96,fill=False,edgecolor='#333333',lw=.85,ls='--'))
    ax.set_xticks(range(6),[st.REGION_ABBR[x] for x in st.REGION_ORDER],fontsize=6.2);ax.set_yticks(range(5),st.STAGE_ORDER,fontsize=6.2);blank(ax)
    cb=fig.colorbar(im,cax=ax_at(fig,234,26,6,123));cb.set_label('Minimum cells per registered ID',fontsize=5.7,labelpad=3);cb.ax.tick_params(labelsize=5.5,length=2)
    fig.text(26/268,14/194,'Dashed: <50 cells in at least one registered ID',fontsize=5.1,color='#6C7378')
    return save(fig,'s4a.pdf')

def draw_s4b():
    d=read('S4b_non_neuronal_pseudobulk_summary.tsv')
    names=['Astrocyte','Ependymal cells','Homeostatic Microglia','Inflammatory-like microglia','Macrophage','Arterial EC','Capillary EC','Pericyte','SMC','OPC','COP','NFOL','MFOL','MOL']
    regions=composition.REGIONS
    assert len(d)==63 and d.n_FDR10.sum()==10 and d.n_arm_FDR10.sum()==0
    mat=d.pivot(index='analysis_label_v1_2_1',columns='tissue_or_region',values='n_FDR10').reindex(index=names,columns=regions).to_numpy()
    assert np.isfinite(mat).sum()==62
    fig=panel(265,242);ax=ax_at(fig,79,6,171,200);cmap=plt.get_cmap('Blues').copy();cmap.set_bad('#E0E0E0')
    ax.imshow(np.ma.masked_invalid(mat),aspect='auto',cmap=cmap,vmin=0,vmax=3)
    for y,x in np.ndindex(mat.shape):
        v=mat[y,x];ax.text(x,y,str(int(v)) if np.isfinite(v) else '-',ha='center',va='center',fontsize=5.8,color='white' if v>=2 else '#222222')
    labels=[x.replace('Homeostatic Microglia','Homeostatic MG').replace('Inflammatory-like microglia','Inflammatory-like MG') for x in names]
    ax.set_yticks(range(14),labels,fontsize=5.4);ax.set_xticks(range(6),[st.REGION_ABBR[r] for r in regions],fontsize=6.2);clean(ax)
    ax.set_xlabel('Non-neuronal scRNA-seq',fontsize=6.3,labelpad=3)
    fig.text(79/265,3/242,'Counts at within-context q < 0.10\nGray / dash: context ineligible; arm-wide q < 0.10: 0',fontsize=5.2)
    return save(fig,'s4b.pdf')

def place(page,path,box,letter=None,letter_xy=None):
    with fitz.open(path) as src:page.show_pdf_page(fitz.Rect(box),src,0,keep_proportion=False)
    if letter:page.insert_text(letter_xy,letter,fontname='PanelBold',fontfile=fonts['ArialBold'],fontsize=10)

paths={'a':draw_a(),'b':draw_b(),'c':draw_c(),'d':draw_d(),'f':draw_f(),'h':draw_h()}
st.E_SOURCE=SRC/'Figure3E_leading_edge_gene_support_SPFminusGF_source_data.tsv'
st.G_SOURCE=SRC/'Figure3G_nonredundant_pathway_SPFminusGF_source_data.tsv'
corrected.OUT=PANELS;corrected.oligo_e();corrected.oligo_g()
for letter in ['E','G']:
    # Remove inherited uppercase panel letter; the compositor supplies current lower-case labels.
    target=PANELS/f'Figure3{letter}_corrected.pdf';d=fitz.open(target);p=d[0]
    for hit in p.search_for(letter):
        if hit.x0<15 and hit.y0<15:p.add_redact_annot(hit,fill=(1,1,1))
    p.apply_redactions(images=0,graphics=0);cleaned=PANELS/f'{letter.lower()}.pdf';d.save(cleaned,garbage=4,deflate=True);d.close();paths[letter.lower()]=cleaned

doc=fitz.open();p=doc.new_page(width=W,height=BASE+142)
rects={'a':(0,0,150,TOP),'b':(150,0,300,TOP),'c':(300,0,W,TOP),'d':(0,TOP,208,TOP+166),
       'e':(208,TOP,W,TOP+166),'f':(0,TOP+166,W,BASE-160),'g':(0,BASE-160,W,BASE),'h':(0,BASE,W,BASE+142)}
for letter,box in rects.items():place(p,paths[letter],box,letter,(box[0]+5,box[1]+10))
doc.set_metadata({'title':'Figure 3','author':''});doc.save(OUT/'Figure_03.pdf',garbage=4,deflate=True);doc.close()