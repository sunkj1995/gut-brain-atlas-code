"""Current E/G plotting functions; package-local inputs and style."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import style as oligo
OUT=None

def oligo_e():
    data=pd.read_csv(oligo.E_SOURCE,sep='\t')
    fig=plt.figure(figsize=(302.2362/72,166/72))
    fig.text(5/302.2362,160/166,'E',fontsize=11,fontweight='bold',va='top')
    ax=fig.add_axes([104/302.2362,51/166,158/302.2362,100/166])
    for r in data.itertuples():
        ax.scatter(oligo.LEADING_GENE_ORDER.index(r.gene),oligo.PATH_ORDER.index(r.display_name),s=4+25*r.support_fraction,c=[r.median_gene_effect_SPF_minus_GF],cmap=oligo.EFFECT_CMAP,vmin=-.8,vmax=.8,edgecolor='#333333',linewidth=.18)
    ax.set_xlim(-.6,19.4);ax.set_ylim(9.6,-.6)
    ax.set_xticks(range(20),oligo.LEADING_GENE_ORDER,rotation=58,ha='right',rotation_mode='anchor',fontsize=4.7)
    for t in ax.get_xticklabels():t.set_fontstyle('italic')
    ax.set_yticks(range(10),oligo.PATH_ORDER,fontsize=4.9)
    ax.grid(color=oligo.GRID,lw=.25);ax.tick_params(length=0,pad=2)
    for s in ax.spines.values():s.set_visible(False)
    ax.axhline(4.5,c='#555555',lw=.5)
    for i in range(10):ax.plot([2*i-.35,2*i+1.35],[-.9,-.9],color=oligo.GF if i<5 else oligo.SPF,lw=1.8,clip_on=False)
    cb=fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(-.8,.8),cmap=oligo.EFFECT_CMAP),cax=fig.add_axes([268/302.2362,62/166,4/302.2362,74/166]))
    cb.set_ticks([-.8,0,.8]);cb.set_ticklabels(['-0.8 GF','0','+0.8 SPF']);cb.ax.tick_params(labelsize=4.5,length=1,pad=1)
    cb.set_label('Gene effect (SPF - GF)',fontsize=4.8,labelpad=4)
    handles=[plt.Line2D([],[],marker='o',ms=np.sqrt(4+25*v),linestyle='',mfc='#BDBDBD',mec='#333333',mew=.18) for v in [.25,.5,1]]
    fig.legend(handles,['25%','50%','100%'],title='Leading-edge support',frameon=False,ncol=3,loc='lower center',bbox_to_anchor=(.59,.035),fontsize=4.7,title_fontsize=4.9,columnspacing=.6,handletextpad=.25,borderpad=0)
    fig.savefig(OUT/'Figure3E_corrected.pdf');plt.close(fig)

def oligo_g():
    data=pd.read_csv(oligo.G_SOURCE,sep='\t');units=oligo.ordered_units(data)
    fig=plt.figure(figsize=(510.2362/72,160/72))
    fig.text(5/510.2362,156/160,'G',fontsize=11,fontweight='bold',va='top')
    ax=fig.add_axes([114/510.2362,39/160,360/510.2362,107/160])
    nonsig=data[~oligo.bool_series(data.FDR10)];sig=data[oligo.bool_series(data.FDR10)]
    ax.scatter(nonsig.column_index,nonsig.display_name.map({p:i for i,p in enumerate(oligo.PATH_ORDER)}),s=3,c='#D8D8D8',linewidth=0)
    ax.scatter(sig.column_index,sig.display_name.map({p:i for i,p in enumerate(oligo.PATH_ORDER)}),s=5+15*np.clip(sig.neglog10_FDR,1,4)/4,c=sig.NES_SPF_minus_GF,cmap=oligo.EFFECT_CMAP,vmin=-2.5,vmax=2.5,edgecolor='#333333',linewidth=.2)
    ax.set_xlim(-.7,23.3);ax.set_ylim(9.6,-.6)
    ax.set_yticks(range(10),oligo.PATH_ORDER,fontsize=5.3)
    ax.set_xticks(range(24),units.unit_short,rotation=90,fontsize=5.0)
    ax.tick_params(length=0,pad=2);ax.grid(color=oligo.GRID,lw=.25)
    for s in ax.spines.values():s.set_visible(False)
    ax.axhline(4.5,c='#555555',lw=.5)
    for x1,x2,c in [(-.63,-.63,oligo.GF)]:
        ax.plot([x1,x1],[-.5,4.5],c=c,lw=1.8,clip_on=False)
        ax.plot([x1,x1],[4.5,9.5],c=oligo.SPF,lw=1.8,clip_on=False)
    for i,r in enumerate(units.itertuples()):
        ax.plot([i-.5,i+.5],[-.78,-.78],c=oligo.STAGE_COLORS[r.analysis_label_v1_2_1],lw=1.4,clip_on=False)
        ax.plot([i-.5,i+.5],[-1.03,-1.03],c=oligo.REGION_COLORS[r.tissue_or_region],lw=1.4,clip_on=False)
    for i in range(1,len(units)):
        if units.iloc[i].tissue_or_region!=units.iloc[i-1].tissue_or_region:ax.axvline(i-.5,c='#666666',lw=.3)
    cb=fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(-2.5,2.5),cmap=oligo.EFFECT_CMAP),cax=fig.add_axes([480/510.2362,45/160,4/510.2362,88/160]))
    cb.set_ticks([-2.5,0,2.5]);cb.set_ticklabels(['-2.5 GF','0','+2.5 SPF']);cb.ax.tick_params(labelsize=4.8,length=1,pad=1)
    fig.text(490/510.2362,148/160,'NES\nSPF - GF',fontsize=4.8,ha='center',va='bottom')
    handles=[plt.Line2D([],[],marker='o',ms=np.sqrt(5+15*v/4),linestyle='',mfc='#969696',mec='#333333',mew=.2) for v in [1,2,4]]
    fig.legend(handles,['0.10','0.01','<=0.0001'],title='FDR',frameon=False,ncol=3,loc='lower center',bbox_to_anchor=(.59,-.008),fontsize=4.8,title_fontsize=4.8,columnspacing=.7,handletextpad=.3,borderpad=0,labelspacing=.15)
    fig.text(.13,.035,'Grey: FDR >= 0.10',fontsize=4.6,c='#666666')
    fig.savefig(OUT/'Figure3G_corrected.pdf');plt.close(fig)
