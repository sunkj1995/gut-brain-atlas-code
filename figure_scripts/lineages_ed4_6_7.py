"""Reassemble ED4-7 from frozen artwork and numerical tables; no statistical refits."""
from pathlib import Path
from zipfile import ZipFile
import csv
import hashlib
import io
import json
import os
import sys

from plot_paths import DATA, OUTPUT
HERE=OUTPUT
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pymupdf as pdf

plt.rcParams.update({'font.family': 'Arial', 'font.size': 5.5,
                     'pdf.fonttype': 42, 'ps.fonttype': 42,
                     'axes.linewidth': .35, 'xtick.major.width': .35,
                     'ytick.major.width': .35, 'xtick.major.size': 2,
                     'ytick.major.size': 0, 'axes.labelpad': 2})
W = 180 / 25.4 * 72
GF, SPF = '#0072B2', '#D55E00'
INPUTS=DATA/'lineages'
PANELS=OUTPUT
def frozen(member):
    path=INPUTS/Path(member).name
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream,delimiter='\t' if path.suffix=='.tsv' else ','))
counts = frozen('Figure_support/S14a_all31_DE_counts.csv')
concordance = {r['unit_id']: r for r in frozen('Figure_support/S14b_all31_parent_concordance.csv')}
fractions = {r['unit_id']: r for r in frozen('Figure_support/S14c_all31_parent_fractions.csv')}
composition = frozen('Figure_support/S09_subcluster_animal_counts.csv')
scores = frozen('composition_update/figure4/source_data/Figure5F_animal_module_scores.tsv')
registry = frozen('composition_update/figure4/source_data/Figure5F_animal_module_registry.tsv')
assert len(counts) == len(concordance) == len(fractions) == 31
assert sum(int(r['SPF_higher']) + int(r['GF_higher']) for r in counts) == 783
assert len(scores) == 18 and len(registry) == 3
assert {int(r['new_family_tests']) for r in concordance.values()} == {301475}
region = {'brainstem':'BS', 'cerebellum':'CB', 'hippocampus':'HIP',
          'hypothalamus':'HYP', 'prefrontal_cortex':'PFC', 'striatum':'STR',
          'cecum':'CE', 'colon':'CO', 'ileum':'IL'}

def rows_for(lineage):
    rows = []
    for r in counts:
        if r['lineage'] != lineage:
            continue
        c, f = concordance[r['unit_id']], fractions[r['unit_id']]
        rows.append({'unit_id':r['unit_id'], 'label':
                     f"{region[c['tissue_or_region']]} {c['analysis_label_v1_2_1']} {r['unit_id'].split('::')[1]}",
                     'GF_higher':int(r['GF_higher']), 'SPF_higher':int(r['SPF_higher']),
                     'correlation':float(c['spearman_log2FC']), 'fraction':float(f['parent_fraction']),
                     'family_tests':301475, 'source_min_q':c['minimum_active_summary_q']})
    return rows

def axes_at(fig, x, y, width, height, fw, fh):
    return fig.add_axes([x/fw, (fh-y-height)/fh, width/fw, height/fh])

def summary(lineage, width, height, compact=False):
    rows = rows_for(lineage)
    n = len(rows)
    fig = plt.figure(figsize=(width/72, height/72))
    if compact:
        positions = [(80,43), (133,29), (173,29)]
        top, bottom = 14, 32
    else:
        positions = [(155,124), (306,76), (416,76)]
        top, bottom = 13, 30
    axs = [axes_at(fig, x, top, aw, height-top-bottom, width,height) for x,aw in positions]
    y = np.arange(n)
    for ax in axs:
        ax.set_ylim(n-.5, -.5)
        ax.set_yticks([])
        ax.spines[['left','right','top']].set_visible(False)
        ax.tick_params(labelsize=5.5, pad=1)
        for i in range(n):
            if i % 2:
                ax.axhspan(i-.5, i+.5, color='#f1f3f5', zorder=0)
    ax = axs[0]
    g = np.array([r['GF_higher'] for r in rows])
    s = np.array([r['SPF_higher'] for r in rows])
    ax.barh(y, -np.log10(g+1), height=.58, color=GF)
    ax.barh(y, np.log10(s+1), height=.58, color=SPF)
    lim = max(.6, np.log10(max(g.max(),s.max())+1)*(1.8 if compact else 1.3))
    ax.set_xlim(-lim,lim)
    ax.axvline(0, color='#8c969e', lw=.4)
    for i,r in enumerate(rows):
        ax.text(-np.log10(g[i]+1)-.025*lim, i, str(g[i]), ha='right',va='center',color=GF,fontsize=5.5)
        ax.text(np.log10(s[i]+1)+.025*lim, i, str(s[i]), ha='left',va='center',color=SPF,fontsize=5.5)
        ax.text(-.04, i, r['label'], transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=5.5)
    count_ticks = [-100,0,100] if lim>2.1 else ([-10,0,10] if lim>1.05 else [-1,0,1])
    ticks = [np.sign(t)*np.log10(abs(t)+1) for t in count_ticks]
    ax.set_xticks(ticks, [str(abs(t)) for t in count_ticks])
    ax.set_xlabel('DE genes\nGF higher | SPF higher' if not compact else 'DE genes\nGF | SPF', fontsize=5.5)
    axs[1].hlines(y, 0, [r['correlation'] for r in rows],color='#c3cbd2',lw=.5)
    axs[1].scatter([r['correlation'] for r in rows],y,s=7,color='#27323b',zorder=3)
    axs[1].set_xlim(0,1.04)
    axs[1].set_xticks([0,1] if compact else [0,.5,1])
    axs[1].set_xlabel('Effect-rank\ncorrelation',fontsize=5.5)
    axs[2].barh(y,[r['fraction']*100 for r in rows],height=.58,color='#909eac')
    axs[2].set_xlim(0,100)
    axs[2].set_xticks([0,100] if compact else [0,50,100])
    axs[2].set_xlabel('Parent\nprofiles (%)',fontsize=5.5)
    if not compact:
        for i,r in enumerate(rows):
            x=r['fraction']*100
            axs[2].text(min(98,x+2),i,f'{x:.0f}%',va='center',ha='right' if x>83 else 'left',fontsize=5.5)
    path=PANELS/f'{lineage}_expression_summary.pdf'
    fig.savefig(path,transparent=False)
    plt.close(fig)
    (PANELS/f'{lineage}_expression_rows.json').write_text(json.dumps(rows,indent=2),encoding='utf-8')
    return path

def program_scores():
    width,height=W,120
    fig=plt.figure(figsize=(width/72,height/72))
    titles=[('HYP | HY Glut','Oxidative phosphorylation'),
            ('BS | Granule neurons','Unfolded-protein response'),
            ('STR | CNU-LGE GABA','Neuron-projection development')]
    all_values=[float(r['module_score']) for r in scores]
    low,high=min(all_values)-.12,max(all_values)+.12
    for i,reg in enumerate(registry):
        ax=axes_at(fig,43+i*166,29,112,62,width,height)
        subset=[r for r in scores if r['module_id']==reg['module_id']]
        assert len(subset)==6
        for j,condition in enumerate(('GF','SPF')):
            values=[float(r['module_score']) for r in subset if r['condition']==condition]
            assert len(values)==3
            ax.scatter(j+np.array([-.08,0,.08]),values,s=7,color=GF if j==0 else SPF,zorder=3)
            ax.hlines(np.mean(values),j-.18,j+.18,color=GF if j==0 else SPF,lw=.8)
        ax.set_xlim(-.45,1.45)
        ax.set_ylim(low,high)
        ax.set_xticks([0,1],['GF','SPF'])
        ax.set_yticks([-1,0,1])
        if i==0:ax.set_ylabel('Module score (z)',fontsize=5.5)
        ax.spines[['right','top']].set_visible(False)
        ax.tick_params(labelsize=5.5,pad=1)
        ax.yaxis.grid(True,color='#dde1e4',lw=.35,zorder=0)
        fig.text((99+i*166)/width,1-10/height,titles[i][0],ha='center',va='center',fontsize=6)
        fig.text((99+i*166)/width,1-19/height,titles[i][1],ha='center',va='center',fontsize=5.5)
        fig.text((99+i*166)/width,1-111/height,f"NES {float(reg['NES_SPF_minus_GF']):+.2f}",ha='center',va='center',fontsize=5.5)
    path=PANELS/'neuronal_program_scores.pdf'
    fig.savefig(path)
    plt.close(fig)
    return path

def epithelial_composition():
    width,height=210,104
    fig=plt.figure(figsize=(width/72,height/72))
    ids=list(dict.fromkeys(r['frozen_subcluster_v1_2_1'] for r in composition))
    assert len(ids)==5 and len(composition)==30
    ax=axes_at(fig,99,18,103,61,width,height)
    for i,uid in enumerate(ids):
        rr=[r for r in composition if r['frozen_subcluster_v1_2_1']==uid]
        first=rr[0]
        label=f"{first['tissue_or_region'].title()} {first['analysis_label_v1_2_1']} {uid.split('::')[1]}"
        ax.text(-.035,i,label,transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=5.5)
        for cond,dy,col in [('GF',-.12,GF),('SPF',.12,SPF)]:
            vals=[float(r['fraction'])*100 for r in rr if r['condition']==cond]
            assert len(vals)==3
            ax.scatter(vals,i+dy+np.array([-.04,0,.04]),s=6,color=col,zorder=3)
            ax.scatter([np.mean(vals)],[i+dy],s=10,marker='D',facecolor='white',edgecolor=col,linewidth=.65,zorder=4)
    ax.set_xlim(0,100);ax.set_ylim(4.6,-.6)
    ax.set_yticks([]);ax.set_xticks([0,50,100]);ax.set_xlabel('Within-parent fraction (%)',fontsize=5.5)
    ax.tick_params(labelsize=5.5,pad=1)
    ax.spines[['left','right','top']].set_visible(False)
    ax.xaxis.grid(True,color='#e3e6e8',lw=.35)
    path=PANELS/'epithelial_subcluster_composition.pdf'
    fig.savefig(path);plt.close(fig)
    return path


for lineage,width,height,compact in [('Oligodendroglia',W,145,False),('Neurons',W,150,False),('Epithelium',210,90,True)]:
    summary(lineage,width,height,compact)
program_scores()
epithelial_composition()
