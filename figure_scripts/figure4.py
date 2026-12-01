"""Recompose frozen neuronal evidence; no statistical fitting or new selection.

Adapted from build_figure5_cns6panel.py and plot_brain.py in the source projects.
Run with the bundled Python; source tables are extracted verbatim from v13 zips.
"""
from pathlib import Path
from zipfile import ZipFile
import hashlib
import io
import json
import shutil
from copy import deepcopy
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from pypdf import PdfReader, PdfWriter, Transformation
from pypdf.generic import RectangleObject
from reportlab.pdfgen import canvas

from plot_paths import DATA, OUTPUT
ROOT=QA=OUTPUT
SRC=DATA/'Figure4'
def read(name):
    return pd.read_csv(SRC / name, sep='\t', float_precision='round_trip')
def boolean(series):
    return series.astype(str).str.lower().isin(['true', '1', 'yes'])
def code(value):
    return str(value).replace('HY-', 'HYP-').replace('BST-', 'BS-')

REGIONS = ['prefrontal_cortex', 'hippocampus', 'striatum', 'hypothalamus', 'brainstem', 'cerebellum']
SHORT = dict(zip(REGIONS, ['PFC', 'HIP', 'STR', 'HYP', 'BS', 'CB']))
GF, SPF, GRAY = '#0072B2', '#D55E00', '#666666'
CLASS = {'Glut': '#4D4D4D', 'GABA/Gly': '#A64D79', 'IMN': '#59A14F', 'Unspecified': '#9D9D9D'}
CMAP = LinearSegmentedColormap.from_list('SPF_minus_GF', [GF, '#F7F7F7', SPF])
CMAP.set_bad('#DEDEDE')
plt.rcParams.update({'font.family': 'Arial', 'font.size': 6.5, 'axes.labelsize': 6.5,
    'xtick.labelsize': 6, 'ytick.labelsize': 6.2, 'axes.linewidth': .5,
    'pdf.fonttype': 42, 'ps.fonttype': 42, 'axes.spines.top': False,
    'axes.spines.right': False, 'savefig.facecolor': 'white'})
W, H = 510.236, 731
fig = plt.figure(figsize=(W/72, H/72), facecolor='white')
def axis(x, y, w, h):
    return fig.add_axes([x/W, y/H, w/W, h/H])
def text(x, y, label, **kw):
    return fig.text(x/W, y/H, label, **kw)
def letter(x, y, label):
    text(x, y, label, fontsize=11, fontweight='bold', va='top')
def clean(ax, grid=None):
    ax.tick_params(length=2, width=.5, pad=2)
    if grid:
        ax.grid(axis=grid, color='#E8E8E8', lw=.4, zorder=0)
        ax.set_axisbelow(True)

units = read('Figure5A_56_neuronal_units.tsv')
units['code'] = units.publication_abbreviation.map(code)
unit_map = units.set_index('mast_unit_id')
display_index=pd.read_csv(SRC/'Figure4_name_display_index.tsv',sep='\t').set_index('mast_unit_id')
short=display_index.figure_cell_label.to_dict()
points = read('Figure5A_neuron_umap_sample.tsv.gz')
assert len(units) == 56 and int(units.cell_or_nucleus_count.sum()) == 263223
assert set(units.analysis_arm) == {'snRNA_brain_neuronal'}
selected = units[boolean(units.selected12)]
assert len(selected) == 12

# A: same sampled nuclei and coordinates, compact regional map. No inferred space.
letter(5, 726, 'A')
for i, region in enumerate(REGIONS):
    x, y = 14 + (i % 3)*79, 644 - (i // 3)*74
    ax = axis(x, y, 73, 57)
    z = points[points.tissue_or_region == region]
    for cls, color in CLASS.items():
        q = z[z.neuroclass == cls]
        ax.scatter(q.UMAP_1, q.UMAP_2, s=.28, c=color, alpha=.40, linewidths=0, rasterized=True)
    ax.set_aspect('equal', adjustable='datalim')
    ax.set_xticks([]); ax.set_yticks([])
    for spine in ax.spines.values(): spine.set_visible(False)
    count = int(units.loc[units.tissue_or_region == region, 'cell_or_nucleus_count'].sum())
    ax.text(.5, 1.04, f'{SHORT[region]} | {count:,}', transform=ax.transAxes, ha='center', fontsize=6.2)
    for j, row in enumerate(selected[selected.tissue_or_region == region].sort_values('within_region_rank').itertuples()):
        q = z[z.mast_unit_id == row.mast_unit_id]
        cx, cy = q[['UMAP_1', 'UMAP_2']].median()
        pos = (.03, .91) if j == 0 else (.97, -.04)
        ax.annotate(short[row.mast_unit_id], (cx, cy), xytext=pos,
            textcoords='axes fraction', fontsize=5.5, fontweight='bold', ha='left' if j == 0 else 'right',
            va='top',
            bbox=dict(facecolor='white', edgecolor='none', alpha=.85, pad=.3),
            arrowprops=dict(arrowstyle='-', lw=.35, color='#555555'))
handles = [Line2D([], [], marker='o', linestyle='', color=c, markersize=3, label=k) for k,c in CLASS.items()]
fig.legend(handles=handles, loc='lower left', bbox_to_anchor=(14/W, 548/H),
    ncol=4, frameon=False, fontsize=5.1, handletextpad=.35, columnspacing=.8, borderpad=0)
text(16, 544, 'Neuronal snRNA-seq | 3 GF + 3 SPF registered IDs', fontsize=6, va='top')

# B: all frozen56 TI values, floor explicitly represented; selection is regional maximum.
letter(270, 726, 'B')
ti = read('trade_ti_summary_all184.tsv')
ti = ti[ti.mast_unit_id.isin(units.mast_unit_id)].copy()
assert len(ti) == 56 and set(ti.assay_modality) == {'snRNA'}
ax = axis(290, 581, 151, 119)
maxima = []
for i, region in enumerate(REGIONS):
    z = ti[ti.tissue_or_region == region].sort_values('mast_unit_id')
    yy = i + np.linspace(-.19,.19,len(z))
    xv = np.log10(z.ti.clip(lower=1e-5))
    for x0, y0, row in zip(xv, yy, z.itertuples()):
        ax.scatter(x0, y0, s=13, marker='<' if row.ti <= 1e-5 else 'o',
                   c=GRAY, edgecolors='white', linewidths=.35, zorder=3)
    row = z.loc[z.ti.idxmax()]
    y0 = yy[z.index.get_loc(row.name)]
    ax.scatter(np.log10(row.ti), y0, s=34, facecolor='none', edgecolor='black', lw=.75, zorder=4)
    label = {'M181':'Hippocampal\nGlut','M238':'Hypothalamic\nneurons 3'}.get(row.mast_unit_id,short[row.mast_unit_id])
    ax.text(1.05, 1 - (i+.5)/6, label, transform=ax.transAxes, fontsize=5.6, va='center', linespacing=1.15)
    maxima.append({'region':region,'mast_unit_id':row.mast_unit_id,'code':label,'ti':row.ti})
ax.set_ylim(5.5,-.5); ax.set_xlim(-5.2,-1.2)
ax.set_yticks(range(6), [SHORT[x] for x in REGIONS]); ax.set_xticks([-5,-4,-3,-2])
ax.set_xlabel('TRADE impact, log10(TI)'); clean(ax, 'x')
text(448, 706, 'Maximum', fontsize=5.8, ha='left')
text(291, 553, 'Open ring: within-region maximum', fontsize=5.7)
text(291, 542, 'Left triangle: TI <= 10$^{-5}$; unsigned effect', fontsize=5.7)
pd.DataFrame(maxima).to_csv(QA / 'Figure04B_display_regional_maxima.tsv',sep='\t',index=False)

# C: copied top12 animal-pseudobulk selection, retaining both nonnested BH families.
letter(5, 515, 'C')
top = read('figure_brain_top12_selection.tsv')
summary = read('brain_PB_119_context_summary.tsv')
sn = summary[summary.assay_modality == 'snRNA']
check = sn.sort_values(['n_FDR10','mast_unit_id'], ascending=[False,True]).head(12)
assert list(top.mast_unit_id) == list(check.mast_unit_id)
assert int(top.head(4).n_FDR10.sum()) == 1325
assert int(sn.n_FDR10.sum()) == 1524 and int(sn.n_arm_FDR10.sum()) == 252
ax = axis(142, 357, 134, 137)
y = np.arange(12)
import textwrap
labs = [display_index.loc[r.mast_unit_id,'figure_context_label'] for r in top.itertuples()]
ax.barh(y, top.n_GF_FDR10, color=GF, height=.63)
ax.barh(y, top.n_SPF_FDR10, left=top.n_GF_FDR10, color=SPF, height=.63)
ax.scatter(top.n_arm_FDR10, y, c='black', s=8, zorder=3)
for j,r in enumerate(top.itertuples()): ax.text(r.n_FDR10+5, j, str(r.n_FDR10), va='center', fontsize=5.6)
ax.set_yticks(y,labs,fontsize=6.0);ax.set_ylim(11.6,-.6);ax.set_xlim(0,462)
ax.set_xticks([0,200,400]);ax.set_xlabel('Gene-state associations (n)');clean(ax,'x')
leg = [Patch(color=GF,label='GF higher'),Patch(color=SPF,label='SPF higher'),Line2D([],[],marker='o',color='black',linestyle='',markersize=2.7,label='Neuronal-arm q < 0.10')]
ax.legend(handles=leg, frameon=False, loc='lower right', bbox_to_anchor=(1,.02), fontsize=5.1, handlelength=1.2, labelspacing=.4)
text(142, 502, 'Bars: within-context q < 0.10', fontsize=5.8)

# D: frozen14 recurrence genes. Number is number of states, never animal n.
letter(299, 515, 'D')
rec = read('figure_brain_recurrent_gene_selection.tsv')
counts = read('figure_brain_recurrent_gene_region_counts.tsv')
assert len(rec) == 14 and len(counts) == 36
ax = axis(368, 357, 133, 137)
for r in counts.itertuples():
    i = rec.gene.tolist().index(r.gene); j = REGIONS.index(r.region)
    color = {'SPF':SPF,'GF':GF,'Mixed':GRAY}[r.direction]
    ax.scatter(j,i,s=17+10*r.n_contexts,c=color,edgecolors='white',linewidths=.4,zorder=3)
    ax.text(j,i,str(r.n_contexts),ha='center',va='center',fontsize=5.5,color='white',zorder=4)
ax.set_xlim(-.5,5.5);ax.set_ylim(13.6,-.6)
ax.set_yticks(range(14),rec.gene,fontsize=6.1,fontstyle='italic')
ax.set_xticks(range(6),[SHORT[r] for r in REGIONS],fontsize=5.8)
ax.set_xlabel('Supported neuronal states (n)',fontsize=6.2);clean(ax,'both')
text(366, 502, 'Within-context q < 0.10', fontsize=5.8)

# E: exact existing18 genes x12 frozen screening-priority states, no new genes.
letter(5, 323, 'E')
effects = read('Figure5E_18gene_priority_state_effects.tsv')
genes = effects[['gene','display_order']].drop_duplicates().sort_values('display_order').gene.tolist()
state_order = ['M289','M299','M178','M179','M364','M361','M228','M232','M061','M046','M116','M119']
lookup = effects.set_index(['gene','mast_unit_id'])
arr = np.full((18,12),np.nan); primary=np.zeros((18,12),bool)
for i,gene in enumerate(genes):
    for j,state in enumerate(state_order):
        row=lookup.loc[(gene,state)]
        if str(row.tested).lower() == 'true':
            arr[i,j]=row.effect_SPF_minus_GF
            primary[i,j]=str(row.primary).lower() == 'true'
assert arr.shape == (18,12) and len(genes) == 18
expected_primary = boolean(effects.tested) & (effects.mast_FDR_within_unit < .05) & (effects.effect_SPF_minus_GF.abs() > .5)
assert np.array_equal(boolean(effects.primary), expected_primary)
ax = axis(66, 192, 340, 111)
im=ax.pcolormesh(np.arange(13)-.5,np.arange(19)-.5,np.ma.masked_invalid(arr),
    cmap=CMAP,vmin=-1.7,vmax=1.7,shading='flat',rasterized=False)
ax.set_xlim(-.5,11.5);ax.set_ylim(17.5,-.5)
yy,xx=np.where(primary);ax.scatter(xx,yy,c='#222222',s=3,linewidths=0)
ax.set_yticks(range(18),genes,fontsize=6,fontstyle='italic')
ax.set_xticks(range(12),[short[u] for u in state_order],rotation=45,ha='right',rotation_mode='anchor',fontsize=5.6)
ax.tick_params(length=0,pad=2)
for spine in ax.spines.values():spine.set_visible(False)
for x in np.arange(1.5,11,2):ax.axvline(x,color='white',lw=1.2)
for j,region in enumerate(REGIONS):
    ax.text((2*j+1)/12,1.025,SHORT[region],transform=ax.transAxes,ha='center',fontsize=6.2)
ax.axhline(7.5,color='white',lw=1);ax.axhline(11.5,color='white',lw=1)
cax=axis(425,226,7,60);cb=fig.colorbar(im,cax=cax,ticks=[-1.7,0,1.7]);cb.ax.tick_params(length=2,labelsize=6)
cb.solids.set_rasterized(False)
cb.set_label('MAST effect (SPF - GF)',fontsize=6,labelpad=4)
text(424,314,'Cell-level\nscreening',fontsize=6,va='top')
text(424,211,'\u2022 Primary screen call\n  q < 0.05; |effect| > 0.5',fontsize=5.6,va='top')
fig.patches.append(plt.Rectangle((424/W,190/H),7/W,7/H,transform=fig.transFigure,facecolor='#DEDEDE',edgecolor='none'))
text(434,190,'Not tested',fontsize=5.5)

# F: same programme aggregation and the same18 animal observations.
letter(5, 155, 'F')
conv=read('Figure5F_regional_pathway_convergence.tsv')
scores=read('Figure5F_animal_module_scores.tsv')
registry=read('Figure5F_animal_module_registry.tsv').sort_values('module_id')
themes=['Oxidative phosphorylation','Fatty-acid metabolism','Translation','Unfolded-protein response','mTORC1 signalling','Hormone / Ca2+ response','Neuron-projection development','Synapse organisation']
ax=axis(115,43,141,99)
for r in conv.itertuples():
    xx=REGIONS.index(r.tissue_or_region);yy=themes.index(r.pathway_theme)
    ax.scatter(xx,yy,s=9+6*r.n_states,c=[r.median_NES_SPF_minus_GF],cmap=CMAP,vmin=-2.5,vmax=2.5,edgecolors='white',linewidths=.4,zorder=3)
    if r.n_states>=2:ax.text(xx,yy,str(r.n_states),ha='center',va='center',fontsize=4.8,color='white' if abs(r.median_NES_SPF_minus_GF)>1.6 else '#333333')
ax.set_xticks(range(6),[SHORT[r] for r in REGIONS],fontsize=5.8)
ax.set_yticks(range(8),[x.replace('Neuron-projection','Neuron projection').replace('Unfolded-protein','Unfolded protein') for x in themes],fontsize=5.8)
ax.set_xlim(-.5,5.5);ax.set_ylim(7.5,-.5);ax.tick_params(length=0,pad=2)
ax.grid(color='#E8E8E8',lw=.4);ax.set_axisbelow(True)
for spine in ax.spines.values():spine.set_visible(False)
cax=axis(126,25,113,5)
cb=fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(-2.5,2.5),cmap=CMAP),cax=cax,orientation='horizontal',ticks=[-2.5,0,2.5])
cb.solids.set_rasterized(False)
cb.ax.tick_params(length=1.5,labelsize=5.5,pad=1)
cb.set_label('Median NES (SPF - GF)',fontsize=5.7,labelpad=1)
text(17,18,'GSEA q < 0.05; |NES| >= 1\nArea / numeral: states (n)',fontsize=5.6,va='center')
fig.savefig(ROOT/'Figure4a-f.pdf',dpi=400)
plt.close(fig)
