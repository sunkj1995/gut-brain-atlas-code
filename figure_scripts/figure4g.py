"""Preserve final Figure 4 artwork, add composition g, retain scores as support.

Existing inferential results are reused exactly. Displaced painting operations
are removed rather than hiding an old version behind an opaque overlay.
"""
from pathlib import Path
import json
import hashlib
import shutil
import numpy as np
import pandas as pd
import pymupdf as fitz
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from docx import Document
from pypdf import PdfReader, PdfWriter
from pypdf.generic import ContentStream

OUT = Path(__file__).resolve().parents[1]
from plot_paths import DATA, OUTPUT
COMP=DATA/'Figure4'
OUT=OUTPUT
GF, SPF = '#0072B2', '#D55E00'
plt.rcParams.update({'font.family': 'Arial', 'font.size': 6.5, 'axes.labelsize': 6.2,
    'xtick.labelsize': 6, 'ytick.labelsize': 6, 'axes.linewidth': .5,
    'pdf.fonttype': 42, 'ps.fonttype': 42, 'axes.spines.top': False,
    'axes.spines.right': False, 'savefig.facecolor': 'white'})

counts = pd.read_csv(COMP / 'Neuronal_total_nuclei_all336_animal_values.tsv', sep='\t')
results = pd.read_csv(COMP / 'Neuronal_total_nuclei_all56_results.tsv', sep='\t')
compare = pd.read_csv(COMP / 'PFC_two_analysis_comparison.tsv', sep='\t')
units = ['M284', 'M298']
g_counts = counts[counts.mast_unit_id.isin(units)].copy()
g_results = results[results.mast_unit_id.isin(units)].copy()
assert set(results.loc[results.BH_global157 < .10, 'mast_unit_id']) == set(units)
assert len(g_counts) == 12 and g_counts.groupby(['mast_unit_id', 'condition']).size().eq(3).all()
assert set(g_counts.tissue_or_region) == {'prefrontal_cortex'}
assert np.allclose(g_counts.fraction, g_counts.n_profiles / g_counts.denominator_all_retained_profiles)
for u in units:
    result = g_results[g_results.mast_unit_id.eq(u)].iloc[0]
    for condition in ['GF', 'SPF']:
        observed = g_counts[g_counts.mast_unit_id.eq(u) & g_counts.condition.eq(condition)]
        assert np.isclose(observed.fraction.mean(), result[f'{condition}_mean_fraction'])
def points(ax, data, column, size=11):
    for j, condition, color in [(0, 'GF', GF), (1, 'SPF', SPF)]:
        values = data[data.condition.eq(condition)].sort_values('canonical_animal_id')[column].to_numpy()
        assert len(values) == 3
        ax.scatter(j + np.array([-.08, 0, .08]), values, s=size, c=color, edgecolors='white', linewidths=.35, zorder=3, clip_on=False)
        ax.plot([j-.21, j+.21], [values.mean()]*2, color=color, lw=.9)
    ax.set_xlim(-.45, 1.45)
    ax.set_xticks([0, 1], ['GF', 'SPF'])
    ax.tick_params(length=2, width=.5, pad=2)
    ax.grid(axis='y', color='#e8e8e8', lw=.4, zorder=0)
    ax.set_axisbelow(True)

pw, ph = 510.2359924316406-278, 731-570
fig = plt.figure(figsize=(pw/72, ph/72))
fig.text(21/pw, (ph-13)/ph, 'g', fontsize=8, weight='bold')
fig.text(135/pw, (ph-14)/ph, 'PFC | snRNA-seq', ha='center', fontsize=6.4)
names = ['CNU-LGE GABA', 'Frmd7 GABAergic\nneurons']
for k, unit in enumerate(units):
    x = 38 + 101*k
    data = g_counts[g_counts.mast_unit_id.eq(unit)].copy()
    data['percent'] = data.fraction * 100
    result = g_results[g_results.mast_unit_id.eq(unit)].iloc[0]
    fig.text((x+36)/pw, (ph-28)/ph, names[k], ha='center', va='top', fontsize=6.2, linespacing=1.05)
    ax = fig.add_axes([x/pw, 36/ph, 73/pw, 66/ph])
    points(ax, data, 'percent')
    ax.set_ylim(0, 21)
    ax.set_yticks([0, 10, 20])
    if k == 0:
        ax.set_ylabel('Fraction of all nuclei (%)', fontsize=6.1, labelpad=2)
    else:
        ax.set_yticklabels([])
    ax.text(.5, 1.08, f'$q_{{157}}$ = {result.BH_global157:.3f}', transform=ax.transAxes, ha='center', fontsize=6.1)
fig.text(135/pw, 12/ph, 'Within-neuron q143 = 0.258 (both)', ha='center', fontsize=5.8)
fig.text(135/pw, 3/ph, '3 GF + 3 SPF; bars: animal means', ha='center', fontsize=5.6)
panel_path = OUT/'Figure4g.pdf'
fig.savefig(panel_path, transparent=True)

plt.close(fig)
