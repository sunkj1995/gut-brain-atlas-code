"""Current S4c/d vector recipes, adapted only for package-local inputs."""
from pathlib import Path
import csv, math
from collections import defaultdict
from statistics import mean
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor, Color
SRC=OUT=None
GF,SPF=HexColor('#0072B2'),HexColor('#D55E00')
INK,MUTED,GRID=HexColor('#222222'),HexColor('#666666'),HexColor('#d7d7d7')
REGIONS=['prefrontal_cortex','hippocampus','striatum','hypothalamus','brainstem','cerebellum']
NAMES=dict(zip(REGIONS,['Prefrontal cortex','Hippocampus','Striatum','Hypothalamus','Brainstem','Cerebellum']))
PALETTE=dict(zip(REGIONS,['#3B5BA9','#7A5195','#0087A8','#D95F5F','#4D908E','#F28E2B']))
def configure(source,output):
 global SRC,OUT,data,results
 SRC,OUT=Path(source),Path(output)
 counts=list(csv.DictReader((SRC/'S4c_animal_lineage_counts.tsv').open(),delimiter='\t'))
 rows=list(csv.DictReader((SRC/'S4c_composition_results.tsv').open(),delimiter='\t'))
 data=defaultdict(list)
 for r in counts:data[(r['lineage'],r['tissue_or_region'],r['analysis_label_v1_2_1'])].append(r)
 results={(r['lineage'],r['tissue_or_region'],r['analysis_label_v1_2_1']):r for r in rows}
 assert set(data)==set(results) and len(data)==30
 for k,vals in data.items():
  assert len(vals)==6 and len({r['canonical_animal_id'] for r in vals})==6
  for condition in ['GF','SPF']:
   subset=[r for r in vals if r['condition']==condition]
   assert len(subset)==3
   assert abs(mean(float(r['fraction']) for r in subset)-float(results[k][condition+'_mean_fraction']))<1e-12

def text(c, x, y, value, size=7, bold=False, color=INK, align='left'):
    c.setFont('ArialBold' if bold else 'Arial', size)
    c.setFillColor(color)
    {'left': c.drawString, 'center': c.drawCentredString, 'right': c.drawRightString}[align](x, y, str(value))

def diamond(c, x, y, radius, color):
    p = c.beginPath()
    p.moveTo(x, y + radius)
    for px, py in [(x + radius, y), (x, y - radius), (x - radius, y)]:
        p.lineTo(px, py)
    p.close()
    c.setStrokeColor(color)
    c.setLineWidth(.85)
    c.drawPath(p, stroke=1, fill=0)

def animal_plots(lineage, states, regions, maxima, filename):
    compact_gut = lineage == 'Epithelium'
    width, height, row_h = (265, 220, 28) if compact_gut else (565, 240, 32)
    c = canvas.Canvas(str(OUT / filename), pagesize=(width, height))
    c.setTitle(f'Animal-level within-lineage composition: {lineage}')
    left = 61 if compact_gut else 42
    gap = 8
    facet_w = (width - left - 8 - gap * (len(regions) - 1)) / len(regions)
    for j, region in enumerate(regions):
        x = left + j * (facet_w + gap)
        c.setFillColor(HexColor(PALETTE[region]))
        c.rect(x, height - 18, facet_w, 2, fill=1, stroke=0)
        # Regional names are facet coordinates, not independent panel titles.
        region_label = NAMES[region] if len(regions) == 3 else dict(zip(REGIONS, ['PFC', 'HIP', 'STR', 'HYP', 'BS', 'CB']))[region]
        text(c, x + facet_w / 2, height - 12, region_label, 6.5, bold=True, align='center')
    for i, state in enumerate(states):
        y = height - 37 - row_h * i
        text(c, left - 6, y - 1.5, state, 5.5 if compact_gut else 6.3, bold=True, align='right')
        for j, region in enumerate(regions):
            key = (lineage, region, state)
            x = left + j * (facet_w + gap)
            x0, x1 = x + 4, x + facet_w - 4
            if results[key]['eligible'].upper() != 'TRUE':
                c.setStrokeColor(HexColor('#b5b5b5'))
                c.setDash(2, 2)
                c.setLineWidth(.65)
                c.rect(x - 1, y - 8.5, facet_w + 2, 19, fill=0, stroke=1)
                c.setDash()
            for fraction in [0, .5, 1]:
                xp = x0 + (x1 - x0) * fraction
                c.setStrokeColor(HexColor('#eeeeee'))
                c.setLineWidth(.35)
                c.line(xp, y - 8, xp, y + 9)
                tick = maxima[i] * fraction
                text(c, xp, y - 16.5, f'{tick:g}', 5.5, color=MUTED, align='center')
            for condition, color, cy in [('GF', GF, y + 4.5), ('SPF', SPF, y - 4.5)]:
                subset = sorted([r for r in data[key] if r['condition'] == condition], key=lambda r: r['canonical_animal_id'])
                values = [float(r['fraction']) * 100 for r in subset]
                c.setFillColor(color)
                for n, value in enumerate(values):
                    xp = x0 + (x1 - x0) * value / maxima[i]
                    c.circle(xp, cy + [-1.5, 0, 1.5][n], 1.35, stroke=0, fill=1)
                diamond(c, x0 + (x1 - x0) * mean(values) / maxima[i], cy, 2.5, color)
            c.setStrokeColor(GRID)
            c.setLineWidth(.45)
            c.line(x0, y - 9, x1, y - 9)
    legend_y = 8 if compact_gut else 23
    legend_left = 8 if compact_gut else left
    for x, condition, color in [(legend_left, 'GF', GF), (legend_left + 28, 'SPF', SPF)]:
        c.setFillColor(color)
        c.circle(x + 2, legend_y + 2, 1.8, stroke=0, fill=1)
        text(c, x + 8, legend_y - .5, condition, 5.5)
    c.setFillColor(INK)
    c.circle(legend_left + 68, legend_y + 2, 1.35, stroke=0, fill=1)
    text(c, legend_left + 74, legend_y - .5, 'Registered ID', 5.0)
    diamond(c, legend_left + 126, legend_y + 2, 2.5, INK)
    text(c, legend_left + 132, legend_y - .5, 'Mean', 5.5)
    if compact_gut:
        text(c, width - 8, legend_y - .5, 'Fraction (%)', 5.5, color=MUTED, align='right')
    else:
        text(c, left, 9, 'Within-lineage fraction (%)  |  Row scales differ; scales match across sites within each row.', 6, color=MUTED)
    c.save()

def stable_state_plots(lineage, filename, width, height, columns):
    all_results = list(csv.DictReader((SRC / 'S4d_subcluster_results.tsv').open(), delimiter='\t'))
    all_counts = list(csv.DictReader((SRC / 'S4d_subcluster_counts.tsv').open(), delimiter='\t'))
    selected = [r for r in all_results if r['lineage'] == lineage and r['eligible'].upper() == 'TRUE']
    region_order = REGIONS if lineage != 'Epithelium' else ['cecum', 'colon', 'ileum']
    selected.sort(key=lambda r: (region_order.index(r['tissue_or_region']), r['analysis_label_v1_2_1'], r['frozen_subcluster_v1_2_1']))
    by_state = defaultdict(list)
    for r in all_counts:
        by_state[r['frozen_subcluster_v1_2_1']].append(r)
    c = canvas.Canvas(str(OUT / filename), pagesize=(width, height))
    c.setTitle(f'Animal-level parent-relative fractions of frozen subclusters: {lineage}')
    rows_per_column = math.ceil(len(selected) / columns)
    row_h = (height - 43) / rows_per_column
    column_w = width / columns
    label_w = 161 if lineage == 'Neurons' else 99
    labels = dict(zip(REGIONS, ['PFC', 'HIP', 'STR', 'HYP', 'BS', 'CB']))
    labels.update(cecum='Cecum', colon='Colon', ileum='Ileum')
    for column in range(columns):
        xleft = column * column_w + label_w + 9
        xright = (column + 1) * column_w - 13
        for value in [0, 50, 100]:
            xp = xleft + (xright - xleft) * value / 100
            c.setStrokeColor(HexColor('#e8e8e8'))
            c.setLineWidth(.35)
            c.line(xp, 36, xp, height - 9)
            text(c, xp, 27, value, 5.5, color=MUTED, align='center')
        text(c, (xleft + xright) / 2, 18, 'Within-parent fraction (%)', 5.5, color=MUTED, align='center')
    for index, r in enumerate(selected):
        column, row = index // rows_per_column, index % rows_per_column
        xleft = column * column_w + label_w + 9
        xright = (column + 1) * column_w - 13
        y = height - 14 - row_h * row
        scid = r['frozen_subcluster_v1_2_1'].split('::')[-1]
        label = f"{labels[r['tissue_or_region']]} {r['analysis_label_v1_2_1']} {scid}"
        text(c, xleft - 6, y - 1.6, label, 5.7 if lineage == 'Neurons' else 6, align='right')
        rows = by_state[r['frozen_subcluster_v1_2_1']]
        assert len(rows) == 6
        for condition, color, cy in [('GF', GF, y + 2.6), ('SPF', SPF, y - 2.6)]:
            obs = sorted([ob for ob in rows if ob['condition'] == condition], key=lambda ob: ob['canonical_animal_id'])
            values = [float(ob['fraction']) * 100 for ob in obs]
            assert len(values) == 3
            assert abs(mean(values) / 100 - float(r[condition + '_mean_fraction'])) < 1e-12
            c.setFillColor(color)
            for animal, value in enumerate(values):
                c.circle(xleft + (xright - xleft) * value / 100, cy + [-1.1, 0, 1.1][animal], 1.2, stroke=0, fill=1)
            diamond(c, xleft + (xright - xleft) * mean(values) / 100, cy, 2.3, color)
    for x, condition, color in [(9, 'GF', GF), (34, 'SPF', SPF)]:
        c.setFillColor(color)
        c.circle(x, 7.5, 1.5, stroke=0, fill=1)
        text(c, x + 6, 5.5, condition, 5.5)
    c.setFillColor(INK)
    c.circle(73, 7.5, 1.2, stroke=0, fill=1)
    text(c, 79, 5.5, 'Registered ID', 5.0)
    diamond(c, 127, 7.5, 2.3, INK)
    text(c, 134, 5.5, 'Equal-weight mean', 5.5)
    c.save()
    return len(selected)
