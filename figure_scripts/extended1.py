"""Redraw Supplementary Figure 1 from the submitted numerical sources."""
from collections import Counter
from io import BytesIO, StringIO
from pathlib import Path
from zipfile import ZipFile
import csv
import hashlib
import json
import math
import statistics

from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor, Color, white
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from pypdf import PdfReader

from plot_paths import DATA, OUTPUT
WORK=OUTPUT
NAMES = {
    'libraries': 'Supplementary_Data_3/global/atlas/ED1A_source.tsv',
    'contexts': 'Supplementary_Data_3/global/atlas/ED3D_source.tsv',
    'detection': 'Supplementary_Data_3/global/atlas/ED3E_source.tsv',
    'eligible': 'Supplementary_Data_3/global/Supplementary_Fig1_analysis_coverage_source.tsv',
}
WORK.mkdir(parents=True, exist_ok=True)
sources = {}
locators = []
for key,member in NAMES.items():
    filename=Path(member).name
    raw=(DATA/'ED1'/filename).read_bytes()
    sources[key]=list(csv.DictReader(StringIO(raw.decode('utf-8-sig')),delimiter='\t'))
    locators.append({'file':filename,'sha256':hashlib.sha256(raw).hexdigest()})

libraries, contexts, detection, eligible = (sources[k] for k in NAMES)
blocks = ['Brain scRNA', 'Brain snRNA', 'Gut scRNA', 'PBMC', 'Skull BM']
assert len(libraries) == 102 and sum(int(r['n_cells']) for r in libraries) == 985486
assert len(contexts) == 588 and len({r['analysis_label_v1_2_1'] for r in contexts}) == 175
assert sum(int(r['total_cells']) for r in contexts) == 985486
assert [sum(r['block'] == b for r in contexts) for b in blocks] == [202, 212, 129, 16, 29]
assert [sum(r['block'] == b and float(r['max_animal_fraction']) > .5 for r in contexts) for b in blocks] == [24,35,56,0,1]
det_count = Counter((r['block'], int(r['n_animals_detected'])) for r in contexts)
for row in detection:
    assert det_count[row['block'], int(row['n_animals_detected'])] == int(row['N'])
    assert math.isclose(float(row['fraction']), int(row['N']) / sum(r['block']==row['block'] for r in contexts))
assert len(eligible) == 157
assert Counter(r['arm'] for r in eligible) == {'Brain scRNA non-neuronal':63, 'Brain snRNA neuronal':56, 'Peripheral scRNA':38}
assert all(int(r['n_animals_detected']) == 6 for r in contexts if r['analysis_unit_v1_2_1'] in {u['analysis_unit_v1_2_1'] for u in eligible})

from matplotlib import font_manager
for name,weight in [('Arial','normal'),('Arial-Bold','bold')]:
    font=font_manager.findfont(font_manager.FontProperties(family=['Arial','DejaVu Sans'],weight=weight))
    pdfmetrics.registerFont(TTFont(name,font))
W, H = 180 / 25.4 * 72, 585
PDF = WORK / 'ED1a-d.pdf'
c = canvas.Canvas(str(PDF), pagesize=(W, H), pageCompression=1)
c.setTitle('Supplementary Figure 1 | Sampling and cellular coverage of the gut microbiota atlas')
c.setAuthor('')
c.setCreator('')
INK = HexColor('#22252A')
TEAL = HexColor('#247D88')
GF, SPF = HexColor('#0072B2'), HexColor('#D55E00')
GREY = HexColor('#E6E8EB')
sizes = []

def txt(x, y, s, size=7.2, color=INK, align='left', bold=False):
    sizes.append(size)
    c.setFillColor(color)
    c.setFont('Arial-Bold' if bold else 'Arial', size)
    {'left':c.drawString, 'right':c.drawRightString, 'center':c.drawCentredString}[align](x, y, str(s))

def mix(color, amount):
    return Color(1-(1-color.red)*amount, 1-(1-color.green)*amount, 1-(1-color.blue)*amount)

def rect(x,y,w,h,color,stroke=False):
    c.setFillColor(color)
    c.setStrokeColor(white if not stroke else GREY)
    c.setLineWidth(.35)
    c.rect(x,y,w,h,fill=1,stroke=int(stroke))

def line(x1,y1,x2,y2,color=GREY,width=.5,dash=()):
    c.setStrokeColor(color); c.setLineWidth(width); c.setDash(dash)
    c.line(x1,y1,x2,y2); c.setDash()

def bar(x,y,w,h,low,high,ticks,formatter):
    for k in range(120):
        rect(x+w*k/120,y,w/120+.04,h,mix(TEAL,.08+.92*k/119))
    for v in ticks:
        xx = x+w*(v-low)/(high-low)
        line(xx,y,xx,y-2,INK,.4)
        txt(xx,y-10,formatter(v),7,align='center')

# a: every retained library; unmeasured tissues remain visibly distinct from zero.
txt(10,569,'a',10,bold=True)
txt(94,568,'Retained profiles (×10³)',7.5)
sites = ['prefrontal_cortex','hippocampus','striatum','hypothalamus','brainstem','cerebellum','ileum','cecum','colon','PBMC','skull_bone_marrow']
site_labels = ['PFC','HIP','STR','HYP','BS','CB','Ileum','Cecum','Colon','PBMC','Skull BM']
animals = [f'{condition}_{modality}_{i}' for modality in ['sc','sn'] for condition in ['GF','SPF'] for i in range(1,4)]
values = {(r['canonical_animal_id'], r['tissue_or_region']):int(r['n_cells'])/1000 for r in libraries}
ax, top, cw, rh = 94, 555, 36, 12
for i, animal in enumerate(animals):
    yy = top-(i+1)*rh-(4 if i>=6 else 0)
    condition, modality, number = animal.split('_')
    txt(ax-6, yy+3.2, f'{condition} {number}',7.2,GF if condition=='GF' else SPF,align='right')
    for j, site in enumerate(sites):
        xx=ax+j*cw
        if (animal,site) in values:
            v=values[animal,site]
            t=max(0,min(1,(v-3)/12))
            rect(xx,yy,cw-.5,rh-.5,mix(TEAL,.08+.92*t))
            txt(xx+cw/2,yy+3.2,f'{v:.1f}',7.1,white if t>.64 else INK,align='center')
        else:
            rect(xx,yy,cw-.5,rh-.5,HexColor('#F3F4F5'))
            line(xx+13,yy+2,xx+22,yy+10,HexColor('#BEC4C9'),.6)
for label,yy in [('scRNA-seq',top-36),('snRNA-seq',top-112)]:
    c.saveState(); c.translate(42,yy); c.rotate(90); txt(0,0,label,7.3,align='center'); c.restoreState()
line(50,top-1,50,top-71,HexColor('#ABB3BB'),.6)
line(50,top-77,50,top-147,HexColor('#ABB3BB'),.6)
for j,label in enumerate(site_labels):
    txt(ax+(j+.5)*cw,394,label,7,align='center')
bar(111,378,130,6,3,15,[3,6,9,12,15],lambda v:str(v))
rect(290,377,10,8,HexColor('#F3F4F5')); line(292,378,298,384,HexColor('#BEC4C9'),.6)
txt(304,377,'Not sampled',7)

# b: all contexts, with a within-block denominator for color.
txt(10,347,'b',10,bold=True)
txt(88,346,'≥1 profile; 6 animals per cohort',7)
bx, by, bw, bh = 88, 330, 25, 16
for i,b in enumerate(blocks):
    yy=by-(i+1)*bh
    txt(bx-5, yy+4.5,b,7.1,align='right')
    total=sum(r['block']==b for r in contexts)
    for n in range(1,7):
        count=det_count[b,n]; frac=count/total
        rect(bx+(n-1)*bw,yy,bw-.5,bh-.5,mix(TEAL,.08+.92*frac))
        txt(bx+(n-.5)*bw,yy+4.5,count,7.1,white if frac>.62 else INK,align='center')
for n in range(1,7):
    txt(bx+(n-.5)*bw,238,n,7,align='center')
txt(bx+3*bw,225,'Animals detected (GF + SPF)',7,align='center')
bar(111,210,105,6,0,100,[0,50,100],lambda v:f'{v}%')
txt(163,187,'Contexts within each block',7,align='center')

# c: preserve every original maximum-fraction value; deterministic jitter affects only y.
txt(263,347,'c',10,bold=True)
cx, cy, plotw = 337, 330, 161
scale = lambda f:cx+plotw*(f-.15)/.87
for v in [1/6,.5]:
    line(scale(v),cy,scale(v),cy-80,HexColor('#89939C'),.6,(2,2))
for i,b in enumerate(blocks):
    yc=cy-(i+.5)*16
    txt(cx-6,yc-2.5,b,7.1,align='right')
    rows=[r for r in contexts if r['block']==b]
    c.setFillColor(HexColor('#59828A')); c.setFillAlpha(.55)
    for row in rows:
        code=int(hashlib.sha256(row['analysis_unit_v1_2_1'].encode()).hexdigest()[:8],16)
        offset=((code % 1001)/1000-.5)*10
        c.circle(scale(float(row['max_animal_fraction'])),yc+offset,.9,stroke=0,fill=1)
    c.setFillAlpha(1)
    median=statistics.median(float(r['max_animal_fraction']) for r in rows)
    line(scale(median),yc-5,scale(median),yc+5,INK,1.1)
for v,label in [(1/6,'1/6'),(.5,'50%'),(1.,'100%')]:
    txt(scale(v),238,label,7,align='center')
txt(cx+plotw/2,225,'Largest single-animal fraction',7,align='center')
txt(cx+plotw/2,214,'of all profiles in each context',7,align='center')

# d: every eligible context is counted exactly once.
txt(10,169,'d',10,bold=True)
lineages = ['Astro / ependymal','Epithelial','Immune / hematopoietic','Neuron','OPC / oligodendrocyte','Vascular / stromal']
colors = ['#4C78A8','#D6A23E','#59A14F','#C75B7A','#8E6BBD','#5DA5A2']
dcount=Counter((r['tissue_or_region'],r['lineage']) for r in eligible)
dx, dy, dw, dh = 128, 156, 33, 17
for i,(lineage,color) in enumerate(zip(lineages,colors)):
    yy=dy-(i+1)*dh
    txt(dx-5,yy+5,lineage,7.1,align='right')
    for j,site in enumerate(sites):
        count=dcount[site,lineage]
        rect(dx+j*dw,yy,dw-.5,dh-.5,mix(HexColor(color),.25) if count else HexColor('#F5F6F7'))
        if count:
            txt(dx+(j+.5)*dw,yy+5,count,7.4,align='center')
for j,label in enumerate(site_labels):
    txt(dx+(j+.5)*dw,42,label,7,align='center')
txt(dx+5.5*dw,25,'Eligible analysis contexts (n = 157)',7.3,align='center')
c.showPage(); c.save()

assert min(sizes) >= 7
page=PdfReader(PDF).pages[0]
assert len(PdfReader(PDF).pages)==1
assert math.isclose(float(page.mediabox.width), W,abs_tol=.01)
extracted=page.extract_text()
assert 'audit' not in extracted.lower() and 'frozen' not in extracted.lower()
assert not page['/Resources'].get('/XObject'), 'The deliverable should contain vector marks and text only.'
checks = {'retained_profiles':985486,'libraries':102,'fine_label_contexts':588,'unique_labels':175,
          'contexts_by_block':dict(Counter(r['block'] for r in contexts)),
          'contexts_over_half_from_one_animal':{b:sum(r['block']==b and float(r['max_animal_fraction'])>.5 for r in contexts) for b in blocks},
          'eligible_contexts':157,'eligible_by_arm':dict(Counter(r['arm'] for r in eligible)),
          'page_width_mm':180,'min_font_pt':min(sizes),'vector_only':True}
(WORK/'validation.json').write_text(json.dumps(checks,indent=2),encoding='utf-8')
