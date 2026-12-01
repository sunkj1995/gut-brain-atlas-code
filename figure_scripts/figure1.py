"""Render current atlas summaries in the author's original Figure 1 arrangement."""
from pathlib import Path
import argparse, csv, hashlib, json, math, os
from collections import defaultdict

from plot_paths import DATA, OUTPUT
src=DATA/'Figure1'
out=OUTPUT
from matplotlib import font_manager
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor, Color
import pymupdf as fitz

for name,weight,style in [('Arial','normal','normal'),('ArialBold','bold','normal'),('ArialItalic','normal','italic')]:
    font=font_manager.findfont(font_manager.FontProperties(family=['Arial','DejaVu Sans'],weight=weight,style=style),fallback_to_default=False)
    pdfmetrics.registerFont(TTFont(name,font))
W,H=510.2362,676.156
COLORS={'Neuron':'#3B528B','OPC/Oligodendrocyte':'#6A51A3','Astrocyte':'#1B9E77','Microglia':'#E66101',
 'Endothelial':'#009E73','Fibroblast/Pericyte/SMC':'#E6AB02','Peripheral glia':'#00A6B2','Choroid plexus':'#7A7A7A',
 'Ependymal':'#66A61E','Barrier-associated epithelium':'#C49A00','Epithelial':'#CC79A7','Other myeloid':'#A6761D',
 'Neutrophil':'#D55E00','NK/T':'#56B4E9','B/Plasma':'#0072B2','HSPC':'#8C564B','Erythroid':'#B2182B',
 'Neuroendocrine':'#966135','Neural/glial ambiguous':'#BDBDBD'}
TISSUES=['prefrontal_cortex','hippocampus','striatum','hypothalamus','brainstem','cerebellum','ileum','cecum','colon','PBMC','skull_bone_marrow']
TCOLORS=dict(zip(TISSUES,['#3B5BA9','#7A5195','#0087A8','#D95F5F','#4D908E','#F28E2B','#2A9D62','#86B857','#B98B1D','#D45087','#6F4E7C']))
TLABELS=dict(zip(TISSUES,['PFC','HIP','STR','HYP','BS','CB','Ileum','Cecum','Colon','PBMC','Skull BM']))
LONG=dict(zip(TISSUES,['Prefrontal cortex','Hippocampus','Striatum','Hypothalamus','Brainstem','Cerebellum','Ileum','Cecum','Colon','PBMC','Skull BM']))
SHORT={'OPC/Oligodendrocyte':'OPC/Oligodendrocyte','Fibroblast/Pericyte/SMC':'Fib / Pericyte / SMC','Barrier-associated epithelium':'Barrier-associated epith.'}
COLSHORT={'OPC/Oligodendrocyte':'OPC/Oligo','Fibroblast/Pericyte/SMC':'Fib/Per/SMC','Barrier-associated epithelium':'Barrier epith.'}
GROUPS=[('Neural and glial',['Neuron','OPC/Oligodendrocyte','Astrocyte','Microglia','Peripheral glia'],'#E9EFF6'),
 ('Vascular and barrier',['Endothelial','Fibroblast/Pericyte/SMC','Choroid plexus','Ependymal','Barrier-associated epithelium'],'#EDF4F0'),
 ('Epithelial / endocrine',['Epithelial','Neuroendocrine'],'#F8EBF0'),
 ('Immune and haematopoietic',['Other myeloid','Neutrophil','NK/T','B/Plasma','HSPC','Erythroid'],'#F5F0E9')]
ORDER=[name for _,names,_ in GROUPS for name in names]+['Neural/glial ambiguous']
DISPLAY_E_ORDER=[name for name in ORDER if name!='Neural/glial ambiguous']
inputs=[]
def read(name):
    path=src/name;inputs.append(path)
    with path.open(encoding='utf-8-sig',newline='') as stream:return list(csv.DictReader(stream,delimiter='\t'))
points=read('Figure1BCD_source_data.tsv');erows=read('Figure1E_source_data.tsv')
frows=read('Figure1F_source_data.tsv');grows=read('Figure1G_source_data.tsv')
ematrix=read('Figure1E_full_marker_matrix.tsv')
assert len(points)==29784
assert sum(int(r['n_cells']) for r in frows)==sum(int(r['n_cells']) for r in grows)==985486
assert set(r['display_class'] for r in frows)==set(ORDER)
assert all(float(r['coverage_fraction'])==1 for r in erows)
assert all(0<=float(r['fraction_expressing'])<=1 for r in erows)

c=canvas.Canvas(str(out/'numerical_panels.pdf'),pagesize=(W,H),pageCompression=1)
c.setAuthor('');c.setTitle('Figure 1')
def text(x,y,s,size=6,font='Arial',color='#252525',anchor='left',angle=0):
    c.saveState();c.translate(x,H-y);c.rotate(angle);c.setFillColor(HexColor(color));c.setFont(font,size)
    {'left':c.drawString,'center':c.drawCentredString,'right':c.drawRightString}[anchor](0,0,str(s));c.restoreState()
def rect(x,y,w,h,color):
    c.setFillColor(HexColor(color) if isinstance(color,str) else color);c.rect(x,H-y-h,w,h,stroke=0,fill=1)
def dot(x,y,r,color):
    c.setFillColor(HexColor(color) if isinstance(color,str) else color);c.circle(x,H-y,r,stroke=0,fill=1)
def line(x1,y1,x2,y2,color='#CAD3DC',width=.3):
    c.setStrokeColor(HexColor(color));c.setLineWidth(width);c.line(x1,H-y1,x2,H-y2)
def mix(a,b,t):
    a,b=HexColor(a),HexColor(b);t=max(0,min(1,t));return Color(a.red+(b.red-a.red)*t,a.green+(b.green-a.green)*t,a.blue+(b.blue-a.blue)*t)
def seq(v):return mix('#EDF2F6','#153F5C',v/8)
def div(v):return mix('#F5F5F5','#B2182B',v/4) if v>=0 else mix('#F5F5F5','#2166AC',-v/4)
def letter(x,y,s):text(x,y,s,11,'ArialBold')

# B-D: same coordinates, same displayed identities and point order.
xv=[float(r['UMAP_1']) for r in points];yv=[float(r['UMAP_2']) for r in points]
xmin,xmax,ymin,ymax=min(xv),max(xv),min(yv),max(yv)
for index,(left,key,palette) in enumerate([(7,'tissue_or_region',TCOLORS),(174,'condition',{'GF':'#0072B2','SPF':'#D55E00'}),(316,'proposed_display_class',COLORS)]):
    letter(left-3,207,'bcd'[index]);scale=min(109/(xmax-xmin),102/(ymax-ymin))
    dx=left+(109-scale*(xmax-xmin))/2;dy=215+(102-scale*(ymax-ymin))/2
    for r in points:dot(dx+(float(r['UMAP_1'])-xmin)*scale,dy+(ymax-float(r['UMAP_2']))*scale,.235,palette[r[key]])
    line(left+6,317,left+18,317,'#333333',.45);line(left+6,317,left+6,305,'#333333',.45)
    text(left+21,319,'UMAP 1',4.8);text(left+3,307,'UMAP 2',4.8,angle=90)
y=215
for group,sites in [('BRAIN',TISSUES[:6]),('GUT',TISSUES[6:9]),('PERIPHERAL',TISSUES[9:])]:
    text(124,y,group,5.5,'ArialBold',color='#596579');y+=7
    for site in sites:
        dot(125,y-1.5,1.1,TCOLORS[site]);text(128,y,LONG[site],5.1);y+=7
    y+=2
for i,(label,color) in enumerate([('SPF','#D55E00'),('GF','#0072B2')]):
    dot(287,218+i*8,1.3,color);text(291,220+i*8,label,5.2)
for i,name in enumerate(COLORS):
    y=214+i*5.6;dot(430,y-1.3,1.15,COLORS[name]);text(434,y,SHORT.get(name,name),5.0)

# E: 18 displayed classes from the complete 19-class reference matrix.
# The original 37 owner-marker pairs register display columns; all points use ematrix.
letter(4,343,'e')
lookup={(r['display_class'],r['gene']):r for r in ematrix}
cols=[(name,r['gene']) for _,names,_ in GROUPS for name in names for r in sorted(erows,key=lambda r:int(r['marker_order'])) if r['display_class']==name]
assert len(cols)==len(erows)==37
assert len({gene for _,gene in cols})==35
assert len(lookup)==len(ematrix)==19*35
assert set(lookup)=={(name,gene) for name in ORDER for _,gene in cols}
class_n={name:sum(int(r['n_cells']) for r in frows if r['display_class']==name) for name in ORDER}
for r in ematrix:
    n=int(r['n_cells']);detected=int(r['n_expressing'])
    assert n==class_n[r['display_class']] and 0<=detected<=n
    assert float(r['coverage_fraction'])==1
    assert abs(float(r['fraction_expressing'])-detected/n)<1e-10
    assert abs(float(r['mean_ln1p_normalized_expression'])-float(r['sum_ln1p_normalized_expression'])/n)<1e-8
    assert all(math.isfinite(float(r[k])) for k in ['mean_ln1p_normalized_expression','gene_zscore','gene_zscore_clipped'])
    assert abs(float(r['gene_zscore_clipped'])-max(-.5,min(2.5,float(r['gene_zscore']))))<1e-10
for gene in {gene for _,gene in cols}:
    z=[float(lookup[(name,gene)]['gene_zscore']) for name in ORDER]
    assert abs(sum(z)/len(z))<1e-8 and abs(sum(v*v for v in z)/(len(z)-1)-1)<1e-8

def marker_color(z):return mix('#EDF2F6','#153F5C',(z+.5)/3)
def marker_dot(x,y,r,color):
    c.setFillColor(color);c.setStrokeColor(HexColor('#91A3AE'));c.setLineWidth(.16)
    c.circle(x,H-y,r,stroke=1,fill=1)

pitch=364/len(cols);left=91;top=375.3;rh=6.6
bottom=top+(len(DISPLAY_E_ORDER)-.5)*rh
cursor=0;group_boundaries=[left]
for label,names,color in GROUPS:
    ncols=sum(1 for name,_ in cols if name in names)
    rect(left+cursor*pitch,332,ncols*pitch,10,color)
    # Subtle group washes retain the grouped matrix at low expression levels.
    rect(left+cursor*pitch,top-rh/2,ncols*pitch,len(DISPLAY_E_ORDER)*rh,mix('#FFFFFF',color,.45))
    if label=='Epithelial / endocrine':
        text(left+(cursor+ncols/2)*pitch,336.5,'Epithelial /',4.4,'ArialBold',anchor='center')
        text(left+(cursor+ncols/2)*pitch,341,'endocrine',4.4,'ArialBold',anchor='center')
    else:text(left+(cursor+ncols/2)*pitch,339,label,5.4,'ArialBold',anchor='center')
    for name in names:
        k=sum(1 for n,_ in cols if n==name)
        rect(left+cursor*pitch,369,k*pitch,3,COLORS[name])
        text(left+(cursor+k/2)*pitch,366,COLSHORT.get(name,name),5.2,angle=35)
        cursor+=k
    group_boundaries.append(left+cursor*pitch)
# Paint every background and grid line before circles to preserve the full dot area.
for i in range(len(DISPLAY_E_ORDER)+1):
    y=top+(i-.5)*rh;line(left,y,left+364,y,'#DCE3E9',.18)
for j in range(len(cols)+1):
    x=left+j*pitch;line(x,top-rh/2,x,bottom,'#E2E7EC',.18)
for x in group_boundaries:line(x,top-rh/2,x,bottom,'#ADBCC8',.45)
for n in [5,10,12,18]:
    y=top+(n-.5)*rh;line(left,y,left+364,y,'#ADBCC8',.4)
for i,name in enumerate(DISPLAY_E_ORDER):
    y=top+i*rh
    text(left-4,y+1.7,SHORT.get(name,name),5.3,anchor='right')
    for j,(_,gene) in enumerate(cols):
        r=lookup[(name,gene)];fraction=float(r['fraction_expressing'])
        if fraction>0:marker_dot(left+(j+.5)*pitch,y,2.45*math.sqrt(fraction),marker_color(float(r['gene_zscore_clipped'])))
for j,(_,gene) in enumerate(cols):text(left+(j+.5)*pitch,506-rh,gene,5.6,'ArialItalic',anchor='right',angle=55)
text(467,350,'Scaled mean',5.0);text(467,356,'expression',5.0);text(467,362,'(z score)',5.0)
for k in range(80):rect(468,370+k*.42,4,.43,marker_color(2.5-k/79*3))
for val in [2.5,1,-.5]:text(476,372+(2.5-val)/3*33.2,f'{val:g}',5.2)
text(467,421,'Expressing',5.0);text(467,427,'fraction',5.0)
for i,v in enumerate([.1,.3,.6,.9]):marker_dot(470,437+i*10,2.45*math.sqrt(v),HexColor('#7795A7'));text(477,439+i*10,f'{v:.0%}',5.2)

# F: current descriptive composition, pooled modalities as documented.
letter(4,539,'f');fx=87;fy=555;fw=99;fp=fw/11;fr=5.3
fmap={(r['tissue_or_region'],r['display_class']):r for r in frows}
for i,name in enumerate(ORDER):
    y=fy+i*fr;rect(fx,y-fr/2,fw,fr,'#F1F4F8' if i%2==0 else '#FAFBFC')
for i,name in enumerate(ORDER):
    y=fy+i*fr
    text(fx-3,y+1.5,SHORT.get(name,name),4.9,anchor='right')
    for j,site in enumerate(TISSUES):
        r=fmap[(site,name)];n=int(r['n_cells'])
        if n:dot(fx+(j+.5)*fp,y,3.5*math.sqrt(float(r['within_site_fraction'])),div(float(r['log2_observed_expected'])))
for j,site in enumerate(TISSUES):
    rect(fx+j*fp,548,fp,2.8,TCOLORS[site]);text(fx+(j+.5)*fp,657,TLABELS[site],5.1,anchor='right',angle=55)
text(114,545,'Brain',5.0,anchor='center');text(155,545,'Gut',5.0,anchor='center')
text(179,539,'PBMC',4.6,anchor='center');text(179,545,'Skull BM',4.6,anchor='center')
text(192,553,'Within-site',4.6);text(192,559,'fraction',4.6)
for i,v in enumerate([.01,.1,.3,.6]):dot(196,567+i*8,3.5*math.sqrt(v),'#799AA8');text(202,568.5+i*8,f'{v:.0%}',4.6)
for k in range(70):rect(195,608+k*.46,3.5,.47,div(4-k/69*8))
text(201,611,'≥4',4.7);text(201,626,'0',4.7);text(201,642,'≤−4',4.7)
text(191,644,'log2 O/E',4.6,angle=90)

# G: original horizontal proportions + adjacent profile-count bars.
letter(225,539,'g')
blocks=['Brain scRNA','Brain snRNA','Gut scRNA','PBMC scRNA','Skull BM scRNA']
gmap={(r['block'],r['condition'],r['display_class']):r for r in grows}
gx=281;gw=105;countx=392;countw=27
for bi,block in enumerate(blocks):
    for ci,condition in enumerate(['SPF','GF']):
        row=bi*2+ci;y=555+row*10.1;total=sum(int(gmap[(block,condition,name)]['n_cells']) for name in ORDER)
        text(gx-3,y+2.1,block+' '+condition,5.1,anchor='right');x=gx
        for name in COLORS:
            r=gmap[(block,condition,name)];w=float(r['fraction'])*gw
            if w:rect(x,y-3.2,w,6.4,COLORS[name])
            x+=w
        assert abs(x-gx-gw)<1e-8
        rect(countx,y-3.2,total/210000*countw,6.4,'#858C91');text(countx+total/210000*countw+1.3,y+1.7,f'{total/1000:.1f}k',4.1)
for val in [0,25,50,75,100]:
    x=gx+gw*val/100;line(x,650,x,652,'#555555',.4);text(x,659,val,4.8,anchor='center')
for val in [0,100,200]:text(countx+countw*val/210,659,val,4.5,anchor='center')
text(gx+gw/2,669,'Cell-class composition (%)',5.4,anchor='center');text(countx+countw/2,669,'Profiles (×10³)',4.9,anchor='center')
for i,name in enumerate(COLORS):
    y=554+i*5.1;rect(440,y-2.5,2.5,2.5,COLORS[name]);text(444,y,SHORT.get(name,name),4.4)
c.showPage();c.save()
