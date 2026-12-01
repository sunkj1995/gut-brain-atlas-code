from pathlib import Path
from plot_paths import OUTPUT
import numpy as np

OUT=OUTPUT
source=Path(__file__).with_name('extended2_3.py')
source_code=source.read_text(encoding='utf-8')
env={'__file__':str(source)}
exec(compile(source_code[:source_code.index('# S2:')],str(source),'exec'),env)
plt = env['plt']
phase = 2
target = None

def box(x,y):
    if phase == 2:
        if y < 50: return (0,0,180,50), (0,0,180,36)
        if y < 139: return (0,52,180,86), (0,40,180,61)
        if x < 98: return (0,140,98,53), (0,105,76,38)
        return (98,140,82,53), (0,145,76,38)
    if phase == 3:
        if y < 95: return (0,0,180,95), (78,105,102,78)
        if y < 140: return (0,99,180,40), (0,187,180,27)
        return (0,140,180,49), (0,214,180,30)
    if phase == 4:
        if y >= 92: return (0,95,180,79), (120,0,60,60)
        if x < 63: return (0,0,62,90), (0,0,40,60)
        return (65,0,115,90), (40,0,80,60)
    if y < 68: return (0,0,180,64), (0,60,180,62)
    if x < 105: return (0,68,105,126), (0,122,105,125)
    if y < 116: return (110,68,70,48), (110,122,70,47)
    return (105,116,75,78), (105,169,75,78)

def coord(x,y):
    (a,b,w,h),(c,d,v,z)=box(x,y)
    return c+(x-a)*v/w, d+(y-b)*z/h, v/w, z/h

def axes(fig,x,y,w,h):
    xx,yy,sx,sy=coord(x,y)
    if phase == 4 and y < 92 and x < 63: xx += 1.2
    if phase == 4 and y >= 92: xx,yy,w,h,sx,sy=154,6,23,43,1,1
    ax=fig.add_axes([xx/180,1-(yy+h*sy)/247,w*sx/180,h*sy/247])
    return ax

def txt(fig,x,y,s,**kw):
    xx,yy,_,_=coord(x,y)
    if phase==2 and s.startswith('Segments:'):
        xx,yy=136,91
        s='Segments: six animal-omission fits;\nnumbers: direction-matching /\nretained fits.'
    if phase==4 and s.startswith('* Complete-family'):
        xx,yy=41,49
        s='* Complete-family BH q < 0.10;\nother rows: nominal P < 0.05.'
    if phase==4 and s.startswith('Model segments'):
        xx,yy=41,54
        s='Model segments join zero to effects;\nanimal ranges are descriptive.'
    return fig.text(xx/180,1-yy/247,s,va=kw.pop('va','top'),fontsize=kw.pop('fontsize',6),**kw)

def letter(fig,x,y,s):
    new = chr(ord(s)+(4 if phase==3 else 3 if phase==5 else 0))
    return txt(fig,x,y,new,fontsize=8,fontweight='bold')

env.update(figure=lambda h:target, axes=axes, txt=txt, letter=letter, save=lambda *args:None)

for ed, phases in [(2,[2,3]),(3,[4,5])]:
    target=plt.figure(figsize=(180/25.4,247/25.4))
    for phase in phases:
        start=source_code.index(f'# S{phase}:')
        end=source_code.index(f'# S{phase+1}:') if phase<5 else len(source_code)
        chunk=source_code[start:end]
        if phase==3:
            chunk=chunk.replace("DE genes (joint BH q < 0.10; log-scaled count axis)", "DE genes (joint BH q < 0.10;\\nlog-scaled count axis)")
        if phase==4:
            chunk=chunk.replace("[state(r.mast_unit_id)+(' *' if r.BH_global157<.1 else '') for r in selected.itertuples()]", "[textwrap.fill(state(r.mast_unit_id)+(' *' if r.BH_global157<.1 else ''),31) for r in selected.itertuples()]")
            chunk=chunk.replace("Broad-group composition log2FC (SPF / GF)", "Broad-group composition\\nlog2FC (SPF / GF)")
        exec(chunk,env)
    target.savefig(OUT/f'Extended_Data_Figure_{ed:02}.pdf',dpi=600,metadata={'CreationDate':None,'ModDate':None})
    plt.close(target)

