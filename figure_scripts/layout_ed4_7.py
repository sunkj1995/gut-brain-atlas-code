from plot_paths import OUTPUT
import pymupdf as pdf
W=180/25.4*72
def original(number):
    folder=OUTPUT.parent/'extended4_7'
    sources={4:folder/'ED4a-d.pdf',5:folder/'ED5a-f.pdf',6:folder/'ED5g-h_ED6a-b.pdf',
             7:OUTPUT.parent/'layout_ed7_8'/'Extended_Data_Figure_07.pdf'}
    doc=pdf.open(sources[number])
    p=doc[0]
    for b in p.get_text('dict')['blocks']:
        if 'lines' not in b:continue
        for line in b['lines']:
            for s in line['spans']:
                if len(s['text'])==1 and s['text'] in 'abcdefgh' and abs(s['size']-8)<.02:
                    p.add_redact_annot(pdf.Rect(s['bbox']),fill=None)
    p.apply_redactions(images=0,graphics=0,text=0)
    return doc

def letter(page,char,x,y):
    page.insert_text((x,y),char,fontname='hebo',fontsize=8,color=(0,0,0))

def place(page,source,clip,x,y):
    rect=pdf.Rect(clip)
    page.show_pdf_page(pdf.Rect(x,y,x+rect.width,y+rect.height),source,0,clip=rect)

def add_plot(page,path,x,y):
    d=pdf.open(path);place(page,d,d[0].rect,x,y);d.close()

def save(doc,num):
    path=OUTPUT/f'Extended_Data_Figure_{num:02d}.pdf'
    doc.save(path,garbage=4,deflate=True)
    doc.close()
    return path

sources={n:original(n) for n in (4,5,6,7)}
lineage=OUTPUT.parent/'lineages_ed4_6_7'
summary_paths={n:lineage/f'{n}_expression_summary.pdf' for n in ['Oligodendroglia','Neurons','Epithelium']}
def program_scores():return lineage/'neuronal_program_scores.pdf'
def epithelial_composition():return lineage/'epithelial_subcluster_composition.pdf'
d=pdf.open();p=d.new_page(width=W,height=670)
place(p,sources[4],(0,0,W,510),0,0)
for c,x,y in [('a',3,9),('b',245,9),('c',3,208),('d',3,386)]:letter(p,c,x,y)
add_plot(p,summary_paths['Oligodendroglia'],0,519)
letter(p,'e',3,527)
save(d,4)

d=pdf.open();p=d.new_page(width=W,height=640)
place(p,sources[5],(0,0,W,482),0,0)
for c,x,y in [('a',4,9),('b',259,9),('c',4,154),('d',259,154),('e',4,299),('f',259,299)]:letter(p,c,x,y)
place(p,sources[6],(0,0,W,136),0,494)
letter(p,'g',3,503);letter(p,'h',275,503)
save(d,5)

d=pdf.open();p=d.new_page(width=W,height=700)
place(p,sources[6],(0,140,W,401),0,0)
place(p,sources[6],(0,407,W,548),0,268)
add_plot(p,program_scores(),0,415)
add_plot(p,summary_paths['Neurons'],0,542)
for c,x,y in [('a',3,9),('b',3,277),('c',3,424),('d',3,551)]:letter(p,c,x,y)
save(d,6)

d=pdf.open();p=d.new_page(width=W,height=700)
place(p,sources[7],(0,0,300,226),0,0)
place(p,sources[7],(0,235,W,694),0,235)
place(p,sources[7],(300,199,W,222),300,199)
add_plot(p,epithelial_composition(),300,0)
add_plot(p,summary_paths['Epithelium'],300,107)
for c,x,y in [('a',3,9),('b',301,9),('c',301,114),('d',3,250),('e',224,250),('f',357,250)]:letter(p,c,x,y)
save(d,7)

