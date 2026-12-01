from pathlib import Path
import sys,os,json,shutil
import pandas as pd,numpy as np
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pymupdf as fitz
from plot_paths import DATA, OUTPUT
ROOT=OUTPUT
SOURCE=DATA/'Figure2'
features=pd.read_csv(SOURCE/'Figure2d_pathway_identity.tsv',sep='\t').sort_values('display_order')
nN=pd.read_csv(SOURCE/'Figure2d_direction_support.tsv',sep='\t')
assert len(features)==12 and len(nN)==96
labels=['SRP / translation genes','Steroid / lipid response','Oxidative phosphorylation','Allograft-assoc. immune genes',
'Cholesterol homeostasis','Unfolded protein response (H)','Unfolded protein response (R)','mTORC1-associated genes',
'Trans-synaptic signalling','Synapse organization','Nigral-development gene set','KRAS-upregulated genes']
mods=[f'CRM{i:02d}' for i in range(1,9)]
plt.rcParams.update({'font.family':'Arial','font.size':5.3,'pdf.fonttype':42,
 'axes.linewidth':.4,'xtick.major.width':.4,'ytick.major.width':.4,
 'text.color':'#25282B','axes.labelcolor':'#25282B','axes.edgecolor':'#25282B'})
fig,ax=plt.subplots(figsize=(235/72,158/72));fig.subplots_adjust(left=.46,right=.992,top=.95,bottom=.20)
ax.set_facecolor('#F7F7F7')
for i,f in enumerate(features.feature):
 for j,m in enumerate(mods):
  r=nN[(nN.feature==f)&(nN.response_module==m)].iloc[0]
  for col,dx,color in [('n_GF_negative',-.17,'#0072B2'),('n_SPF_positive',.17,'#D55E00')]:
   if r[col]>0:ax.scatter(j+dx,i,s=16*r[col]/r.N_testable,c=color,linewidths=.2,edgecolors='#555B60')
ax.set_ylim(11.6,-.6);ax.set_xlim(-.5,7.5);ax.set_yticks(range(12),labels,fontsize=5.1)
Ns=[nN[nN.response_module.eq(m)].N_testable.unique() for m in mods]
ax.set_xticks(range(8),[m.replace('CRM0','CRM')+'\nN='+('/'.join(map(str,v))) for m,v in zip(mods,Ns)],fontsize=4.6)
ax.tick_params(length=0,pad=2);ax.set_axisbelow(True);ax.grid(color='#DDDDDD',linewidth=.25)
for sp in ax.spines.values():sp.set_visible(False)
fig.text(.015,.095,'GF higher',color='#0072B2',fontsize=5.1);fig.text(.24,.095,'SPF higher',color='#D55E00',fontsize=5.1)
fig.text(.48,.095,'Circle area: supported n/N',fontsize=5.1)
for x,pct in [(.55,25),(.70,50),(.86,100)]:
 ax2=fig.add_axes([x,.025,.1,.045]);ax2.scatter([0],[0],s=16*pct/100,c='#90979F');ax2.text(.18,0,f'{pct}%',va='center',fontsize=4.8);ax2.set_xlim(-.1,1);ax2.set_ylim(-.5,.5);ax2.axis('off')
fig.savefig(ROOT/'Figure2d.pdf');plt.close(fig)
