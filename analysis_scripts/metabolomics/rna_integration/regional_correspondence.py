"""Summarize RNA and metabolite pathway evidence for the same pathway and brain region."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
if len(sys.argv)!=2:
    raise SystemExit("Usage: python regional_correspondence.py WORK_DIR")
SRC=Path(sys.argv[1]).resolve()
def read(p):
    return pd.read_csv(p,sep="\t")
def write(x,p):
    x.to_csv(p,sep="\t",index=False)
tx=read(SRC/'transcriptome_rerun/results/KEGG_metabolic_fgsea_all119units.tsv.gz')
met=read(SRC/'pathway_rerun/quantitative_enrichment_all.tsv')
tx['RNA_primary']=tx.padj_within_unit.lt(.05)
tx['RNA_pooled']=tx.padj_global.lt(.05)
met['met_supported']=met.q_within_compartment.lt(.05)&met.permutation_q_within_compartment.lt(.05)
joined=tx.merge(met,left_on=['pathway_id','tissue_or_region'],right_on=['pathway_id','tissue'],suffixes=('_RNA','_met'),how='left',validate='many_to_one')
joined['dual_support']=joined.RNA_primary&joined.met_supported.fillna(False)
write(joined,SRC/'pathway_rerun/all119_states_pathway_evidence.tsv.gz')
dual = joined.loc[joined.dual_support]
ranked = (dual.groupby(['pathway_id','pathway_name_RNA'],as_index=False)
          .agg(shared_regions=('tissue','nunique'), shared_states=('mast_unit_id','nunique'),
               measured_members=('n_compounds','max'), best_tx_q=('padj_within_unit','min'))
          .sort_values(['shared_regions','shared_states','measured_members','best_tx_q'],
                       ascending=[False,False,False,True]))
write(ranked,SRC/'pathway_rerun/dual_support_pathway_order.tsv')

names=met.drop_duplicates('pathway_id').set_index('pathway_id').pathway_name
rows=[]
for pid in ranked.pathway_id:
 for tissue in ['prefrontal_cortex','hippocampus','striatum','hypothalamus','brainstem','cerebellum']:
  tested=joined[joined.pathway_id.eq(pid)&joined.tissue_or_region.eq(tissue)]
  m=met[met.pathway_id.eq(pid)&met.tissue.eq(tissue)]
  for direction in ['GF','SPF']:
   selected=tested[tested.RNA_primary&(tested.NES.gt(0) if direction=='SPF' else tested.NES.lt(0))]
   rows.append(dict(pathway_id=pid,pathway_name=names[pid],tissue=tissue,direction=direction,n_tested=len(tested),n_RNA=len(selected),n_pooled=int(selected.RNA_pooled.sum()),n_dual=int(selected.dual_support.sum()),met_supported=bool(m.met_supported.iloc[0]) if len(m) else False,met_q=m.q_within_compartment.iloc[0] if len(m) else np.nan,met_permutation_q=m.permutation_q_within_compartment.iloc[0] if len(m) else np.nan,mast_unit_ids=';'.join(selected.mast_unit_id),state_labels=';'.join(selected.analysis_label_v1_2_1)))
counts=pd.DataFrame(rows)
write(counts,SRC/'pathway_programs/regional_rna_response_breadth.tsv')
