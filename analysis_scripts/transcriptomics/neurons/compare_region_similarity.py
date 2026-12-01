from pathlib import Path
import json
import numpy as np
import pandas as pd
import argparse

parser = argparse.ArgumentParser(description="Recompute the 56-context neuronal effect similarity and region permutations.")
parser.add_argument("baseline_similarity", type=Path)
parser.add_argument("baseline_panel", type=Path)
parser.add_argument("unit_registry", type=Path)
parser.add_argument("cell_group_mapping", type=Path)
parser.add_argument("revised_inputs", type=Path)
parser.add_argument("output", type=Path)
args = parser.parse_args()
OLD, SRC, OUT = args.baseline_similarity, args.baseline_panel, args.output
OUT.mkdir(parents=True, exist_ok=True)
read=lambda p:pd.read_csv(p,sep='\t')
old=read(OLD/'neuronal_common_gene_shrunken_effects.tsv.gz')
new=read(args.revised_inputs/'M239_shrunken_effects_old_new.tsv')
cmp=old[old.mast_unit_id.eq('M239')].merge(new[new.version.eq('old')],on='gene',suffixes=('_saved','_replay'))
err=float((cmp.posterior_effect_saved-cmp.posterior_effect_replay).abs().max());assert err<1e-7,err
cover=read(args.revised_inputs/'common_gene_universe_audit_updated.tsv.gz');assert (cover.strict_common==cover.strict_common_updated).all()
z=new[new.version.eq('new')].copy();z['mast_unit_id']='M239';updated=pd.concat([old[old.mast_unit_id.ne('M239')],z[old.columns]],ignore_index=True)
updated.to_csv(OUT/'neuronal_common_gene_shrunken_effects_updated.tsv.gz',sep='\t',index=False)
meta=read(SRC/'Figure5D_similarity_state_order.tsv')
# Recover the precise original unit order used by the class-stratified permutation source.
units=read(args.unit_registry)
ids=units.mast_unit_id.tolist();labels=read(args.cell_group_mapping).dropna(subset=['mast_unit_id']).set_index('mast_unit_id')
oldpairs=read(OLD/'neuronal_pairwise_signed_similarity.tsv.gz')
mat=updated.pivot(index='mast_unit_id',columns='gene',values='posterior_effect').loc[ids]
spear=mat.T.corr(method='spearman').to_numpy();v=mat.to_numpy();cos=(v@v.T)/np.outer(np.sqrt((v*v).sum(axis=1)),np.sqrt((v*v).sum(axis=1)))
idx={uid:i for i,uid in enumerate(ids)};ia=oldpairs.unit_a.map(idx).to_numpy();ib=oldpairs.unit_b.map(idx).to_numpy()
pair=oldpairs.copy();pair['spearman']=spear[ia,ib];pair['cosine']=cos[ia,ib];pair['composite']=(pair.spearman+pair.cosine)/2
raw=updated.pivot(index='mast_unit_id',columns='gene',values='raw_mast_effect').loc[ids]
rv=raw.to_numpy();rs=raw.T.corr(method='spearman').to_numpy();rc=(rv@rv.T)/np.outer(np.sqrt((rv*rv).sum(axis=1)),np.sqrt((rv*rv).sum(axis=1)))
pair['raw_spearman']=rs[ia,ib];pair['raw_cosine']=rc[ia,ib];pair['raw_composite']=(pair.raw_spearman+pair.raw_cosine)/2
def classify(s):
 s=s.lower()
 if 'imn' in s or 'immature' in s:return 'IMN'
 if 'gaba' in s or 'gly' in s:return 'GABA/Gly'
 if 'glut' in s:return 'Glut'
 return 'Other'
oldclasses=units.analysis_label_v1_2_1.map(classify).to_numpy()
units['analysis_label_v1_2_1']=units.mast_unit_id.map(labels.compatible_analysis_display_name)
units['neuronal_class']=oldclasses
# Stable class assignments survive a name-only edit (e.g. Granule neurons).
# Only the eight explicitly reinterpreted broad neuronal aggregations lose the
# old pure transmitter designation; do not infer transmitter from display text.
wide_ids=['M053','M055','M062','M063','M227','M238','M239','M302']
units.loc[units.mast_unit_id.isin(wide_ids),'neuronal_class']='Other'
regions=units.tissue_or_region.to_numpy();same=regions[ia]==regions[ib]
def permute(values,classes,tag):
 obs=float(np.median(values[same])-np.median(values[~same]));rng=np.random.default_rng(20260911)
 class_indices=[np.flatnonzero(classes==c) for c in np.unique(classes)];null=np.empty(50000)
 for i in range(len(null)):
  permuted=regions.copy()
  for ix in class_indices:permuted[ix]=rng.permutation(permuted[ix])
  w=permuted[ia]==permuted[ib];null[i]=np.median(values[w])-np.median(values[~w])
 pd.DataFrame({'permutation':np.arange(1,50001),'delta':null}).to_csv(OUT/f'{tag}_class_stratified_permutation_null.tsv.gz',sep='\t',index=False)
 return dict(median_within_region_composite=float(np.median(values[same])),median_between_region_composite=float(np.median(values[~same])),within_minus_between_delta=obs,class_stratified_permutations=50000,class_stratified_p_one_sided=float((1+np.count_nonzero(null>=obs))/50001),class_stratified_p_two_sided=float((1+np.count_nonzero(abs(null)>=abs(obs)))/50001))
replay=permute(oldpairs.composite.to_numpy(),oldclasses,'original_replay')
oldmetrics=read(SRC/'Figure5D_similarity_metrics.tsv').set_index('metric').value
assert all(abs(v-oldmetrics[k])<1e-12 for k,v in replay.items())
metrics=permute(pair.composite.to_numpy(),units.neuronal_class.to_numpy(),'updated')
metrics={'neuronal_states':56,'common_genes':3201,**metrics}
pd.DataFrame({'metric':list(metrics),'value':list(metrics.values())}).to_csv(OUT/'Figure5D_similarity_metrics.tsv',sep='\t',index=False)
for col,src in [('label_a','unit_a'),('label_b','unit_b')]:pair[col]=pair[src].map(labels.compatible_analysis_display_name)
for col,src in [('class_a','unit_a'),('class_b','unit_b')]:pair[col]=pair[src].map(units.set_index('mast_unit_id').neuronal_class)
pair['within_region']=same;pair.to_csv(OUT/'Figure5D_pairwise_similarity_source_data.tsv.gz',sep='\t',index=False)
matrix=pd.DataFrame((spear+cos)/2,index=ids,columns=ids)
order=meta.mast_unit_id.tolist();matrix.loc[order,order].to_csv(OUT/'Figure5D_similarity_matrix.tsv',sep='\t',index_label='mast_unit_id')
for col in ['analysis_label_v1_2_1','neuronal_class']:meta[col]=meta.mast_unit_id.map(units.set_index('mast_unit_id')[col])
meta.to_csv(OUT/'Figure5D_similarity_state_order.tsv',sep='\t',index=False)
report=dict(status='EXECUTED',common_gene_membership_unchanged=True,shrunken_M239_reproduction_max_error=err,original50k_permutation_exact_reproduction=True,updated8_broad_neuronal_groups_stratum='Other; neutral mixed/unspecified identity',changed_class_units=units.loc[oldclasses!=units.neuronal_class,'mast_unit_id'].tolist(),updated=metrics)
(OUT/'execution_summary.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
