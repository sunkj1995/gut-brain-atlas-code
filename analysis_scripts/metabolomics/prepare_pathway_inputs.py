"""Prepare phenotype-independent, compound-level quantitative enrichment inputs."""
from pathlib import Path
import sys
import json
import numpy as np
import pandas as pd

if len(sys.argv) != 2:
    raise SystemExit("Usage: python prepare_pathway_inputs.py WORK_DIR")
ROOT = Path(sys.argv[1]).resolve()
OUT = ROOT / 'pathway_rerun'
OUT.mkdir(exist_ok=True)
a = pd.read_csv(ROOT/'metabolite_rerun/inputs/feature_annotation_QC.tsv', sep='\t')
x = pd.read_csv(ROOT/'metabolite_rerun/inputs/processed_log2_abundance.tsv', sep='\t').set_index('feature_key')
stats = pd.read_csv(ROOT/'metabolite_rerun/results/all_limma_results_8_comparisons.tsv.gz', sep='\t')
pathways = pd.read_csv(ROOT/'transcriptome_rerun/reference/kegg_mouse_metabolic_pathways.tsv', sep='\t')
links = pd.read_csv(ROOT/'reference/compound_memberships.tsv', sep='\t')
a['eligible'] = a.annotation_level1_2 & a.qc_within_batch_pass30 & ~a.unresolved_identity_exclude_primary_pathways & a.KEGG.fillna('').str.fullmatch(r'C\d{5}')
# Distinct lipid acyl species must not masquerade as repeated measurements of one compound.
connectivity = a.loc[a.eligible].assign(connectivity=lambda d:d.InChIKey.str[:14]).groupby('KEGG').connectivity.nunique()
broad_ids = set(connectivity.loc[connectivity.gt(1)].index)
a['distinct_structures_share_id'] = a.KEGG.isin(broad_ids)
a['eligible'] &= ~a.distinct_structures_share_id
a['tier'] = a.level.map({'Level 1':1, 'Level 2':2}).fillna(99)
ranked = a.loc[a.eligible].sort_values(['KEGG','tier','qc_cv_within_batch_max_raw_linear','Score','feature_key'], ascending=[True,True,True,False,True])
chosen = ranked.drop_duplicates('KEGG').rename(columns={'KEGG':'compound'})
a['selected_compound_representative'] = a.feature_key.isin(chosen.feature_key)
a.to_csv(OUT/'feature_eligibility_and_deduplication.tsv', sep='\t', index=False)
chosen.to_csv(OUT/'compound_annotation.tsv', sep='\t', index=False)
cx = x.loc[chosen.feature_key].copy()
cx.index = chosen.compound.to_numpy()
cx.index.name = 'compound'
assert cx.index.is_unique and np.isfinite(cx.to_numpy()).all()
cx.to_csv(OUT/'compound_log2_abundance.tsv', sep='\t')
members = links.merge(pathways, on='pathway_id').merge(chosen[['compound','feature_key','metabolite','level']], on='compound')
assert not members.duplicated(['compound','pathway_id']).any()
members.to_csv(OUT/'measured_pathway_members.tsv', sep='\t', index=False)
stats = stats.merge(chosen[['compound','feature_key']], on='feature_key')
stats['effect_SPF_minus_GF'] = -stats.log2FC_GF_minus_SPF
stats.to_csv(OUT/'compound_effects.tsv', sep='\t', index=False)
audit = {'vendor_features':len(a), 'eligible_unique_compounds':len(chosen), 'excluded_multi_structure_ids':sorted(broad_ids),
         'mapped_compounds':members.compound.nunique(), 'mouse_metabolic_pathways':len(pathways),
         'paths_with_at_least_3_compounds':int(members.groupby('pathway_id').compound.nunique().ge(3).sum()),
         'deduplication':'tier ascending; QC CV ascending; identification score descending; feature key ascending; no condition effect used',
         'database_mapping':'official KEGG reference-map compound membership intersected with mouse metabolic pathway catalogue',
         'broad_ID_policy':'exclude IDs assigned to multiple InChIKey connectivity blocks; stereochemical duplicate annotations retain best QC representative'}
(OUT/'input_summary.json').write_text(json.dumps(audit, indent=2), encoding='utf-8')
print(json.dumps(audit, indent=2))
