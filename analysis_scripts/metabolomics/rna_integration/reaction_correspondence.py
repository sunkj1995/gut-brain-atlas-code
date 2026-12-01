"""Extract existing results only; no fitting, enrichment, p-value or score calculation."""
import csv
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path

if len(sys.argv)<2:
    raise SystemExit("Usage: python reaction_correspondence.py WORK_DIR [--core-only]")
ROOT = Path(sys.argv[1]).resolve()
OUT = ROOT / "reaction"
OUT.mkdir(parents=True, exist_ok=True)
PATHS = ('mmu00190', 'mmu00600')
TISSUES = ('feces', 'plasma', 'prefrontal_cortex', 'hippocampus', 'striatum', 'hypothalamus', 'brainstem', 'cerebellum')
SHORT = dict(zip(TISSUES, ('Feces', 'Plasma', 'PFC', 'HIP', 'STR', 'HYP', 'BS', 'CB')))
INPUTS = {}
OUTPUTS = {}


def read(relative, external=False):
    path = Path(relative) if external else ROOT / relative
    INPUTS[str(path)] = path
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', encoding='utf-8-sig', newline='') as stream:
        yield from csv.DictReader(stream, delimiter='\t')


def write(name, rows):
    assert rows, name
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with (OUT / name).open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter='\t', lineterminator='\n', restval='NA')
        writer.writeheader()
        writer.writerows(rows)
    OUTPUTS[name] = len(rows)
    print(name, len(rows), 'rows', flush=True)


def core():
    members = [r for r in read('pathway_rerun/measured_pathway_members.tsv') if r['pathway_id'] in PATHS]
    effects = {(r['compound'], r['tissue']): r for r in read('pathway_rerun/compound_effects.tsv')}
    assert len(members) == 10
    rows = []
    for member in members:
        for tissue in TISSUES:
            effect = effects[member['compound'], tissue]
            assert effect['feature_key'] == member['feature_key']
            assert abs(float(effect['effect_SPF_minus_GF']) + float(effect['log2FC_GF_minus_SPF'])) < 1e-12
            rows.append({**member, **effect, 'region_short': SHORT[tissue],
                         'effect_scale': 'fitted log2(SPF/GF) abundance contrast',
                         'primary_supported': effect['supported_FDR10_effect1p2_level1_2_QC'],
                         'primary_supported_source_field': 'supported_FDR10_effect1p2_level1_2_QC'})
    assert len(rows) == 80
    write('metabolite_effects.tsv', rows)
    breadth = {(r['pathway_id'], r['tissue'], r['direction']): r for r in read('pathway_programs/regional_rna_response_breadth.tsv') if r['pathway_id'] in PATHS}
    support = [r for r in read('pathway_rerun/quantitative_enrichment_all.tsv') if r['pathway_id'] in PATHS]
    assert len(support) == 16
    rows = []
    for r in support:
        row = {**r, 'region_short': SHORT[r['tissue']], 'RNA_available': r['tissue'] not in ('feces', 'plasma')}
        for direction in ('GF', 'SPF'):
            b = breadth.get((r['pathway_id'], r['tissue'], direction))
            for field in ('n_tested', 'n_RNA', 'n_pooled', 'n_dual', 'mast_unit_ids', 'state_labels'):
                row[f'RNA_{direction}_{field}'] = b[field] if b else 'NA'
            if b:
                row['met_dual_supported'] = b['met_supported']
        if 'met_dual_supported' not in row:
            row['met_dual_supported'] = float(r['q_within_compartment']) < .05 and float(r['permutation_q_within_compartment']) < .05
        rows.append(row)
    write('pathway_support.tsv', rows)


def genes():
    units = {r['mast_unit_id']: r for r in read('transcriptome_rerun/results/frozen_brain_units.tsv')}
    sph_units = ('M275', 'M277', 'M254', 'M357', 'M354', 'M355', 'M218')
    ox_units = ('M279', 'M275', 'M276', 'M277', 'M285', 'M357', 'M354', 'M355')
    sph_requested = 'Sphk1 Sphk2 Sgpp1 Sgpp2 Sgpl1 Cers2 Cers5 Cers6 Degs1 Degs2 Smpd1 Smpd2 Asah1 Asah2 Gba Gba2 Sptlc1 Sptlc2 Sptlc3 Kdsr'.split()
    sph_genes = ['Gba1' if gene == 'Gba' else gene for gene in sph_requested]
    # Preserve the exact frozen input symbols as additional rows; never alias-join GSEA.
    sph_genes.append('Gba')
    sph_requested.append('Gba')
    old_g = list(read('pathway_programs/oxphos/gene_effects.tsv'))
    old_h = list(read('pathway_programs/sphingolipids/gene_effects.tsv'))
    ox18 = list(dict.fromkeys(r['gene'] for r in sorted(old_g, key=lambda r: int(r['display_rank']))))
    assert len(ox18) == 18 and len({r['gene'] for r in old_h}) == 11
    assert {'Sphk2', 'Sgpp1', 'Sgpl1'} <= {r['gene'] for r in old_h}
    ox_reaction = list(dict.fromkeys('Sdha Sdhb Sdhc Sdhd Atp5f1a Atp5f1b Atp5pb Ppa1 Ppa2'.split() + ox18 + ['Atp5a1', 'Atp5b']))
    chosen_genes = set(sph_genes + ox_reaction)
    chosen_units = set(sph_units + ox_units)
    membership = {(r['pathway_id'], r['gene']): r for r in read('transcriptome_rerun/reference/kegg_mouse_metabolic_gene_membership.tsv') if r['pathway_id'] in PATHS}
    assert all(('mmu00600', gene) in membership for gene in sph_genes if gene != 'Gba')
    ranks = {(r['mast_unit_id'], r['gene']): r for r in read('transcriptome_rerun/results/frozen_MAST_SPF_minus_GF_ranks.tsv.gz') if r['mast_unit_id'] in chosen_units and r['gene'] in chosen_genes}
    raw_path = ROOT / 'reaction_MAST_tested_rows.tsv.gz'
    raw = {}
    raw_fields = None
    for r in read(raw_path, external=True):
        if raw_fields is None:
            raw_fields = list(r)
        if r['mast_unit_id'] in chosen_units and r['gene'] in chosen_genes:
            key = (r['mast_unit_id'], r['gene'])
            assert key not in raw
            raw[key] = r
    gsea = {(r['pathway_id'], r['mast_unit_id']): r for r in read('transcriptome_rerun/results/KEGG_metabolic_fgsea_all119units.tsv.gz') if r['pathway_id'] in PATHS and r['mast_unit_id'] in chosen_units}
    old_g_pairs = {(r['mast_unit_id'], r['gene']): r for r in old_g}
    old_h_pairs = {(r['mast_unit_id'], r['gene']): r for r in old_h}

    def extract(pathway, state_ids, symbols, requested=None):
        result = []
        for gene_order, gene in enumerate(symbols, 1):
            requested_gene = requested[gene_order - 1] if requested else gene
            for state_order, unit in enumerate(state_ids, 1):
                key = (unit, gene)
                rr = ranks.get(key)
                original = raw.get(key)
                assert rr is None or original is not None
                if rr:
                    for field in ('p_value', 'mast_effect_log2_GF_vs_SPF'):
                        assert math.isclose(float(rr[field]), float(original[field]), rel_tol=1e-12, abs_tol=0)
                    assert abs(float(rr['effect_SPF_minus_GF']) + float(rr['mast_effect_log2_GF_vs_SPF'])) < 1e-12
                gr = gsea.get((pathway, unit))
                le = gr is not None and gene in gr['leadingEdge'].split(';')
                row = {field: 'NA' for field in raw_fields}
                row.update(original or {})
                row.update({field: units[unit][field] for field in ('mast_unit_id', 'compartment', 'celltype_major_v1_2_1', 'tissue_or_region', 'assay_modality', 'analysis_label_v1_2_1', 'region_short')})
                row.update(gene=gene, requested_gene=requested_gene, pathway_id=pathway,
                           source_MAST_row_present=original is not None, tested=rr is not None,
                           effect_SPF_minus_GF=rr['effect_SPF_minus_GF'] if rr else 'NA',
                           rank_stat=rr['rank_stat'] if rr else 'NA', leading_edge=le,
                           effect_scale='frozen MAST log2 coefficient, SPF minus GF',
                           frozen_pathway_member=(pathway, gene) in membership,
                           entrez_id=membership.get((pathway, gene), {}).get('entrez_id', 'NA'),
                           gene_order=gene_order, state_order=state_order,
                           display_in_final_G=key in old_g_pairs, display_in_final_H=key in old_h_pairs,
                           appended_raw_symbol=gene in ('Gba', 'Atp5a1', 'Atp5b'),
                           pathway_tested=gr is not None)
                for field in ('NES', 'ES', 'pval', 'padj_within_unit', 'padj_global', 'size'):
                    row['GSEA_' + field] = gr[field] if gr else 'NA'
                row['missing_reason'] = '' if rr else ('no_source_MAST_row' if original is None else 'not_in_frozen_finite_nontechnical_ranks')
                for old in (old_g_pairs.get(key), old_h_pairs.get(key)):
                    if old:
                        assert rr is not None
                        assert math.isclose(float(old['effect_SPF_minus_GF']), float(rr['effect_SPF_minus_GF']), rel_tol=1e-12)
                result.append(row)
        assert len(result) == len(symbols) * len(state_ids)
        return result

    sph = extract('mmu00600', sph_units, sph_genes, sph_requested)
    ox = extract('mmu00190', ox_units, ox18)
    ox_bridge = extract('mmu00190', ox_units, ox_reaction)
    assert len(sph) == 147 and len(ox) == 144 and len(ox_bridge) == 224
    appended = [r for r in sph + ox_bridge if r['appended_raw_symbol']]
    assert len(appended) == 23
    assert all(r['requested_gene'] == r['gene'] and r['source_MAST_row_present'] and r['tested'] for r in appended)
    assert all(not r['frozen_pathway_member'] and not r['leading_edge'] for r in appended)
    write('sphingolipid_enzyme_effects.tsv', sph)
    write('oxphos_18_gene_effects.tsv', ox)
    write('oxphos_reaction_enzyme_effects.tsv', ox_bridge)
    write('selected_state_GSEA.tsv', list(gsea.values()))
    return {'sphingolipid_requested_genes': list(dict.fromkeys(sph_requested)),
            'sphingolipid_retained_gene_symbols': sph_genes, 'sphingolipid_states': sph_units,
            'oxphos_18_genes': ox18, 'oxphos_reaction_genes': ox_reaction, 'oxphos_states': ox_units,
            'missing_sphingolipid_gene_states': [r['mast_unit_id'] + ':' + r['gene'] for r in sph if not r['tested']],
            'missing_oxphos_reaction_gene_states': [r['mast_unit_id'] + ':' + r['gene'] for r in ox_bridge if not r['tested']],
            'old_H_genes': list(dict.fromkeys(r['gene'] for r in old_h)),
            'old_H_includes_Sphk2_Sgpp1_Sgpl1': True}


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def metadata(selection):
    meta = {'models_refitted': False, 'p_values_recomputed': False, 'correlations_computed': False,
            'source_root': str(ROOT), 'selection': selection,
            'metabolite_effect_scale': 'fitted log2(SPF/GF) abundance contrast; not standardized',
            'RNA_effect_scale': 'frozen MAST log2 coefficient, SPF minus GF; not avg_log2FC or z-score',
            'metabolite_primary_supported': 'direct alias of supported_FDR10_effect1p2_level1_2_QC: BH_FDR<0.10; abs(log2FC)>=log2(1.2); Level1/2; within-batch QC CV<0.30; exported-matrix detection >=5/6 in both groups',
            'RNA_tested': 'membership in original frozen finite nontechnical MAST ranks; absence is not zero effect or proof of no expression',
            'RNA_primary': 'original primary_microbiota_DE copied, no threshold recalculation',
            'RNA_q_fields': 'p_adj_BH_within_unit and p_adj_BH_global copied from full original MAST; distinct from GSEA q fields',
            'GSEA_q_fields': 'GSEA_padj_within_unit primary and GSEA_padj_global sensitivity copied from frozen KEGG fgsea results',
            'symbol_display': 'Use exact original input symbols Gba, Atp5a1, Atp5b for display. Their separately appended raw-symbol rows preserve original MAST values. Existing Gba1/Atp5f1a/Atp5f1b rows are not filled or changed. No aliases are applied to frozen GSEA membership, leading edges, or ranks.',
            'alias_annotation': 'Current NCBI aliases are label-only external annotations; they do not establish membership in the historical frozen KEGG gene set.',
            'alias_inference_scope': 'Retaining both original and current symbols is a display-data distinction. It does not change any frozen pathway membership, enrichment P/q value, or original pathway inference; no pathway analysis is rerun.',
            'external_symbol_references': [
                {'input_symbol': 'Gba', 'current_symbol': 'Gba1', 'NCBI_GeneID': 14466, 'url': 'https://www.ncbi.nlm.nih.gov/gene/14466', 'evidence': 'NCBI mouse record explicitly lists Gba under Also known as'},
                {'input_symbol': 'Atp5a1', 'current_symbol': 'Atp5f1a', 'NCBI_GeneID': 11946, 'url': 'https://www.ncbi.nlm.nih.gov/gene/11946', 'evidence': 'NCBI mouse record identifies current Atp5f1a and associates original Atp5a1 references with the same gene'},
                {'input_symbol': 'Atp5b', 'current_symbol': 'Atp5f1b', 'NCBI_GeneID': 11947, 'url': 'https://www.ncbi.nlm.nih.gov/gene/11947', 'evidence': 'NCBI mouse record explicitly lists Atp5b under Also known as'}],
            'external_symbol_reference_checked': '2026-09-29',
            'pathway_D_size': 'count of RNA states with within-state GSEA FDR<0.05; not metabolomic effect',
            'regional_dual_support': 'existing analytical and exact-permutation within-compartment metabolomic q<0.05',
            'scope': 'bulk metabolites and modality-locked RNA from independent cohorts; no reaction flux, correlation, or metabolite cell-of-origin inferred',
            'missing_values': 'NA retained for absent source values or untested RNA; peripheral RNA is unavailable, not zero',
            'inputs': [{'path': name, 'sha256': sha(path)} for name, path in INPUTS.items()],
            'outputs': [{'file': name, 'rows': n, 'sha256': sha(OUT / name)} for name, n in OUTPUTS.items()],
            'script_sha256': sha(Path(__file__))}
    (OUT / 'metadata.json').write_text(json.dumps(meta, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')


if __name__ == '__main__':
    core()
    if '--core-only' not in sys.argv:
        metadata(genes())
