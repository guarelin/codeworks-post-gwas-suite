#!/usr/bin/env python3
"""
Summarise one analysis' MAGMA results: gene results with gene symbols and a Bonferroni flag (0.05 / genes tested),
gene-set results across all collections with Bonferroni flags within each collection and across all sets, and a
JSON with the counts and thresholds.
"""
import argparse
import json
import os

import pandas as pd


def genes_table(genes_out, gene_loc, analysis):
    g = pd.read_csv(genes_out, sep=r'\s+')
    loc = pd.read_csv(gene_loc, sep=r'\s+', header=None, names=['GENE', 'LOC_CHR', 'LOC_START', 'LOC_STOP', 'STRAND', 'SYMBOL'],
                      dtype={'GENE': str})
    g['GENE'] = g['GENE'].astype(str)
    g = g.merge(loc[['GENE', 'SYMBOL']], on='GENE', how='left')
    threshold = 0.05 / max(len(g), 1)
    g['BONFERRONI_SIG'] = g['P'] <= threshold
    g.insert(0, 'ANALYSIS', analysis)
    return g.sort_values('P'), threshold


def sets_table(gsa_files, analysis):
    parts = []
    for f in gsa_files:
        if os.path.getsize(f) == 0:
            continue
        d = pd.read_csv(f, sep=r'\s+', comment='#')
        d['COLLECTION'] = os.path.basename(f).replace('.gsa.out', '')
        d['BONFERRONI_SIG_IN_COLLECTION'] = d['P'] <= 0.05 / max(len(d), 1)
        parts.append(d)
    if not parts:
        return pd.DataFrame(), None
    s = pd.concat(parts, ignore_index=True)
    threshold = 0.05 / len(s)
    s['BONFERRONI_SIG_ALL_SETS'] = s['P'] <= threshold
    s.insert(0, 'ANALYSIS', analysis)
    name = 'FULL_NAME' if 'FULL_NAME' in s.columns else 'VARIABLE'
    first = ['ANALYSIS', 'COLLECTION', name]
    return s[first + [c for c in s.columns if c not in first]].sort_values('P'), threshold


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--analysis', required=True)
    p.add_argument('--genes-out', required=True)
    p.add_argument('--gene-loc', required=True)
    p.add_argument('--gsa', nargs='*', default=[])
    a = p.parse_args()
    genes, g_thr = genes_table(a.genes_out, a.gene_loc, a.analysis)
    genes.to_csv('%s.magma_genes.tsv' % a.analysis, sep='\t', index=False)
    sets, s_thr = sets_table(a.gsa, a.analysis)
    if len(sets):
        sets.to_csv('%s.magma_gene_sets.tsv' % a.analysis, sep='\t', index=False)
    summary = {'analysis': a.analysis, 'genes_tested': int(len(genes)), 'gene_bonferroni_p': g_thr,
               'genes_significant': int(genes['BONFERRONI_SIG'].sum()),
               'top_genes': genes.head(10)[['SYMBOL', 'GENE', 'P']].fillna('').to_dict('records'),
               'gene_sets_tested': int(len(sets)), 'gene_set_bonferroni_p_all_sets': s_thr,
               'gene_sets_significant_all_sets': int(sets['BONFERRONI_SIG_ALL_SETS'].sum()) if len(sets) else 0,
               'collections': sorted(sets['COLLECTION'].unique().tolist()) if len(sets) else []}
    json.dump(summary, open('%s.magma_summary.json' % a.analysis, 'w'), indent=2, default=str)
    print(json.dumps({k: summary[k] for k in ['genes_tested', 'genes_significant', 'gene_sets_tested',
                                               'gene_sets_significant_all_sets']}))


if __name__ == '__main__':
    main()
