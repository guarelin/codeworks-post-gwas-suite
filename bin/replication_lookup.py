#!/usr/bin/env python3
"""
Replication lookup: every known variant (curated lists + GWAS Catalog rows for the traits of interest) looked up in
one harmonised GWAS-SSF file by hg38 position, whether or not it reached clumping thresholds.

For each known variant: found or not, our effect allele / beta / SE / p (and exp(beta), the HR for a Cox GWAS),
and the effect aligned to the reported risk allele (catalog STRONGEST SNP-RISK ALLELE, or a curated risk_allele):
positive = same direction as reported (risk allele raises our outcome, e.g. hazard). The summary JSON records how
many catalog rows matched the traits (so an empty lookup is visible), how many variants were found, nominally
significant (p < 0.05) and direction-concordant, with a one-sided binomial sign test per source and per study trait.

Direction concordance is only meaningful when the reported trait matches ours (e.g. survival vs survival); for
ALS-risk rows against a survival GWAS it is reported but should not be read as replication.
"""
import argparse
import json

import numpy as np
import pandas as pd
from scipy.stats import binomtest

SS_COLS = ['chromosome', 'base_pair_location', 'effect_allele', 'other_allele', 'effect_allele_frequency', 'beta',
           'standard_error', 'p_value', 'variant_id']


def known_variants(table, traits):
    t = table.copy()
    curated = t['STUDY ACCESSION'].astype(str).str.startswith('curated:')
    text = (t['MAPPED_TRAIT'].fillna('') + ' ' + t['MAPPED_TRAIT_URI'].fillna('') + ' ' +
            t.get('DISEASE/TRAIT', pd.Series('', index=t.index)).fillna(''))
    trait_hit = text.str.lower().apply(lambda s: any(x.lower() in s for x in traits)) if traits else pd.Series(False, index=t.index)
    counts = {'catalog_rows': int((~curated).sum()), 'catalog_rows_matching_traits': int((~curated & trait_hit).sum()),
              'curated_rows': int(curated.sum()), 'traits_of_interest': traits}
    k = t[curated | trait_hit].copy()
    k['source'] = np.where(curated[k.index], k['STUDY ACCESSION'].str.split(':').str[:2].str.join(':'), 'gwas_catalog')
    k['chr'] = k['CHR_ID'].astype(str).str.replace('chr', '', regex=False)
    k['pos'] = pd.to_numeric(k['CHR_POS'], errors='coerce')
    k = k.dropna(subset=['pos'])
    k['pos'] = k['pos'].astype('int64')
    ra = k.get('STRONGEST SNP-RISK ALLELE', pd.Series('', index=k.index)).fillna('').astype(str)
    k['reported_risk_allele'] = ra.str.extract(r'-([ACGT]+)\s*$', expand=False).str.upper()
    return k, counts


def read_sumstats(path, positions, chunksize=1_000_000):
    """Only the rows at the known positions (keeps memory small on multi-million-row files)."""
    want = set(positions)
    parts = []
    for chunk in pd.read_csv(path, sep='\t', usecols=lambda c: c in SS_COLS, chunksize=chunksize,
                             dtype={'chromosome': str, 'effect_allele': str, 'other_allele': str, 'variant_id': str}):
        key = list(zip(chunk['chromosome'].astype(str), chunk['base_pair_location'].astype('int64')))
        parts.append(chunk[[k in want for k in key]])
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=SS_COLS)


def lookup(known, ss):
    ss = ss.rename(columns={'chromosome': 'chr', 'base_pair_location': 'pos'})
    m = known.merge(ss, on=['chr', 'pos'], how='left')
    # at multi-allelic positions keep the row carrying the reported risk allele when there is one
    has_ra = m['reported_risk_allele'].notna() & m['effect_allele'].notna()
    carries = has_ra & ((m['effect_allele'] == m['reported_risk_allele']) | (m['other_allele'] == m['reported_risk_allele']))
    m['_rank'] = np.where(carries, 0, 1)
    m = m.sort_values('_rank').drop_duplicates(subset=['source', 'STUDY ACCESSION', 'chr', 'pos', 'MAPPED_TRAIT'])
    m['found'] = m['beta'].notna()
    sign = np.where(m['reported_risk_allele'] == m['effect_allele'], 1.0,
                    np.where(m['reported_risk_allele'] == m['other_allele'], -1.0, np.nan))
    m['beta_for_reported_risk_allele'] = m['beta'] * sign
    m['exp_beta_for_reported_risk_allele'] = np.exp(m['beta_for_reported_risk_allele'])
    m['exp_beta'] = np.exp(m['beta'])
    m['nominal_p05'] = m['p_value'] < 0.05
    m['concordant'] = np.where(m['beta_for_reported_risk_allele'].notna(), m['beta_for_reported_risk_allele'] > 0, np.nan)
    cols = ['source', 'STUDY ACCESSION', 'PUBMEDID', 'DISEASE/TRAIT', 'MAPPED_TRAIT', 'MAPPED_TRAIT_URI', 'SNPS', 'chr', 'pos',
            'reported_risk_allele', 'P-VALUE', 'OR or BETA', 'found', 'variant_id', 'effect_allele', 'other_allele',
            'effect_allele_frequency', 'beta', 'standard_error', 'p_value', 'exp_beta', 'beta_for_reported_risk_allele',
            'exp_beta_for_reported_risk_allele', 'concordant', 'nominal_p05']
    return m[[c for c in cols if c in m.columns]].sort_values(['source', 'chr', 'pos'])


def summarise(res):
    def block(d):
        d = d.drop_duplicates(subset=['chr', 'pos', 'reported_risk_allele'])
        found = d[d['found']]
        directed = found[found['concordant'].notna()]
        n_conc = int(directed['concordant'].astype(bool).sum())
        return {'variants': int(len(d)), 'found': int(len(found)), 'nominal_p05': int(found['nominal_p05'].sum()),
                'with_direction': int(len(directed)), 'concordant': n_conc,
                'sign_test_p_one_sided': (float(binomtest(n_conc, len(directed), 0.5, alternative='greater').pvalue)
                                          if len(directed) else None)}
    out = {'all': block(res)}
    out['by_source'] = {s: block(d) for s, d in res.groupby('source')}
    if 'DISEASE/TRAIT' in res.columns:
        out['by_study_trait'] = {str(t): block(d) for t, d in res.groupby(res['DISEASE/TRAIT'].fillna('(curated)'))}
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--sumstats', required=True)
    p.add_argument('--known', required=True, help='merged known-loci table (merge_known_loci.py)')
    p.add_argument('--analysis', required=True)
    p.add_argument('--traits', nargs='*', default=[])
    p.add_argument('--out', required=True)
    p.add_argument('--summary', required=True)
    a = p.parse_args()
    table = pd.read_csv(a.known, sep='\t', dtype=str, low_memory=False)
    known, counts = known_variants(table, a.traits)
    ss = read_sumstats(a.sumstats, set(zip(known['chr'], known['pos'])))
    res = lookup(known, ss)
    res.insert(0, 'analysis', a.analysis)
    res.to_csv(a.out, sep='\t', index=False, na_rep='NA')
    summary = {'analysis': a.analysis, **counts, **summarise(res)}
    json.dump(summary, open(a.summary, 'w'), indent=2)
    print(json.dumps({k: summary[k] for k in ['catalog_rows', 'catalog_rows_matching_traits', 'curated_rows', 'all']}))


if __name__ == '__main__':
    main()
