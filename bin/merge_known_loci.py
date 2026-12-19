#!/usr/bin/env python3
"""
Combine the (row-split) GWAS Catalog with hand-picked known-loci lists into one table in the catalog's layout,
so lookup_clumps_in_catalog.py (unchanged from plink2-clump) checks both at once.

Provenance travels in STUDY ACCESSION, which the lookup copies into its match JSON: catalog rows keep their GCST
accession; curated rows get curated:<list>:<locus>. add_overlap_provenance.py turns that into flag columns.

Curated list (TSV, hg38): chromosome, base_pair_location, trait required; locus, rsid, efo, pmid optional, and
risk_allele / effect (the reported risk allele and its OR, HR or beta) for direction checks in replication_lookup.py.
The list name is the file name without .tsv.
"""
import argparse
import os
import sys

import pandas as pd

CATALOG_COLS = ['CHR_ID', 'CHR_POS', 'SNPS', 'MAPPED_TRAIT', 'MAPPED_TRAIT_URI', 'PUBMEDID', 'STUDY ACCESSION', 'P-VALUE']


def curated_rows(path):
    df = pd.read_csv(path, sep='\t', dtype=str, comment='#').fillna('')
    missing = [c for c in ['chromosome', 'base_pair_location', 'trait'] if c not in df.columns]
    if missing:
        sys.exit('%s: missing columns %s' % (path, missing))
    name = os.path.basename(path).replace('.tsv', '')
    locus = df['locus'] if 'locus' in df.columns else df['chromosome'] + ':' + df['base_pair_location']
    efo = df['efo'] if 'efo' in df.columns else ''
    return pd.DataFrame({
        'CHR_ID': df['chromosome'].str.replace('chr', '', regex=False),
        'CHR_POS': df['base_pair_location'],
        'SNPS': df['rsid'] if 'rsid' in df.columns else '',
        'MAPPED_TRAIT': df['trait'],
        'MAPPED_TRAIT_URI': efo,
        'PUBMEDID': df['pmid'] if 'pmid' in df.columns else '',
        'STUDY ACCESSION': 'curated:' + name + ':' + locus,
        'P-VALUE': '',
        'DISEASE/TRAIT': df['trait'],
        'STRONGEST SNP-RISK ALLELE': ((df['rsid'] if 'rsid' in df.columns else locus) + '-' + df['risk_allele'])
                                     if 'risk_allele' in df.columns else '',
        'OR or BETA': df['effect'] if 'effect' in df.columns else '',
    })


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--catalog', default=None, help='split GWAS Catalog (optional)')
    p.add_argument('--curated', nargs='*', default=[])
    p.add_argument('--out', required=True)
    a = p.parse_args()
    parts = []
    if a.catalog:
        parts.append(pd.read_csv(a.catalog, sep='\t', dtype=str, low_memory=False))
    parts += [curated_rows(f) for f in a.curated]
    if not parts:
        sys.exit('nothing to look up: no catalog and no curated lists')
    out = pd.concat(parts, ignore_index=True, sort=False)
    out = out[CATALOG_COLS + [c for c in out.columns if c not in CATALOG_COLS]]
    out.to_csv(a.out, sep='\t', index=False)
    print('%d rows (%d curated)' % (len(out), sum(len(curated_rows(f)) for f in a.curated)))


if __name__ == '__main__':
    main()
