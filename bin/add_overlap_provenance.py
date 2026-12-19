#!/usr/bin/env python3
"""
Add provenance columns to lookup_clumps_in_catalog.py output: for the lead-SNP matches and the region overlaps,
which sources matched (gwas_catalog, curated:<list>), and the curated loci hit. Reads the match JSON, where the
study accession carries the source (see merge_known_loci.py).
"""
import argparse
import json

import pandas as pd


def sources(js):
    if not isinstance(js, str) or not js:
        return '', ''
    srcs, loci = set(), set()
    for match in json.loads(js):
        acc = str(match[-1])
        if acc.startswith('curated:'):
            _, name, locus = acc.split(':', 2)
            srcs.add('curated:' + name)
            loci.add(locus)
        else:
            srcs.add('gwas_catalog')
    return ';'.join(sorted(srcs)), ';'.join(sorted(loci))


def add_provenance(df):
    df = df.copy()
    for col, prefix in [('Lead_SNP_Matches_JSON', 'Lead_SNP_Match'), ('Region_Overlap_Matches_JSON', 'Region_Overlap')]:
        pairs = df[col].apply(sources) if col in df.columns else pd.Series([('', '')] * len(df))
        df[prefix + '_Sources'] = [p[0] for p in pairs]
        df[prefix + '_Curated_Loci'] = [p[1] for p in pairs]
    df['Known_From_Curated'] = df['Region_Overlap_Sources'].str.contains('curated:') | df['Lead_SNP_Match_Sources'].str.contains('curated:')
    df['Known_From_GWAS_Catalog'] = df['Region_Overlap_Sources'].str.contains('gwas_catalog') | df['Lead_SNP_Match_Sources'].str.contains('gwas_catalog')
    return df


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--overlap', nargs='+', required=True, help='all_{clumps,loci}.gwas_catalog_overlap.csv')
    a = p.parse_args()
    for f in a.overlap:
        add_provenance(pd.read_csv(f)).to_csv(f.replace('.gwas_catalog_overlap.csv', '.known_overlap.csv'), index=False)


if __name__ == '__main__':
    main()
