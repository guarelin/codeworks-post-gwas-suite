#!/usr/bin/env python3
"""Look up clumps and loci in the (row-split) GWAS Catalog.

For each clump/locus: does the lead variant's position match a catalog association, and does
any catalog association fall inside MIN_POS..MAX_POS? With --traits, the same questions are
also asked for catalog rows whose trait or EFO ID contains one of the traits (case-insensitive).
Writes all_{clumps,loci}.gwas_catalog_overlap.csv and gwas_catalog_{clumps,loci}_lookup_count_summary.txt.
"""
import argparse
import json

import numpy as np
import pandas as pd

FLAGS = ['Lead_SNP_Match_With_Previosuly_Known', 'Region_Overlap_With_Previously_Known']
TRAIT_FLAGS = ['Lead_SNP_Match_In_Traits_Of_Interest', 'Region_Overlap_Match_In_Traits_Of_Interest']
JSON_COLS = ['Lead_SNP_Matches_JSON', 'Region_Overlap_Matches_JSON']


def parse_arguments():
    parser = argparse.ArgumentParser()
    parser.add_argument('--clumps', required=True, help='Path to the clump summary file')
    parser.add_argument('--loci', required=True, help='Path to the locus summary file')
    parser.add_argument('--gwas', required=True, help='Path to the GWAS catalog file')
    parser.add_argument('--traits', required=False, nargs='*')
    return parser.parse_args()


def read_results(path):
    df = pd.read_csv(path)
    df[['#CHROM', 'POS']] = df[['#CHROM', 'POS']].astype(int)
    return df.rename(columns={'#CHROM': 'CHR', 'POS': 'BP'})


args = parse_arguments()
traits_of_interest = args.traits if args.traits is not None else []

clumps = read_results(args.clumps)
loci = read_results(args.loci)

gwas_all = pd.read_table(args.gwas, dtype={'CHR_ID': str, 'CHR_POS': str}, low_memory=False)
gwas_all['CHR'] = pd.to_numeric(gwas_all['CHR_ID'].str.replace('chr', '', regex=False).replace({'X': '23', 'Y': '24'}), errors='coerce')
gwas_all['BP'] = pd.to_numeric(gwas_all['CHR_POS'], errors='coerce')
gwas_all = gwas_all.dropna(subset=['CHR', 'BP'])
gwas_all = gwas_all.set_index(['CHR', 'BP'], drop=False).sort_index()
print(gwas_all)

for result_type, results_df in {'clumps': clumps, 'loci': loci}.items():
    results_df[FLAGS[0]] = False
    results_df[FLAGS[1]] = False
    for col in JSON_COLS:
        results_df[col] = pd.Series(dtype=object)

    for idx, row in results_df.iterrows():
        coords = (row['CHR'], row['BP'])
        min_pos, max_pos = row['MIN_POS'], row['MAX_POS']

        if coords in gwas_all.index:
            direct_match_rows = gwas_all.loc[[coords]]
            results_df.loc[idx, FLAGS[0]] = True
            matches = sorted({
                (
                    g_row['MAPPED_TRAIT'],
                    str(g_row['MAPPED_TRAIT_URI']).split('/')[-1],
                    f'PMID:{g_row["PUBMEDID"]}',
                    g_row['STUDY ACCESSION']
                ) for _, g_row in direct_match_rows.iterrows()
            }, key=str)
            results_df.loc[idx, 'Lead_SNP_Matches_JSON'] = json.dumps(matches)

        gwas_match = gwas_all[(gwas_all['CHR'] == row['CHR']) & (gwas_all['BP'].between(min_pos, max_pos))]
        gwas_match = gwas_match[gwas_match.index != coords]

        if len(gwas_match) == 0:
            results_df.loc[idx, FLAGS[1]] = bool(results_df.loc[idx, FLAGS[0]])
            continue
        results_df.loc[idx, FLAGS[1]] = True
        matches = sorted({
            (
                g_row['MAPPED_TRAIT'],
                str(g_row['MAPPED_TRAIT_URI']).split('/')[-1],
                f'{int(g_row["CHR"])}:{int(g_row["BP"])}',
                f'PMID:{g_row["PUBMEDID"]}',
                g_row['STUDY ACCESSION']
            ) for _, g_row in gwas_match.iterrows()
        }, key=str)
        results_df.loc[idx, 'Region_Overlap_Matches_JSON'] = json.dumps(matches)

    results_df[FLAGS] = results_df[FLAGS].astype(bool)

    if len(traits_of_interest) > 0:
        def hit(text):
            return bool(np.any([t.lower() in str(text).lower() for t in traits_of_interest])) if pd.notna(text) else False
        results_df[TRAIT_FLAGS[0]] = results_df['Lead_SNP_Matches_JSON'].apply(hit).astype(bool)
        results_df[TRAIT_FLAGS[1]] = results_df['Region_Overlap_Matches_JSON'].apply(hit).astype(bool) | results_df[TRAIT_FLAGS[0]]

    print(results_df)

    summary_cols = FLAGS[::-1] + (TRAIT_FLAGS[::-1] if traits_of_interest else [])
    with open(f'gwas_catalog_{result_type}_lookup_count_summary.txt', 'w') as f:
        print(f'Total number of {result_type}:', len(results_df), '\n', file=f)
        print('---Summary counts:', file=f)
        counts = pd.DataFrame({c: results_df[c].value_counts().reindex([False, True], fill_value=0) for c in summary_cols}).transpose()
        print(counts, '\n', file=f)

        print('---Any trait results:', file=f)
        print(f'{result_type.capitalize()} with no matches in the GWAS Catalog:', int((~results_df[FLAGS[1]]).sum()), file=f)
        print(f'{result_type.capitalize()} with any matches in the GWAS Catalog:', int(results_df[FLAGS[1]].sum()), file=f)
        print(f'Of those, {result_type} with lead SNP matches in the GWAS Catalog:', int(results_df[FLAGS[0]].sum()), '\n', file=f)

        if traits_of_interest:
            print('---Traits of interest results:', file=f)
            print(f'{result_type.capitalize()} with no trait of interest matches in the GWAS Catalog:', int((~results_df[TRAIT_FLAGS[1]]).sum()), file=f)
            print(f'{result_type.capitalize()} with trait of interest matches in the GWAS Catalog:', int(results_df[TRAIT_FLAGS[1]].sum()), file=f)
            print(f'Of those, {result_type} with lead SNP matches with traits of interest in the GWAS Catalog:', int(results_df[TRAIT_FLAGS[0]].sum()), '\n', file=f)

    results_df.to_csv(f'all_{result_type}.gwas_catalog_overlap.csv', index=False)
