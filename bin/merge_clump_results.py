#!/usr/bin/env python3
"""Merge the per-chromosome plink2 .clumps files of one analysis.

Writes <analysis>.clumps.csv (one row per clump, with its MIN_POS/MAX_POS span and the lead
variant's ID in the input sumstats) and <analysis>.loci.csv (physically overlapping clumps
merged into loci; the lead with the smaller P is kept).
"""
import argparse as ap
import os

import numpy as np
import pandas as pd

CLUMP_COLS = ['#CHROM', 'POS', 'ID', 'P', 'TOTAL', 'NONSIG', 'S0.05', 'S0.01', 'S0.001', 'S0.0001', 'SP2']


def make_parser():
    parser = ap.ArgumentParser()

    parser.add_argument('--clumps', nargs='+', required=True, help='Output from the plink clump call')
    parser.add_argument('--extract-files', nargs='+', required=True, help='variant IDs used in the clumping procedure')
    parser.add_argument('--analysis', required=True, help='nickname of the clumping analysis')
    parser.add_argument('--variant-ids', nargs='+', required=True, help='variant ID map between the input sumstats and reference panel')

    return parser


def clump_members(sp2, lead):
    """Variant IDs of a clump: the SP2 list (allele codes like '(1)' stripped) plus the lead."""
    members = [] if pd.isna(sp2) else [v.split('(')[0] for v in str(sp2).split(',')]
    members.append(lead)
    return [v for v in members if v not in ('', '.', 'NONE')]


# Parse the arguments
args = make_parser().parse_args()
analysis = args.analysis

# Build the output file names
output_clumps = f'{analysis}.clumps.csv'
output_loci = f'{analysis}.loci.csv'

# Iterate over clump files (sorted, so the output does not depend on input order)
dfs = []
for f in sorted(args.clumps):
    if os.path.getsize(f) == 0:
        print('empty:', f)
        continue
    dfs.append(pd.read_table(f, sep=r'\s+', dtype={'#CHROM': str}))

# Concatenate clump files together
if len(dfs) == 0:
    all_clumps = pd.DataFrame(columns=CLUMP_COLS)
else:
    all_clumps = pd.concat(dfs)
all_clumps = all_clumps.set_index('ID')
all_clumps['#CHROM'] = pd.to_numeric(all_clumps['#CHROM'].astype(str).str.replace('chr', '', regex=False).replace({'X': '23'}))

variant_id_map = pd.concat([pd.read_csv(f, index_col='ID_REF_PANEL') for f in sorted(args.variant_ids)])['ID_SUMSTATS']
variant_id_map = variant_id_map[~variant_id_map.index.duplicated()]
all_clumps['Lead_SNP_Input_ID'] = variant_id_map.reindex(all_clumps.index).values

# Read in list of variants used in clumping (columns CHR, BP, BP, LABEL)
extract_labels = pd.concat([pd.read_table(f, header=None, index_col=3) for f in sorted(args.extract_files)])
extract_labels = extract_labels[~extract_labels.index.duplicated()]

# This is where we add the minimum and maximum position
all_clumps['MIN_POS'] = pd.Series(dtype='Int64')
all_clumps['MAX_POS'] = pd.Series(dtype='Int64')
for lead_snp, row in all_clumps.iterrows():
    clump_pos = extract_labels.reindex(clump_members(row['SP2'], lead_snp))[1].dropna()
    all_clumps.loc[lead_snp, 'MIN_POS'] = int(clump_pos.min())
    all_clumps.loc[lead_snp, 'MAX_POS'] = int(clump_pos.max())

# Write output of all clumps
all_clumps = all_clumps.sort_values(by=['#CHROM', 'MIN_POS', 'POS'])
all_clumps['ANALYSIS'] = analysis
all_clumps.index.name = 'Lead_SNP'
print(all_clumps)
all_clumps.to_csv(output_clumps)

# Now merge physically overlapping clumps
all_loci = all_clumps.copy()


def overlaps(df):
    return np.logical_and(
        df['MIN_POS'].iloc[1:].values < df['MAX_POS'].iloc[:-1].values,
        df['#CHROM'].iloc[1:].values == df['#CHROM'].iloc[:-1].values)


overlap_test = overlaps(all_loci)
while np.any(overlap_test):
    subDF1 = all_loci.iloc[:-1][overlap_test]
    subDF2 = all_loci.iloc[1:][overlap_test]

    merge_row1 = subDF1.iloc[0]
    merge_row2 = subDF2.iloc[0]

    # Keep lead SNP information with the smaller P value
    winner_row = merge_row1 if merge_row1['P'] < merge_row2['P'] else merge_row2

    new_row = winner_row.copy()
    new_row['SP2'] = f"{merge_row1['SP2']},{merge_row2['SP2']}"
    new_row['TOTAL'] = merge_row1['TOTAL'] + merge_row2['TOTAL']
    new_row['MIN_POS'] = min(merge_row1['MIN_POS'], merge_row2['MIN_POS'])
    new_row['MAX_POS'] = max(merge_row1['MAX_POS'], merge_row2['MAX_POS'])

    all_loci = all_loci.drop([merge_row1.name, merge_row2.name])
    all_loci.loc[winner_row.name] = new_row
    all_loci = all_loci.sort_values(by=['#CHROM', 'MIN_POS', 'POS'])
    overlap_test = overlaps(all_loci)

print(all_loci)
all_loci.to_csv(output_loci)
