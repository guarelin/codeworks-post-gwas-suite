#!/usr/bin/env python3
"""Combine the per-analysis, per-chromosome min_p.csv files into all_analysis_chr_min_pvals.csv.

Run Clump is True where the chromosome had a variant below clump_p1, so plink2 --clump ran on it.
"""
import argparse as ap

import pandas as pd

parser = ap.ArgumentParser()
parser.add_argument('--min-p-files', nargs='+', required=True)
parser.add_argument('--p1', type=float, required=True, help='clump_p1 (lead variant threshold)')
parser.add_argument('--out', default='all_analysis_chr_min_pvals.csv')
args = parser.parse_args()

rows = [pd.read_csv(f, index_col=0, header=None).iloc[:, 0] for f in args.min_p_files]
df = pd.DataFrame(rows).reset_index(drop=True)
df['MIN_P'] = pd.to_numeric(df['MIN_P'])
df['Run Clump'] = df['MIN_P'] < args.p1
df['_chr'] = pd.to_numeric(df['CHR'].astype(str).replace({'X': '23'}), errors='coerce')
df = df.sort_values(by=['ANALYSIS', '_chr', 'CHR']).drop(columns='_chr')
print(df)
df.to_csv(args.out, index=False)
