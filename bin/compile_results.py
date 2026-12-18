#!/usr/bin/env python3
"""Concatenate the per-analysis clump and locus tables into all_clumps.csv and all_loci.csv."""
import argparse as ap

import pandas as pd

parser = ap.ArgumentParser()
parser.add_argument('--clumps', nargs='+', required=True, help='<analysis>.clumps.csv files')
parser.add_argument('--loci', nargs='+', required=True, help='<analysis>.loci.csv files')
args = parser.parse_args()

for files, out in ((args.clumps, 'all_clumps.csv'), (args.loci, 'all_loci.csv')):
    df = pd.concat([pd.read_csv(f, index_col='Lead_SNP') for f in sorted(files)])
    df.index.name = 'Lead_SNP'
    print(df)
    df.to_csv(out)
