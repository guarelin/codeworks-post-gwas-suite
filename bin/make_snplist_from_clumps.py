#!/usr/bin/env python3
"""Write the lead variants of a plink2 .clumps file to clump_lead_snps.txt (one ID per line)."""
import argparse as ap

import pandas as pd

parser = ap.ArgumentParser()
parser.add_argument('--clumps', required=True, help='Output from the plink clump call')
args = parser.parse_args()

df = pd.read_table(args.clumps, sep=r'\s+')
with open('clump_lead_snps.txt', 'w') as f:
    f.write('\n'.join(df['ID'].unique()) + '\n')
