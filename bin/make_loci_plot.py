#!/usr/bin/env python3
"""Signals-only Manhattan plot of the clumps or loci of one analysis (NEAT-Plots).

Each clump/locus is labelled with its lead variant. Writes --out (PNG). With no loci whose lead is below
NEAT-Plots' suggestive line (1e-5), or more than NEAT-Plots can label (MAX_SIGNALS), it prints why and
writes nothing: the plot is optional.
"""
import argparse as ap
import os
import sys

import pandas as pd
from manhattan_plot import ManhattanPlot

# NEAT-Plots' signal_plot_with_specific exits when asked to label more signals than this.
MAX_SIGNALS = 45
# NEAT-Plots' default suggestive line.
SUGGESTIVE_P = 1e-5


def make_parser():
    parser = ap.ArgumentParser()

    parser.add_argument('--analysis', required=True, help='clump analysis nickname')
    parser.add_argument('--loci', required=True, help='csv file with locus coordinates (clumps or loci)')
    parser.add_argument('--sumstats', nargs='+', required=True, help='per-chromosome clump input files (SNP, P, CHR, BP)')
    parser.add_argument('--out', required=True, help='output PNG')

    return parser


# Parse the arguments
args = make_parser().parse_args()
analysis = args.analysis

# Read in the loci coordinates and rename columns
loci_df = pd.read_csv(args.loci).rename(columns={
    'MIN_POS': 'START', 'MAX_POS': 'END',
    'CHR': '#CHROM', 'BP': 'POS'
})
if len(loci_df) == 0:
    print(f'{args.loci}: no clumps or loci; no plot written')
    sys.exit(0)
# NEAT-Plots draws only signals whose lead is below its suggestive line (clump_p1 can admit weaker
# leads). Drop the others here, so that a plot with none left is skipped instead of crashing.
loci_df = loci_df[loci_df['P'] < SUGGESTIVE_P].copy()
if len(loci_df) == 0:
    print(f'{args.loci}: no clump or locus has a lead with P < {SUGGESTIVE_P}; no plot written')
    sys.exit(0)
# NEAT-Plots gives a signal the variants strictly inside (START, END): widen each region by 1 bp so
# a single-variant clump (START == END) keeps its lead.
loci_df['START'] = loci_df['START'] - 1
loci_df['END'] = loci_df['END'] + 1
if len(loci_df) > MAX_SIGNALS:
    print(f'{args.loci}: {len(loci_df)} signals, more than NEAT-Plots can label ({MAX_SIGNALS}); no plot written')
    sys.exit(0)

# Label each signal with its lead variant
loci_df['ID'] = loci_df['Lead_SNP'].astype(str)
print(loci_df)

# Read in and concatenate all summary stats files
df = pd.concat([pd.read_table(f) for f in sorted(args.sumstats)])
temp_file = f'{analysis}.plot_input.tsv'
df.to_csv(temp_file, sep='\t', index=False)

# Start the Manhattan plot object
mp = ManhattanPlot(temp_file, title=f'Significant GWAS Loci for {analysis.replace("_", " ")}')
mp.load_data(delim='\t')
mp.clean_data(col_map={'CHR': '#CHROM', 'BP': 'POS', 'SNP': 'ID'})
mp.get_thinned_data()

# Set plotting parameters
mp.update_plotting_parameters(
    vertical=True,
    merge_genes=True
)

# Make a signals-only plot
mp.signal_plot_with_specific(loci_df, save=args.out)

os.remove(temp_file)
