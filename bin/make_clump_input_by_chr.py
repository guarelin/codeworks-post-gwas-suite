#!/usr/bin/env python3
"""Make the per-chromosome PLINK --clump input for one summary statistics file.

Matches the sumstats to the LD reference by chromosome, position and alleles (either
orientation), renames matched variants to the reference IDs, and writes:
  <analysis>.<chr>.txt.gz             SNP, P, CHR, BP (plink2 --clump input)
  <analysis>.<chr>.extract.txt        range file of the variants above (plink2 --extract range)
  <analysis>.<chr>.min_p.csv          ANALYSIS / CHR / MIN_P (decides whether to clump this chr)
  <analysis>.<chr>.variant_map.csv.gz sumstats ID -> reference ID for candidate lead variants

The reference may hold one chromosome or the whole genome; only rows of --chr are used.
Chromosome codes may carry a 'chr' prefix in either file; X is treated as 23.
"""
import argparse as ap
import gc

import numpy as np
import pandas as pd


def make_parser():
    parser = ap.ArgumentParser()

    parser.add_argument('--sumstats', required=True, help='Summary stats file')
    parser.add_argument('--plink-bim', required=True, help='.bim (bfile) or .pvar (pfile) of the LD reference')
    parser.add_argument('--pfile', action='store_true', help='the reference is a pgen/pvar/psam fileset')
    parser.add_argument('--bfile', action='store_true', help='the reference is a bed/bim/fam fileset')
    parser.add_argument('--analysis', required=True, help='analysis nickname')
    parser.add_argument('--chr', required=True, help='chromosome')
    parser.add_argument('--p1thresh', type=float, required=True, help='clump p1 (primary threshold)')
    parser.add_argument('--p2thresh', type=float, required=True, help='clump p2 (secondary threshold)')
    parser.add_argument('--bp-window', type=int, help='bp window for searching around lead snps (ex 500000)')
    parser.add_argument('--kb-window', type=int, help='kb window for searching around lead snps (ex 500)')

    parser.add_argument('--chr-col', required=True, help='chromosome column')
    parser.add_argument('--pos-col', required=True, help='position column')
    parser.add_argument('--id-col', required=True, help='variant ID column')
    parser.add_argument('--p-col', required=True, help='p-value column')
    parser.add_argument('--a1-col', required=True, help='A1 column')
    parser.add_argument('--a2-col', required=True, help='A2 column')

    return parser


def norm_chr(s):
    """'chr22' -> '22', 'X'/'chrX' -> '23'."""
    return s.astype(str).str.replace('chr', '', regex=False).replace({'X': '23'})


# Parse arguments
args = make_parser().parse_args()
chrom = norm_chr(pd.Series([args.chr])).iloc[0]
plink_bim = args.plink_bim

is_pfile = args.pfile and not args.bfile

analysis = args.analysis
sumstats = args.sumstats
p1thresh = args.p1thresh
p2thresh = args.p2thresh
bp_window = args.bp_window if args.bp_window is not None else 1000 * args.kb_window

# Build output file names
output_sumstats = f'{analysis}.{args.chr}.txt.gz'
output_extract = f'{analysis}.{args.chr}.extract.txt'
output_min_p = f'{analysis}.{args.chr}.min_p.csv'
output_id_map = f'{analysis}.{args.chr}.variant_map.csv.gz'

# Read in the bim file (columns 0 CHR, 1 SNP, 3 BP, 4 A1, 5 A2)
if not is_pfile:
    bim = pd.read_table(plink_bim, sep=r'\s+', header=None, dtype=str)
else:
    bim = pd.read_table(plink_bim, sep=r'\s+', header=None, dtype=str, comment='#')
    pvar_to_bim_col_map = {
        0: 0,  # CHROM -> CHR
        1: 3,  # POS -> BP
        2: 1,  # ID -> SNP
        3: 5,  # REF -> A2
        4: 4,  # ALT -> A1
        5: 'Other'
    }
    bim = bim.rename(columns=pvar_to_bim_col_map)

# Keep only this chromosome (the reference may be a whole-genome fileset)
bim[0] = norm_chr(bim[0])
bim = bim[bim[0] == chrom].copy()
print(bim.head())
print(len(bim), 'reference variants on chromosome', chrom)

# Set up two versions for allele directionality
bim1 = bim.set_index([0, 3, 4, 5])
bim2 = bim.set_index([0, 3, 5, 4])

col_map = {
    args.chr_col: 'CHR',
    args.pos_col: 'BP',
    args.id_col: 'VAR_ID',
    args.a1_col: 'A1',
    args.a2_col: 'A2',
    args.p_col: 'P'
}

snp_id_map = {}

# Read in the summary stats file in chunks because it's big
ss_dfs = []
reader = pd.read_table(sumstats, sep=r'\s+', chunksize=1_000_000,
                       dtype={args.chr_col: str, args.pos_col: str, args.a1_col: str, args.a2_col: str})
for df in reader:
    missing = [c for c in col_map if c not in df.columns]
    if missing:
        raise SystemExit(f'{sumstats}: missing columns {missing} (has {list(df.columns)})')
    df = df.rename(columns=col_map)
    df['CHR'] = norm_chr(df['CHR'])
    df = df[df['CHR'] == chrom].copy()
    if len(df) == 0:
        continue

    # Filter on p value
    df['P'] = pd.to_numeric(df['P'], errors='coerce')
    df = df[df['P'] <= p2thresh]

    # Set the index
    df = df.set_index(['CHR', 'BP', 'A1', 'A2'])
    print(df.head())

    # Match on chromosome, position, and alleles
    forward_match = df.index.intersection(bim1.index)
    backward_match = df.index.intersection(bim2.index)

    print('Forward Match:', len(forward_match))
    print('Backward Match:', len(backward_match))

    df = df[df.index.isin(forward_match) | df.index.isin(backward_match)].copy()

    if len(df) == 0:
        continue

    df_lead_snps = df[df['P'] <= p1thresh].copy()
    fm_lead = forward_match.intersection(df_lead_snps.index)
    bm_lead = backward_match.intersection(df_lead_snps.index)

    snp_id_map |= dict(zip(df_lead_snps.loc[fm_lead, 'VAR_ID'], bim1.loc[fm_lead, 1]))
    snp_id_map |= dict(zip(df_lead_snps.loc[bm_lead, 'VAR_ID'], bim2.loc[bm_lead, 1]))

    # Set the new variant ID according to the bim file
    df['SNP'] = pd.Series(index=df.index, dtype=object)
    df.loc[forward_match, 'SNP'] = bim1.loc[forward_match, 1].values
    df.loc[backward_match, 'SNP'] = bim2.loc[backward_match, 1].values
    ss_dfs.append(df)

snp_id_map = pd.Series(snp_id_map, name='ID_REF_PANEL', dtype=object)
snp_id_map = snp_id_map[~snp_id_map.index.duplicated()].drop_duplicates()
snp_id_map.index.name = 'ID_SUMSTATS'
print(snp_id_map)
snp_id_map.to_csv(output_id_map)

if ss_dfs:
    df = pd.concat(ss_dfs).reset_index()
else:
    df = pd.DataFrame(columns=['CHR', 'BP', 'SNP', 'P'])

del ss_dfs
gc.collect()
print(df)

# If p2 thresh is 1, then we want to keep all available SNPs
# This means that there could be variants in the ref panel which aren't in the GWAS
# So, we add new rows to the GWAS summary stats for those missing variants
# This comes in handy so we aren't dropping proxy SNPs that may be associated with other phenotypes

if p2thresh == 1 and len(df) > 0 and df['P'].min() < p1thresh:

    bim_non_match = bim[~bim[1].isin(df['SNP'])].copy()
    bim_non_match[3] = bim_non_match[3].astype(int)

    # Pull out min/max windows
    candidate_lead_snp_pos = df[df['P'] <= p1thresh]['BP'].astype(int).sort_values()
    candidate_lead_snp_pos_min = candidate_lead_snp_pos - bp_window
    candidate_lead_snp_pos_max = candidate_lead_snp_pos + bp_window

    print(len(candidate_lead_snp_pos), 'candidate lead variants')

    bim_non_match = bim_non_match[(candidate_lead_snp_pos_min.min() < bim_non_match[3]) & (bim_non_match[3] < candidate_lead_snp_pos_max.max())]

    bim_in_window_mask = np.zeros(len(bim_non_match)).astype(bool)

    for start, end in zip(candidate_lead_snp_pos_min.values, candidate_lead_snp_pos_max.values):
        bim_in_window_mask |= ((start < bim_non_match[3]) & (bim_non_match[3] < end)).values

    add_rows = bim_non_match[bim_in_window_mask].copy()

    add_df = add_rows.rename(columns={0: 'CHR', 3: 'BP', 1: 'SNP'})[['CHR', 'BP', 'SNP']]
    add_df['P'] = 0.999

    df = pd.concat([df, add_df])


df = df.drop_duplicates(subset='SNP', keep='first')
df[['SNP', 'P', 'CHR', 'BP']].to_csv(output_sumstats, sep='\t', index=False, na_rep='NA')

# This is for the extract file
df['LABEL'] = df['SNP']
df[['CHR', 'BP', 'BP', 'LABEL']].dropna(how='any').to_csv(output_extract, sep='\t', index=False, header=False)

# This gets the min p value so we know whether to actually test this chromosome
p_series = pd.Series(dtype=object, index=['ANALYSIS', 'CHR', 'MIN_P'])
p_series.loc['ANALYSIS'] = analysis
p_series.loc['CHR'] = args.chr
p_series.loc['MIN_P'] = df['P'].min() if len(df) > 0 else 2
p_series.to_csv(output_min_p, header=False)
