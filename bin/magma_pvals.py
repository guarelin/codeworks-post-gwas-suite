#!/usr/bin/env python3
"""
One chromosome of a harmonised GWAS-SSF file -> MAGMA --pval input (SNP P N), with SNP = the LD panel's variant ID.

Variants are matched to the panel .bim by position and allele pair (either orientation); duplicate panel positions
with the same alleles are dropped. N comes from --n-col (n, or n_events for survival traits), falling back to n.
The sumstats are read in chunks, keeping only this chromosome, so multi-million-row files fit in little memory.
"""
import argparse
import json

import pandas as pd

USECOLS = ['chromosome', 'base_pair_location', 'effect_allele', 'other_allele', 'p_value', 'n', 'n_events']


def read_chr(path, chrom, chunksize=1_000_000):
    parts = []
    for chunk in pd.read_csv(path, sep='\t', usecols=lambda c: c in USECOLS, chunksize=chunksize,
                             dtype={'chromosome': str, 'effect_allele': str, 'other_allele': str}):
        parts.append(chunk[chunk['chromosome'].astype(str) == chrom])
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=USECOLS)


def match(ss, bim, n_col):
    counts = {'sumstats_variants': int(len(ss)), 'panel_variants': int(len(bim))}
    if n_col not in ss.columns:
        counts['n_column_fallback'] = '%s missing, used n' % n_col
        n_col = 'n'
    counts['n_column'] = n_col
    ss = ss.assign(lo=ss[['effect_allele', 'other_allele']].min(axis=1), hi=ss[['effect_allele', 'other_allele']].max(axis=1))
    bim = bim.assign(lo=bim[['a1', 'a2']].min(axis=1), hi=bim[['a1', 'a2']].max(axis=1))
    bim = bim[~bim.duplicated(['pos', 'lo', 'hi'], keep=False)]
    m = ss.merge(bim[['id', 'pos', 'lo', 'hi']], left_on=['base_pair_location', 'lo', 'hi'], right_on=['pos', 'lo', 'hi'])
    m = m[~m.duplicated('id', keep=False)]
    out = pd.DataFrame({'SNP': m['id'], 'P': m['p_value'], 'N': pd.to_numeric(m[n_col], errors='coerce')}).dropna()
    counts['matched'] = int(len(out))
    return out, counts


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--sumstats', required=True)
    p.add_argument('--bim', required=True)
    p.add_argument('--chr', required=True)
    p.add_argument('--n-col', default='n')
    p.add_argument('--out', required=True)
    p.add_argument('--report', required=True)
    a = p.parse_args()
    chrom = a.chr.replace('chr', '')
    bim = pd.read_csv(a.bim, sep=r'\s+', header=None, names=['chr', 'id', 'cm', 'pos', 'a1', 'a2'],
                      dtype={'chr': str, 'id': str, 'a1': str, 'a2': str})
    bim = bim[bim['chr'].str.replace('chr', '', regex=False) == chrom]
    out, counts = match(read_chr(a.sumstats, chrom), bim, a.n_col)
    out.to_csv(a.out, sep='\t', index=False)
    counts['chr'] = chrom
    json.dump(counts, open(a.report, 'w'), indent=2)
    print(json.dumps(counts))


if __name__ == '__main__':
    main()
