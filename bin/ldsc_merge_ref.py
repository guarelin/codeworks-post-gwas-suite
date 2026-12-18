#!/usr/bin/env python3
"""
Merge per-chromosome LD score files into one reference for ldsc.py --ref-ld / --w-ld (single prefix, no {chr}
pattern, so any subset of chromosomes works without stub files).

Inputs are polyfun parquet (CHR SNP BP A1 A2 + annotation columns) or classic ldsc .l2.ldscore.gz
(CHR SNP BP [CM MAF] L2). M is summed over the --m files, or counted from the rows when there are none.
Writes <out>.l2.ldscore.parquet, <out>.l2.M and <out>.json. Runs in the ldsc image: keep Python 3.8 compatible.
"""
import argparse
import json

import numpy as np
import pandas as pd

KEY = ['CHR', 'SNP', 'BP', 'A1', 'A2']


def read_ld(path):
    if path.endswith('.parquet'):
        df = pd.read_parquet(path)
    else:
        df = pd.read_csv(path, sep=r'\s+')
    if 'SNP' not in df.columns:
        df = df.reset_index()
    missing = [c for c in ['CHR', 'SNP', 'BP'] if c not in df.columns]
    if missing:
        raise SystemExit('%s: missing LD score columns %s' % (path, missing))
    return df.drop(columns=[c for c in ['CM', 'MAF'] if c in df.columns])


def read_m(path):
    with open(path) as fh:
        return np.array([float(v) for v in fh.readline().split()])


def merge(ld_frames):
    df = pd.concat(ld_frames, ignore_index=True)
    df['CHR'] = pd.to_numeric(df['CHR'].astype(str).str.replace('chr', '', regex=False), errors='coerce')
    df = df[df['CHR'].between(1, 22)].copy()
    df['CHR'] = df['CHR'].astype(int)
    key = ['CHR', 'BP', 'A1', 'A2'] if {'A1', 'A2'} <= set(df.columns) else ['SNP']
    dup = df.duplicated(key, keep=False)
    df = df[~dup].sort_values(['CHR', 'BP']).reset_index(drop=True)
    cols = [c for c in KEY if c in df.columns]
    return df[cols + [c for c in df.columns if c not in cols]], int(dup.sum())


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--ld', nargs='+', required=True)
    p.add_argument('--m', nargs='*', default=[])
    p.add_argument('--out', required=True)
    a = p.parse_args()
    df, n_dup = merge([read_ld(f) for f in sorted(a.ld)])
    if df.empty:
        raise SystemExit('no autosomal LD scores left after merging %s' % a.ld)
    n_annot = len([c for c in df.columns if c not in KEY])
    m = np.sum([read_m(f) for f in a.m], axis=0) if a.m else np.full(n_annot, float(len(df)))
    df.to_parquet(a.out + '.l2.ldscore.parquet', index=False)
    with open(a.out + '.l2.M', 'w') as fh:
        fh.write('\t'.join('%d' % v for v in m) + '\n')
    json.dump({'snps': int(len(df)), 'duplicates_dropped': n_dup, 'M': [float(v) for v in m],
               'chromosomes': sorted(int(c) for c in df['CHR'].unique())},
              open(a.out + '.json', 'w'), indent=2)


if __name__ == '__main__':
    main()
