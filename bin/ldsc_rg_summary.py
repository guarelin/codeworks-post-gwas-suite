#!/usr/bin/env python3
"""
Collect ldsc.py --rg logs into one table: one row per trait pair, from each log's
"Summary of Genetic Correlation Results" block. Trait names come from the sumstats file names
(<analysis>.ldsc.parquet). --meta (analysis, ancestry) adds the ancestry column.
"""
import argparse
import os

import numpy as np
import pandas as pd

COLUMNS = ['p1', 'p2', 'rg', 'se', 'z', 'p', 'h2_obs', 'h2_obs_se', 'h2_int', 'h2_int_se', 'gcov_int', 'gcov_int_se']


def analysis_name(path):
    return os.path.basename(path).replace('.ldsc.parquet', '')


def parse_rg_log(text):
    lines = text.splitlines()
    try:
        start = next(i for i, l in enumerate(lines) if l.strip() == 'Summary of Genetic Correlation Results')
    except StopIteration:
        return pd.DataFrame(columns=COLUMNS)
    header = lines[start + 1].split()
    rows = []
    for l in lines[start + 2:]:
        if not l.strip() or l.startswith('Analysis finished'):
            break
        rows.append(l.split())
    df = pd.DataFrame(rows, columns=header)
    for c in df.columns:
        if c not in ('p1', 'p2'):
            df[c] = pd.to_numeric(df[c], errors='coerce')
    df['p1'] = df['p1'].map(analysis_name)
    df['p2'] = df['p2'].map(analysis_name)
    return df


def summarise(logs, meta):
    tables = [parse_rg_log(open(f).read()) for f in logs]
    df = pd.concat(tables, ignore_index=True) if tables else pd.DataFrame(columns=COLUMNS)
    anc = dict(zip(meta['analysis'], meta['ancestry']))
    df.insert(2, 'ancestry', df['p1'].map(anc))
    return df.sort_values(['ancestry', 'p1', 'p2']).reset_index(drop=True)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--logs', nargs='+', required=True)
    p.add_argument('--meta', required=True)
    p.add_argument('--out', required=True)
    a = p.parse_args()
    meta = pd.read_csv(a.meta, sep='\t', dtype=str)
    summarise(a.logs, meta).to_csv(a.out, sep='\t', index=False, na_rep='NA')


if __name__ == '__main__':
    main()
