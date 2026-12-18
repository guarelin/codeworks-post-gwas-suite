#!/usr/bin/env python3
"""
Collect ldsc.py --h2 logs into one table, with liability-scale h2 (Lee et al. 2011) for binary traits that have
pop_prev and case/control counts. Quantitative and survival traits are reported on the observed scale only.

--meta: TSV with analysis, trait_type, ancestry, pop_prev, n_cases, n_controls (one row per analysis).
Logs are named <analysis>.ldsc_h2.log.
"""
import argparse
import os
import re

import numpy as np
import pandas as pd
from scipy.stats import norm

FIELDS = {  # column: (log line prefix, has SE)
    'h2_obs': ('Total Observed scale h2', True),
    'lambda_gc': ('Lambda GC', False),
    'mean_chi2': ('Mean Chi^2', False),
    'intercept': ('Intercept', True),
    'ratio': ('Ratio', True),
}


def parse_log(text):
    row = {}
    lines = text.splitlines()
    for col, (key, has_se) in FIELDS.items():
        hit = next((l for l in lines if l.startswith(key + ':')), None)
        # "Ratio < 0 (usually indicates GC correction)." has no estimate
        vals = re.findall(r'-?[0-9.]+(?:e-?[0-9]+)?', hit.split(':', 1)[1]) if hit and '<' not in hit else []
        row[col] = float(vals[0]) if vals else np.nan
        if has_se:
            row[col + '_se'] = float(vals[1]) if len(vals) > 1 else np.nan
    snps = re.findall(r'After merging with regression SNP LD, (\d+) SNPs remain', text)
    row['n_snps'] = int(snps[-1]) if snps else np.nan
    return row


def liability_multiplier(k, p):
    if not (0 < k < 1 and 0 < p < 1):
        return np.nan
    z = norm.ppf(1 - k)
    return k ** 2 * (1 - k) ** 2 / (p * (1 - p) * norm.pdf(z) ** 2)


def summarise(meta, logs):
    rows = []
    for path in logs:
        analysis = os.path.basename(path).replace('.ldsc_h2.log', '')
        r = {'analysis': analysis}
        r.update(parse_log(open(path).read()))
        rows.append(r)
    df = pd.DataFrame(rows).merge(meta, on='analysis', how='left')
    k = pd.to_numeric(df['pop_prev'], errors='coerce')
    nca, nco = pd.to_numeric(df['n_cases'], errors='coerce'), pd.to_numeric(df['n_controls'], errors='coerce')
    p = nca / (nca + nco)
    mult = [liability_multiplier(a, b) if t == 'binary' else np.nan
            for a, b, t in zip(k, p, df['trait_type'])]
    df['sample_prev'] = p
    df['h2_liability'] = df['h2_obs'] * mult
    df['h2_liability_se'] = df['h2_obs_se'] * mult
    df['scale_note'] = np.where(df['h2_liability'].notna(), 'liability (Lee et al. 2011)',
                         np.where(df['trait_type'] == 'binary', 'observed: needs pop_prev, n_cases, n_controls',
                         np.where(df['trait_type'] == 'survival', 'observed: no liability scale for survival', 'observed')))
    order = ['analysis', 'ancestry', 'trait_type', 'n_snps', 'h2_obs', 'h2_obs_se', 'h2_liability', 'h2_liability_se',
             'pop_prev', 'sample_prev', 'intercept', 'intercept_se', 'ratio', 'ratio_se', 'lambda_gc', 'mean_chi2',
             'scale_note']
    return df[order].sort_values('analysis')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--meta', required=True)
    p.add_argument('--logs', nargs='+', required=True)
    p.add_argument('--out', required=True)
    a = p.parse_args()
    meta = pd.read_csv(a.meta, sep='\t', dtype=str, keep_default_na=False).replace('', np.nan)
    summarise(meta, a.logs).to_csv(a.out, sep='\t', index=False, na_rep='NA')


if __name__ == '__main__':
    main()
