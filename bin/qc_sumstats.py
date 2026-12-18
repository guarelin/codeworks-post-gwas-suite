#!/usr/bin/env python3
"""
Basic checks on a harmonised GWAS-SSF file. Drops rows that downstream tools can't use and reports
what was dropped and lambda GC. Exits non-zero, with a clear message, when too little survives.

Dropped: missing position/alleles/beta/se/p; p outside (0, 1]; se <= 0; alleles that are not A/C/G/T
strings or are equal; effect_allele_frequency outside [0, 1]; non-primary chromosomes; duplicated
(chromosome, position, effect_allele, other_allele), all copies.
"""
import argparse
import json
import sys

import numpy as np
import pandas as pd
from scipy import stats

from sumstats_utils import PRIMARY_CHROMS, sort_ssf, write_ssf

ACGT = r'^[ACGT]+$'


def lambda_gc(p):
    p = p[(p > 0) & (p <= 1)]
    if len(p) == 0:
        return float('nan')
    return float(np.median(stats.chi2.isf(p, 1)) / stats.chi2.ppf(0.5, 1))


def qc(df):
    counts = {'input': int(len(df))}
    checks = {
        'missing_required': df[['base_pair_location', 'effect_allele', 'other_allele', 'beta',
                                'standard_error', 'p_value']].isna().any(axis=1),
        'non_primary_chromosome': ~df['chromosome'].astype(str).isin(PRIMARY_CHROMS),
        'p_out_of_range': ~df['p_value'].between(0, 1, inclusive='right'),
        'se_not_positive': ~(df['standard_error'] > 0),
        'bad_alleles': ~(df['effect_allele'].astype(str).str.match(ACGT)
                         & df['other_allele'].astype(str).str.match(ACGT)
                         & (df['effect_allele'] != df['other_allele'])),
        'eaf_out_of_range': df['effect_allele_frequency'].notna() & ~df['effect_allele_frequency'].between(0, 1),
    }
    drop = pd.Series(False, index=df.index)
    for name, mask in checks.items():
        new = mask & ~drop
        counts[name] = int(new.sum())
        drop |= mask
    df = df[~drop]
    dup = df.duplicated(['chromosome', 'base_pair_location', 'effect_allele', 'other_allele'], keep=False)
    counts['duplicates_dropped'] = int(dup.sum())
    df = df[~dup]
    counts['output'] = int(len(df))
    counts['lambda_gc'] = lambda_gc(df['p_value'].to_numpy())
    return df, counts


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--input', required=True)
    p.add_argument('--analysis', required=True)
    p.add_argument('--out', required=True)
    p.add_argument('--report', required=True)
    p.add_argument('--min-kept-fraction', type=float, default=0.5)
    a = p.parse_args()
    df = pd.read_table(a.input, dtype={'chromosome': str, 'variant_id': str})
    out, counts = qc(df)
    counts['analysis'] = a.analysis
    json.dump(counts, open(a.report, 'w'), indent=2)
    write_ssf(sort_ssf(out), a.out)
    print(json.dumps(counts))
    frac = counts['output'] / max(counts['input'], 1)
    if frac < a.min_kept_fraction:
        sys.exit(f'{a.analysis}: QC kept only {frac:.1%} of variants (min {a.min_kept_fraction:.0%}); '
                 f'see {a.report}')


if __name__ == '__main__':
    main()
