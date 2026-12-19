#!/usr/bin/env python3
"""
Harmonised GWAS-SSF -> polyfun ldsc sumstats parquet (SNP CHR BP A1 A2 Z N), matched to an LD score reference.

N comes from --n-col: n by default; n_events for survival traits when --ldsc_survival_n is 'events' (the
information in a Cox score test scales with the number of events, not the cohort size). Keeps autosomal, biallelic A/C/G/T SNVs that are not strand-ambiguous (A/T, C/G), with a sample size and a finite
Z = beta / standard_error. Matches the reference by chromosome and position, and by allele set when the reference
has A1/A2 (polyfun LD scores do; classic ldsc ones don't). The reference's SNP ID is used, so rsID-keyed and
positional references both work. A1 is the effect allele. Runs in the ldsc image: keep Python 3.8 compatible.
"""
import argparse
import json
import sys

import numpy as np
import pandas as pd

PALINDROMIC = {('A', 'T'), ('T', 'A'), ('C', 'G'), ('G', 'C')}


def prep(ss, ref, n_col='n'):
    counts = {'input': int(len(ss))}
    if n_col not in ss.columns:
        counts['n_column_fallback'] = '%s missing, used n' % n_col
        n_col = 'n'
    counts['n_column'] = n_col
    ss = ss.copy()
    ss['CHR'] = pd.to_numeric(ss['chromosome'].astype(str), errors='coerce')
    keep = ss['CHR'].between(1, 22)
    counts['non_autosomal'] = int((~keep).sum())
    ss = ss[keep]

    ea, oa = ss['effect_allele'].astype(str).str.upper(), ss['other_allele'].astype(str).str.upper()
    snv = ea.str.fullmatch('[ACGT]') & oa.str.fullmatch('[ACGT]')
    counts['not_snv'] = int((~snv).sum())
    ss, ea, oa = ss[snv], ea[snv], oa[snv]
    pal = pd.Series([(x, y) in PALINDROMIC for x, y in zip(ea, oa)], index=ss.index)
    counts['palindromic'] = int(pal.sum())
    ss = ss[~pal].assign(A1=ea[~pal], A2=oa[~pal])

    ss['Z'] = ss['beta'] / ss['standard_error']
    ss['N'] = pd.to_numeric(ss[n_col], errors='coerce')
    bad = ~np.isfinite(ss['Z']) | ss['N'].isna() | (ss['N'] <= 0)
    counts['missing_z_or_n'] = int(bad.sum())
    ss = ss[~bad]

    ss['BP'] = ss['base_pair_location'].astype('int64')
    ref = ref.copy()
    ref['CHR'] = ref['CHR'].astype(int)
    ref['BP'] = ref['BP'].astype('int64')
    m = ss.merge(ref.rename(columns={'A1': 'REF_A1', 'A2': 'REF_A2'}), on=['CHR', 'BP'], how='inner')
    if {'REF_A1', 'REF_A2'} <= set(m.columns):
        same = ((m['A1'] == m['REF_A1']) & (m['A2'] == m['REF_A2'])) | ((m['A1'] == m['REF_A2']) & (m['A2'] == m['REF_A1']))
        counts['allele_mismatch_with_reference'] = int((~same).sum())
        m = m[same]
    counts['not_in_reference'] = int(len(ss) - len(m) - counts.get('allele_mismatch_with_reference', 0))
    dup = m.duplicated('SNP', keep=False)
    counts['duplicate_snp_dropped'] = int(dup.sum())
    m = m[~dup]
    counts['output'] = int(len(m))
    return m[['SNP', 'CHR', 'BP', 'A1', 'A2', 'Z', 'N']].reset_index(drop=True), counts


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--input', required=True)
    p.add_argument('--ref', required=True, help='reference prefix: <ref>.l2.ldscore.parquet')
    p.add_argument('--analysis', required=True)
    p.add_argument('--out', required=True)
    p.add_argument('--report', required=True)
    p.add_argument('--min-snps', type=int, default=100000)
    p.add_argument('--n-col', default='n', help='sample-size column for LDSC N (n, or n_events for survival)')
    a = p.parse_args()
    # read only the columns needed: a full 4.7M-row GWAS-SSF file with ~20 extra columns ran out of memory in Docker
    cols = pd.read_csv(a.input, sep='\t', nrows=0).columns
    need = ['chromosome', 'base_pair_location', 'effect_allele', 'other_allele', 'beta', 'standard_error', 'n', a.n_col]
    ss = pd.read_csv(a.input, sep='\t', usecols=[c for c in dict.fromkeys(need) if c in cols],
                     dtype={'chromosome': str, 'effect_allele': str, 'other_allele': str})
    ref_cols = pd.read_parquet(a.ref + '.l2.ldscore.parquet').columns
    ref = pd.read_parquet(a.ref + '.l2.ldscore.parquet', columns=[c for c in ['CHR', 'SNP', 'BP', 'A1', 'A2'] if c in ref_cols])
    out, counts = prep(ss, ref, a.n_col)
    counts['analysis'] = a.analysis
    json.dump(counts, open(a.report, 'w'), indent=2)
    out.to_parquet(a.out, index=False)
    print(json.dumps(counts))
    if counts['output'] < a.min_snps:
        sys.exit('%s: only %d SNPs left for LDSC (min %d); see %s' % (a.analysis, counts['output'], a.min_snps, a.report))


if __name__ == '__main__':
    main()
