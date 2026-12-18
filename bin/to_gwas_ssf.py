#!/usr/bin/env python3
"""
Convert one sumstats file to GWAS-SSF (I/O standard v0 column names), without changing build.

Formats:
  gwas-ssf  already GWAS-SSF (incl. pmbb-nf-toolkit-saige-family output: N, N_event, N_censor, N_case, N_ctrl
            are renamed to n, n_events, n_censored, n_cases, n_controls); n filled from --n if missing
  saige     raw SAIGE step 2 output (CHR POS MarkerID Allele1 Allele2 AF_Allele2 BETA SE p.value N...);
            effects refer to Allele2
  jck_cox   Johnathan's coxph result.txt: one 'chr:pos:A:B:beta:se:p' per line. The effect allele is
            the 4th field (= .bim A1), per PLAN.md. Confirm on UNC13A rs12608932 (C = shorter survival).
  wtcoxg    not implemented yet (waiting on the first WtCoxG output)
"""
import argparse
import json
import sys

import numpy as np
import pandas as pd

from sumstats_utils import SSF_COLUMNS, normalize_chrom, write_ssf

SAIGE_MAP = {'CHR': 'chromosome', 'POS': 'base_pair_location', 'MarkerID': 'variant_id',
             'Allele2': 'effect_allele', 'Allele1': 'other_allele', 'BETA': 'beta', 'SE': 'standard_error',
             'AF_Allele2': 'effect_allele_frequency', 'p.value': 'p_value'}


# Sample-size columns as pmbb-nf-toolkit-saige-family writes them (GWAS-SSF names otherwise), mapped to
# lower-case GWAS-SSF-style names. n_events is what LDSC uses for survival traits (--ldsc_survival_n events).
SSF_ALIASES = {'N': 'n', 'N_event': 'n_events', 'N_censor': 'n_censored', 'N_case': 'n_cases', 'N_ctrl': 'n_controls'}


def from_gwas_ssf(path):
    df = pd.read_table(path, dtype={'chromosome': str})
    return df.rename(columns={k: v for k, v in SSF_ALIASES.items() if k in df.columns and v not in df.columns})


def from_saige(path):
    df = pd.read_table(path, sep=r'\s+', dtype={'CHR': str})
    missing = [c for c in SAIGE_MAP if c not in df.columns]
    if missing:
        sys.exit(f'saige format: missing columns {missing} (has {list(df.columns)})')
    out = df.rename(columns=SAIGE_MAP)
    if 'N' in df.columns:
        out['n'] = df['N']
    elif {'N_case', 'N_ctrl'} <= set(df.columns):
        out['n'] = df['N_case'] + df['N_ctrl']
        out['n_cases'] = df['N_case']
        out['n_controls'] = df['N_ctrl']
    elif {'N_event', 'N_censor'} <= set(df.columns):
        out['n'] = df['N_event'] + df['N_censor']
        out['n_events'] = df['N_event']
        out['n_censored'] = df['N_censor']
    return out


def from_jck_cox(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.strip().split(':')
            if len(f) != 7:
                continue  # header line ('x') or blank
            rows.append(f)
    if not rows:
        sys.exit('jck_cox format: no chr:pos:A:B:beta:se:p lines found')
    df = pd.DataFrame(rows, columns=['chromosome', 'base_pair_location', 'a_third', 'a_fourth',
                                     'beta', 'standard_error', 'p_value'])
    df['effect_allele'] = df['a_fourth']
    df['other_allele'] = df['a_third']
    df['variant_id'] = df['chromosome'] + ':' + df['base_pair_location'] + ':' + df['a_third'] + ':' + df['a_fourth']
    df['effect_allele_frequency'] = np.nan
    return df.drop(columns=['a_third', 'a_fourth'])


READERS = {'gwas-ssf': from_gwas_ssf, 'saige': from_saige, 'jck_cox': from_jck_cox}


def convert(path, fmt, n=None):
    if fmt == 'wtcoxg':
        sys.exit('wtcoxg format is not implemented yet: add a reader once the first WtCoxG output exists')
    if fmt not in READERS:
        sys.exit(f'unknown format {fmt!r}; expected one of {sorted(READERS) + ["wtcoxg"]}')
    df = READERS[fmt](path)
    if 'n' not in df.columns or df['n'].isna().all():
        df['n'] = n if n is not None else np.nan
    elif n is not None:
        df['n'] = df['n'].fillna(n)
    missing = [c for c in SSF_COLUMNS if c not in df.columns]
    if missing:
        sys.exit(f'{fmt}: could not build GWAS-SSF columns {missing}')
    df['chromosome'] = normalize_chrom(df['chromosome'])
    df['base_pair_location'] = pd.to_numeric(df['base_pair_location'], errors='coerce').astype('Int64')
    for c in ['beta', 'standard_error', 'effect_allele_frequency', 'p_value', 'n']:
        df[c] = pd.to_numeric(df[c], errors='coerce')
    for c in ['effect_allele', 'other_allele']:
        df[c] = df[c].astype(str).str.upper()
    return df


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--input', required=True)
    p.add_argument('--format', required=True)
    p.add_argument('--n', type=float, default=None, help='sample size when the file has none')
    p.add_argument('--out', required=True)
    p.add_argument('--stats', required=True)
    a = p.parse_args()
    df = convert(a.input, a.format, a.n)
    write_ssf(df, a.out)
    json.dump({'format': a.format, 'rows': int(len(df)),
               'n_missing': bool(df['n'].isna().all())}, open(a.stats, 'w'), indent=2)


if __name__ == '__main__':
    main()
