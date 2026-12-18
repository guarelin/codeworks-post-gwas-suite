"""Shared helpers for the post-gwas-suite bin/ scripts (GWAS-SSF, I/O standard v0)."""
import re

import pandas as pd

SSF_COLUMNS = ['chromosome', 'base_pair_location', 'effect_allele', 'other_allele', 'beta',
               'standard_error', 'effect_allele_frequency', 'p_value', 'variant_id', 'n']
PRIMARY_CHROMS = [str(i) for i in range(1, 23)] + ['X', 'Y', 'MT']
_CHROM_ALIASES = {'23': 'X', '24': 'Y', '25': 'X', '26': 'MT', 'M': 'MT'}
_COMPLEMENT = str.maketrans('ACGTacgt', 'TGCAtgca')
POSITIONAL_ID = re.compile(r'^(chr)?([0-9]{1,2}|X|Y|MT|M):([0-9]+):([A-Za-z]+):([A-Za-z]+)$')


def normalize_chrom(series):
    """'chr1' -> '1', 23 -> 'X', 'M' -> 'MT'. Works on a pandas Series of any dtype."""
    s = series.astype(str).str.strip().str.replace(r'^chr', '', regex=True, case=False).str.upper()
    return s.replace(_CHROM_ALIASES)


def complement(series):
    """Base-wise complement (no reversal: alleles here are read 5'->3' on the new strand)."""
    return series.astype(str).str.translate(_COMPLEMENT)


def sort_ssf(df):
    order = {c: i for i, c in enumerate(PRIMARY_CHROMS)}
    return df.sort_values(['chromosome', 'base_pair_location'],
                          key=lambda s: s.map(order) if s.name == 'chromosome' else s)


def write_ssf(df, path):
    df = df.copy()
    for c in ['base_pair_location', 'n']:   # integers in GWAS-SSF; NA stays NA
        df[c] = pd.to_numeric(df[c], errors='coerce').round().astype('Int64')
    extra = [c for c in df.columns if c not in SSF_COLUMNS]
    df[SSF_COLUMNS + extra].to_csv(path, sep='\t', index=False, na_rep='NA')
