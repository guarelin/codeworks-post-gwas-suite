#!/usr/bin/env python3
"""
Lift a GWAS-SSF file to another build with UCSC liftOver.

Fixes over the old Snakemake liftover (checked against Ensembl, scripts/verify_liftover.py):
  - each 1-based position P goes in as BED [P-1, P) and comes back as start+1 (the old [P, P+1) was
    2 bp low on reverse-strand chains and wrong or dropped at chain-block edges);
  - rows are joined by ID, not by order;
  - the output strand is recorded, and alleles are complemented when it is '-';
  - variants that land on another chromosome or a non-primary contig are dropped;
  - variants that collide after lifting (same position and alleles) are all dropped.
Positional variant IDs (chr:pos:A:B) are rewritten in the new build; other IDs (rsIDs) are kept.
"""
import argparse
import json
import os
import subprocess
import sys
import tempfile

import pandas as pd

from sumstats_utils import POSITIONAL_ID, PRIMARY_CHROMS, complement, normalize_chrom, sort_ssf, write_ssf


def to_bed6(df):
    return pd.DataFrame({'chrom': 'chr' + df['chromosome'].astype(str),
                         'start': df['base_pair_location'].astype('int64') - 1,
                         'end': df['base_pair_location'].astype('int64'),
                         'name': df.index.astype(str), 'score': 0, 'strand': '+'})


def read_lifted(path):
    if os.path.getsize(path) == 0:
        return pd.DataFrame(columns=['chrom', 'start', 'end', 'name', 'score', 'strand'])
    return pd.read_table(path, header=None, names=['chrom', 'start', 'end', 'name', 'score', 'strand'],
                         dtype={'chrom': str, 'name': str})


def apply_liftover(df, lifted):
    """Pure step: df (GWAS-SSF, any index) + liftOver BED6 output -> (lifted df, counts)."""
    counts = {'input': int(len(df))}
    lifted = lifted.copy()
    lifted.index = lifted['name'].astype(int)
    lifted['new_chrom'] = normalize_chrom(lifted['chrom'])
    lifted['new_pos'] = lifted['start'].astype('int64') + 1

    out = df.join(lifted[['new_chrom', 'new_pos', 'strand']], how='inner')
    counts['unmapped'] = counts['input'] - int(len(out))

    off_primary = ~out['new_chrom'].isin(PRIMARY_CHROMS)
    counts['non_primary_contig'] = int(off_primary.sum())
    out = out[~off_primary]
    moved = out['new_chrom'] != normalize_chrom(out['chromosome'])
    counts['chromosome_changed'] = int(moved.sum())
    out = out[~moved]

    minus = out['strand'] == '-'
    counts['minus_strand_complemented'] = int(minus.sum())
    for c in ['effect_allele', 'other_allele']:
        out.loc[minus, c] = complement(out.loc[minus, c])

    ids = out['variant_id'].astype(str).str.extract(POSITIONAL_ID)
    positional = ids[1].notna()
    a3 = ids[3].where(~minus, complement(ids[3].fillna('')))
    a4 = ids[4].where(~minus, complement(ids[4].fillna('')))
    prefix = ids[0].fillna('')
    out.loc[positional, 'variant_id'] = (prefix + out['new_chrom'] + ':' + out['new_pos'].astype(str) + ':'
                                         + a3 + ':' + a4)[positional]

    out['chromosome'] = out['new_chrom']
    out['base_pair_location'] = out['new_pos']
    out = out.drop(columns=['new_chrom', 'new_pos', 'strand'])

    key = ['chromosome', 'base_pair_location', 'effect_allele', 'other_allele']
    dup = out.duplicated(key, keep=False)
    counts['collisions_dropped'] = int(dup.sum())
    out = out[~dup]
    counts['output'] = int(len(out))
    return out, counts


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--input', required=True)
    p.add_argument('--chain', required=True)
    p.add_argument('--liftover', default='liftOver')
    p.add_argument('--from-build', required=True)
    p.add_argument('--to-build', required=True)
    p.add_argument('--out', required=True)
    p.add_argument('--report', required=True)
    p.add_argument('--min-mapped-fraction', type=float, default=0.9)
    a = p.parse_args()

    df = pd.read_table(a.input, dtype={'chromosome': str, 'variant_id': str}).reset_index(drop=True)
    df = df[df['base_pair_location'].notna()]
    with tempfile.TemporaryDirectory(dir='.') as wd:
        bed, out_bed, unmapped = (os.path.join(wd, x) for x in ('in.bed', 'out.bed', 'unmapped.bed'))
        to_bed6(df).to_csv(bed, sep='\t', header=False, index=False)
        subprocess.run([a.liftover, bed, a.chain, out_bed, unmapped], check=True)
        lifted = read_lifted(out_bed)

    out, counts = apply_liftover(df, lifted)
    counts.update({'from_build': a.from_build, 'to_build': a.to_build})
    json.dump(counts, open(a.report, 'w'), indent=2)
    write_ssf(sort_ssf(out), a.out)
    frac = counts['output'] / max(counts['input'], 1)
    print(json.dumps(counts))
    if frac < a.min_mapped_fraction:
        sys.exit(f'only {frac:.1%} of variants survived liftover (min {a.min_mapped_fraction:.0%}): '
                 f'is the declared build ({a.from_build}) right?')


if __name__ == '__main__':
    main()
