#!/usr/bin/env python3
"""
Turn a SNP-list "BED" (e.g. HapMap3: chrom, start, end, rsid[, A1, A2]) into exact plink2 --extract bed1 ranges
for one chromosome of a panel, working out the coordinate convention from the data.

Files called BED disagree: true UCSC BED has a 0-based start (1-based position = start + 1), but some HapMap3
files (e.g. the PMBB polyfun fork's) put the 1-based position in the start column. Reading one as the other shifts
every SNP by 1 bp and almost nothing matches. So both readings are tried against the panel's .bim (position, and
alleles when the list has them) and the one with more matches is used; the choice is logged and reported.
Python 3.8 compatible (runs in the ldsc image).
"""
import argparse
import gzip
import json
import sys

import pandas as pd


def read_list(path, chrom):
    opener = gzip.open if path.endswith('.gz') else open
    rows = []
    with opener(path, 'rt') as fh:
        for line in fh:
            f = line.split()
            if not f or f[0].startswith(('#', 'track', 'browser')):
                continue
            if f[0].replace('chr', '') == chrom:
                rows.append(f)
    if not rows:
        return pd.DataFrame(columns=['start', 'a1', 'a2'])
    width = min(len(r) for r in rows)
    df = pd.DataFrame([r[:width] for r in rows])
    out = pd.DataFrame({'start': df[1].astype('int64')})
    if width >= 6:
        out['a1'], out['a2'] = df[4].str.upper(), df[5].str.upper()
    return out


def read_variants(path):
    """chr, pos, a1, a2 from a .bim, or a .pvar (header #CHROM POS ID REF ALT ...)."""
    if path.endswith('.pvar'):
        with open(path) as fh:
            skip = sum(1 for line in iter(fh.readline, '') if line.startswith('##'))
        df = pd.read_csv(path, sep='\t', skiprows=skip, dtype=str)
        df.columns = [c.lstrip('#') for c in df.columns]
        return pd.DataFrame({'chr': df['CHROM'], 'pos': df['POS'].astype('int64'), 'a1': df['REF'], 'a2': df['ALT']})
    df = pd.read_csv(path, sep=r'\s+', header=None, names=['chr', 'id', 'cm', 'pos', 'a1', 'a2'],
                     dtype={'chr': str, 'a1': str, 'a2': str})
    return df[['chr', 'pos', 'a1', 'a2']]


def choose(snps, bim):
    """Return (positions, convention, counts) for the reading with more matches."""
    keys = set(zip(bim['pos'], bim['a1'], bim['a2'])) | set(zip(bim['pos'], bim['a2'], bim['a1']))
    pos_only = set(bim['pos'])
    counts = {}
    best = None
    for name, shift in [('0-based start (UCSC BED)', 1), ('1-based position in start column', 0)]:
        pos = snps['start'] + shift
        if 'a1' in snps:
            hit = [(p, x, y) in keys for p, x, y in zip(pos, snps['a1'], snps['a2'])]
        else:
            hit = [p in pos_only for p in pos]
        counts[name] = int(sum(hit))
        if best is None or counts[name] > counts[best[1]]:
            best = (pos[hit], name)
    return best[0], best[1], counts


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--list', required=True)
    p.add_argument('--bim', required=True)
    p.add_argument('--chr', required=True)
    p.add_argument('--out', required=True, help='bed1 ranges (chrom, pos, pos) for plink2 --extract bed1')
    p.add_argument('--report', required=True)
    a = p.parse_args()
    chrom = a.chr.replace('chr', '')
    bim = read_variants(a.bim)
    bim = bim[bim['chr'].str.replace('chr', '') == chrom]
    snps = read_list(a.list, chrom)
    pos, convention, counts = choose(snps, bim)
    with open(a.out, 'w') as fh:
        for p_ in sorted(set(pos)):
            fh.write('%s\t%d\t%d\n' % (chrom, p_, p_))
    report = {'chr': chrom, 'list_snps': int(len(snps)), 'panel_variants': int(len(bim)),
              'matches_by_reading': counts, 'used': convention, 'extracted': int(len(set(pos)))}
    json.dump(report, open(a.report, 'w'), indent=2)
    print(json.dumps(report))
    if len(snps) and not len(pos):
        sys.exit('no SNP of %s matches the panel on chr%s under either coordinate reading' % (a.list, chrom))


if __name__ == '__main__':
    main()
