#!/usr/bin/env python3
"""
Lift a PLINK .bim to another build without touching the genotypes: writes a new .bim with the SAME number of rows,
in the SAME order, to be staged next to the original .bed/.fam.

Each variant goes through liftOver as BED6 [P-1, P) with its row number (same method as liftover_sumstats.py).
A variant is kept when it maps to the same primary chromosome and its new position keeps the chromosome sorted:
per chromosome, the longest non-decreasing run of new positions is kept (in file order). Alleles are complemented
when the variant lands on the minus strand (the .bed codes genotypes by allele column, so this is safe).

Every other variant stays in its row (the .bed still has it) but is made unusable: ID liftover_dropped_<row>,
alleles N / . (never match A/C/G/T sumstats; dropped by plink2 --snps-only just-acgt), and the position of the
previous kept variant so the file stays sorted. Kept variants that collide (same new position and alleles, or same
rewritten ID) are all dropped. cM is set to 0 (not valid after liftover). Positional IDs
(chr:pos:A:B) of kept variants are rewritten in the new build; rsIDs are kept.
"""
import argparse
import bisect
import json
import os
import subprocess
import tempfile

import numpy as np
import pandas as pd

from sumstats_utils import POSITIONAL_ID, PRIMARY_CHROMS, complement, normalize_chrom

BIM_COLS = ['chr', 'id', 'cm', 'pos', 'a1', 'a2']


def longest_nondecreasing(values):
    """Indices (into values) of one longest non-decreasing subsequence, in order. O(n log n)."""
    tails, tails_idx, prev = [], [], [-1] * len(values)
    for i, v in enumerate(values):
        k = bisect.bisect_right(tails, v)
        if k == len(tails):
            tails.append(v)
            tails_idx.append(i)
        else:
            tails[k] = v
            tails_idx[k] = i
        prev[i] = tails_idx[k - 1] if k > 0 else -1
    out, i = [], tails_idx[-1] if tails_idx else -1
    while i != -1:
        out.append(i)
        i = prev[i]
    return out[::-1]


def apply_bim_liftover(bim, lifted, offset=0):
    """bim (BIM_COLS, original order) + liftOver BED6 output (name = row number within bim) -> (new bim, counts).
    offset: row number of bim's first row in the whole file, so placeholder IDs stay unique across chromosome blocks."""
    bim = bim.reset_index(drop=True).copy()
    counts = {'input': int(len(bim))}
    bim['chr_n'] = normalize_chrom(bim['chr'])
    lifted = lifted.copy()
    lifted.index = lifted['name'].astype(int)
    new_chr = normalize_chrom(lifted['chrom']).reindex(bim.index)
    new_pos = (lifted['start'].astype('int64') + 1).reindex(bim.index)
    strand = lifted['strand'].reindex(bim.index)

    mapped = new_chr.notna()
    counts['unmapped'] = int((~mapped).sum())
    same = mapped & (new_chr == bim['chr_n']) & new_chr.isin(PRIMARY_CHROMS)
    counts['chromosome_changed_or_non_primary'] = int((mapped & ~same).sum())

    keep = pd.Series(False, index=bim.index)
    for c, idx in bim.index[same].to_series().groupby(bim.loc[same, 'chr_n']):
        rows = idx.to_numpy()
        kept = longest_nondecreasing(new_pos[rows].tolist())
        keep[rows[kept]] = True
    counts['dropped_out_of_order'] = int((same & ~keep).sum())

    minus = keep & (strand == '-')
    counts['minus_strand_complemented'] = int(minus.sum())
    out = bim.copy()
    out.loc[keep, 'pos'] = new_pos[keep].astype('int64')
    out.loc[minus, 'a1'] = complement(out.loc[minus, 'a1'])
    out.loc[minus, 'a2'] = complement(out.loc[minus, 'a2'])

    # positional IDs (chr:pos:A:B) are rewritten in the new build, like liftover_sumstats.py; rsIDs are kept
    ids = out['id'].astype(str).str.extract(POSITIONAL_ID)
    positional = keep & ids[1].notna()
    a3 = ids[3].where(~minus, complement(ids[3].fillna('')))
    a4 = ids[4].where(~minus, complement(ids[4].fillna('')))
    new_ids = ids[0].fillna('') + out['chr_n'] + ':' + out['pos'].astype(str) + ':' + a3 + ':' + a4
    out.loc[positional, 'id'] = new_ids[positional]
    counts['ids_rewritten'] = int(positional.sum())

    # different source variants can land on the same position with the same alleles (and so the same rewritten ID):
    # drop every copy, as liftover_sumstats.py does, since plink2 refuses duplicate IDs and they're ambiguous anyway
    a_lo = out[['a1', 'a2']].min(axis=1)
    a_hi = out[['a1', 'a2']].max(axis=1)
    collide = keep & (pd.DataFrame({'c': out['chr_n'], 'p': out['pos'], 'lo': a_lo, 'hi': a_hi})[keep]
                      .duplicated(keep=False).reindex(out.index, fill_value=False))
    collide |= keep & out['id'].where(keep).duplicated(keep=False).reindex(out.index, fill_value=False) & out['id'].notna()
    counts['collisions_dropped'] = int(collide.sum())
    keep &= ~collide

    drop = ~keep
    out.loc[drop, 'id'] = ['liftover_dropped_%d' % (i + offset) for i in out.index[drop]]
    out.loc[drop, 'a1'] = 'N'
    out.loc[drop, 'a2'] = '.'
    # dropped rows take the previous kept position on their chromosome (1 before the first one)
    pos = out['pos'].where(keep)
    out['pos'] = pos.groupby(out['chr_n']).ffill().fillna(1).astype('int64')
    out['cm'] = 0
    counts['kept'] = int(keep.sum())
    return out[BIM_COLS], counts


def chromosome_blocks(path, chunksize=2_000_000):
    """Yield the .bim one chromosome (contiguous run) at a time."""
    pending = None
    for chunk in pd.read_csv(path, sep=r'\s+', header=None, names=BIM_COLS, chunksize=chunksize,
                             dtype={'chr': str, 'id': str, 'a1': str, 'a2': str}):
        if pending is not None:
            chunk = pd.concat([pending, chunk], ignore_index=True)
        change = chunk['chr'].ne(chunk['chr'].shift()).cumsum()
        groups = [g for _, g in chunk.groupby(change, sort=False)]
        for g in groups[:-1]:
            yield g.reset_index(drop=True)
        pending = groups[-1]
    if pending is not None and len(pending):
        yield pending.reset_index(drop=True)


def lift_block(bim, chain, liftover, wd, offset):
    bed, out_bed, unmapped = (os.path.join(wd, x) for x in ('in.bed', 'out.bed', 'unmapped.bed'))
    pd.DataFrame({'c': 'chr' + normalize_chrom(bim['chr']), 's': bim['pos'].astype('int64') - 1,
                  'e': bim['pos'].astype('int64'), 'n': np.arange(len(bim)), 'sc': 0, 'st': '+'}
                 ).to_csv(bed, sep='\t', header=False, index=False)
    subprocess.run([liftover, bed, chain, out_bed, unmapped], check=True)
    lifted = (pd.read_csv(out_bed, sep='\t', header=None, names=['chrom', 'start', 'end', 'name', 'score', 'strand'],
                          dtype={'chrom': str}) if os.path.getsize(out_bed) else
              pd.DataFrame(columns=['chrom', 'start', 'end', 'name', 'score', 'strand']))
    return apply_bim_liftover(bim, lifted, offset)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--bim', required=True)
    p.add_argument('--chain', required=True)
    p.add_argument('--liftover', default='liftOver')
    p.add_argument('--out', required=True, help='output .bim (same basename as the input, in another directory)')
    p.add_argument('--report', required=True)
    p.add_argument('--min-kept-fraction', type=float, default=0.9)
    a = p.parse_args()
    # never overwrite the input (it is usually a symlink to the user's genotype files)
    if os.path.exists(a.out) and (os.path.islink(a.out) or os.path.realpath(a.out) == os.path.realpath(a.bim)):
        raise SystemExit('refusing to write %s: it is the input .bim or a symlink' % a.out)
    if os.path.realpath(a.out) == os.path.realpath(a.bim):
        raise SystemExit('refusing to write %s: same file as the input .bim' % a.out)
    # one chromosome at a time (the .bim is chromosome-contiguous, as PLINK requires): memory stays at one chromosome
    # even for a whole-genome panel with tens of millions of variants
    totals, offset = {}, 0
    with open(a.out, 'w') as out_fh, tempfile.TemporaryDirectory(dir='.') as wd:
        for block in chromosome_blocks(a.bim):
            out, counts = lift_block(block, a.chain, a.liftover, wd, offset)
            out.to_csv(out_fh, sep='\t', header=False, index=False)
            for k, v in counts.items():
                totals[k] = totals.get(k, 0) + v
            offset += len(block)
    counts = totals
    counts['bim'] = os.path.basename(a.bim)
    json.dump(counts, open(a.report, 'w'), indent=2)
    print(json.dumps(counts))
    if counts['kept'] / max(counts['input'], 1) < a.min_kept_fraction:
        raise SystemExit('%s: only %d of %d variants kept after liftover; is the panel build right?'
                         % (a.bim, counts['kept'], counts['input']))


if __name__ == '__main__':
    main()
