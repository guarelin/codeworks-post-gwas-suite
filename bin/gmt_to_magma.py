#!/usr/bin/env python3
"""
GMT gene-set file (name, description, gene, gene, ...) -> MAGMA --set-annot file (name gene gene ...).

MAGMA's gene IDs here are Entrez IDs (NCBI gene locations), so the GMT must use Entrez IDs (MSigDB: *.entrez.gmt).
Non-numeric IDs are dropped; if most are non-numeric the file is probably a gene-symbol GMT and the script stops.
"""
import argparse
import sys


def convert(lines):
    sets, kept, dropped = [], 0, 0
    for line in lines:
        f = line.rstrip('\n').split('\t')
        if len(f) < 3:
            continue
        genes = [g for g in f[2:] if g.strip()]
        ids = [g for g in genes if g.isdigit()]
        kept += len(ids)
        dropped += len(genes) - len(ids)
        if ids:
            sets.append(f[0] + ' ' + ' '.join(ids))
    return sets, kept, dropped


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--gmt', required=True)
    p.add_argument('--out', required=True)
    a = p.parse_args()
    with open(a.gmt) as fh:
        sets, kept, dropped = convert(fh)
    if dropped > kept:
        sys.exit('%s: %d of %d gene IDs are not Entrez IDs; use the Entrez version of the GMT (e.g. *.entrez.gmt)'
                 % (a.gmt, dropped, kept + dropped))
    with open(a.out, 'w') as fh:
        fh.write('\n'.join(sets) + '\n')
    print('%d sets, %d gene entries kept, %d non-numeric dropped' % (len(sets), kept, dropped))


if __name__ == '__main__':
    main()
