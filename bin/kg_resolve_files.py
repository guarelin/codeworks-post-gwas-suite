#!/usr/bin/env python3
"""
List the 1000 Genomes per-chromosome genotype VCFs of a release from the server's directory index, instead of
building file names: chrX's version tag differs from the autosomes' (e.g. v1b/v1c vs v5b), and a guessed name
downloads a 404 page. When a chromosome has several versions, the highest version tag wins.

Writes a TSV: chr, file, url, tbi_url.
"""
import argparse
import re
import sys
import urllib.request

PATTERN = re.compile(r'ALL\.chr([0-9]{1,2}|X|Y)\.phase3_[A-Za-z0-9_]+?_v([0-9]+[a-z]?)\.20130502\.genotypes\.vcf\.gz(?![.\w])')


def version_key(v):
    m = re.fullmatch(r'([0-9]+)([a-z]?)', v)
    return (int(m.group(1)), m.group(2))


def resolve(index_html, chromosomes):
    found = {}
    for m in PATTERN.finditer(index_html):
        chrom, ver, name = m.group(1), m.group(2), m.group(0)
        if chrom not in found or version_key(ver) > version_key(found[chrom][0]):
            found[chrom] = (ver, name)
    missing = [c for c in chromosomes if c not in found]
    return {c: found[c][1] for c in chromosomes if c in found}, missing


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--base-url', required=True)
    p.add_argument('--index-html', default=None, help='local copy of the index page (tests, offline)')
    p.add_argument('--chromosomes', required=True, help='comma-separated, e.g. 1,2,...,22,X')
    p.add_argument('--out', required=True)
    a = p.parse_args()
    base = a.base_url.rstrip('/') + '/'
    html = open(a.index_html).read() if a.index_html else urllib.request.urlopen(base, timeout=120).read().decode()
    files, missing = resolve(html, [c.strip() for c in a.chromosomes.split(',') if c.strip()])
    if missing:
        sys.exit('no genotype VCF found in %s for chromosomes %s' % (base, missing))
    with open(a.out, 'w') as fh:
        fh.write('chr\tfile\turl\ttbi_url\n')
        for c, name in files.items():
            fh.write('%s\t%s\t%s%s\t%s%s.tbi\n' % (c, name, base, name, base, name))


if __name__ == '__main__':
    main()
