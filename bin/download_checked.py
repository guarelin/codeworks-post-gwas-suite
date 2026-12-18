#!/usr/bin/env python3
"""
Download a file and check it before keeping it: HTTP errors fail (no saving an error page), and --bgzf requires
the BGZF magic and the 28-byte BGZF end-of-file block, so a truncated or HTML "download" is rejected. Writes the
file's md5 to <out>.md5 (md5sum format). Progress is printed every ~5%.
"""
import argparse
import hashlib
import os
import sys
import time
import urllib.request

BGZF_EOF = bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000')


def is_bgzf(path):
    if os.path.getsize(path) < 28:
        return False
    with open(path, 'rb') as fh:
        head = fh.read(4)
        fh.seek(-28, os.SEEK_END)
        tail = fh.read(28)
    return head[:3] == b'\x1f\x8b\x08' and head[3] & 4 and tail == BGZF_EOF


def md5sum(path, chunk=1 << 22):
    h = hashlib.md5()
    with open(path, 'rb') as fh:
        for b in iter(lambda: fh.read(chunk), b''):
            h.update(b)
    return h.hexdigest()


def download(url, out, tries=4):
    for attempt in range(1, tries + 1):
        try:
            with urllib.request.urlopen(url, timeout=300) as r, open(out + '.part', 'wb') as fh:
                total, done, step = int(r.headers.get('Content-Length') or 0), 0, 0
                for b in iter(lambda: r.read(1 << 22), b''):
                    fh.write(b)
                    done += len(b)
                    if total and done * 20 // total > step:
                        step = done * 20 // total
                        print('[%s] %s %d%%' % (time.strftime('%H:%M:%S'), os.path.basename(out), step * 5), flush=True)
            os.replace(out + '.part', out)
            return
        except Exception as e:  # network errors and HTTP errors (404 raises, so no error page is saved)
            print('attempt %d/%d failed for %s: %s' % (attempt, tries, url, e), file=sys.stderr, flush=True)
            time.sleep(10 * attempt)
    sys.exit('could not download %s' % url)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--url', required=True)
    p.add_argument('--out', required=True)
    p.add_argument('--bgzf', action='store_true', help='require a complete BGZF file (VCF.gz, .tbi)')
    a = p.parse_args()
    download(a.url, a.out)
    if a.bgzf and not is_bgzf(a.out):
        os.remove(a.out)
        sys.exit('%s is not a complete BGZF file (truncated, or an error page)' % a.url)
    with open(a.out + '.md5', 'w') as fh:
        fh.write('%s  %s\n' % (md5sum(a.out), os.path.basename(a.out)))


if __name__ == '__main__':
    main()
