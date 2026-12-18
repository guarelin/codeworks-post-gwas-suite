"""pytest for the reference-building helpers (no network)."""
import gzip
import os
import subprocess
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'bin'))

from download_checked import BGZF_EOF, is_bgzf  # noqa: E402
from kg_resolve_files import resolve  # noqa: E402

HTML = open(os.path.join(os.path.dirname(__file__), '..', 'data', 'references', 'kg_phase3_index.html')).read()


def test_resolve_takes_the_latest_version_and_ignores_tbi():
    files, missing = resolve(HTML, ['1', '22', 'X'])
    assert missing == []
    assert files['1'].endswith('_v5b.20130502.genotypes.vcf.gz')
    assert files['X'] == 'ALL.chrX.phase3_shapeit2_mvncall_integrated_v1c.20130502.genotypes.vcf.gz'


def test_resolve_reports_missing():
    files, missing = resolve(HTML, ['1', '2'])
    assert missing == ['2'] and '1' in files


def test_is_bgzf(tmp_path):
    page = tmp_path / 'x.vcf.gz'
    page.write_text('<html><head><title>404 Not Found</title></head></html>\n')
    assert not is_bgzf(str(page))
    plain = tmp_path / 'plain.gz'
    with gzip.open(plain, 'wb') as fh:
        fh.write(b'not bgzf')
    assert not is_bgzf(str(plain))              # gzip but no BGZF extra field / EOF block
    good = tmp_path / 'good.vcf.gz'
    # a minimal BGZF file: one empty BGZF block is exactly the EOF marker
    good.write_bytes(BGZF_EOF + BGZF_EOF)
    assert is_bgzf(str(good))
