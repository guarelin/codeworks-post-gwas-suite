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


def test_merge_known_loci_and_provenance(tmp_path):
    import json
    import pandas as pd
    from add_overlap_provenance import add_provenance
    from merge_known_loci import curated_rows
    f = tmp_path / 'als_survival.tsv'
    f.write_text('locus\tchromosome\tbase_pair_location\trsid\ttrait\tefo\tpmid\n'
                 'UNC13A\t19\t17641880\trs12608932\tALS survival\tEFO_0000253\t\n')
    rows = curated_rows(str(f))
    assert rows.loc[0, 'STUDY ACCESSION'] == 'curated:als_survival:UNC13A' and rows.loc[0, 'CHR_POS'] == '17641880'
    lead = json.dumps([['ALS survival', 'EFO_0000253', 'PMID:', 'curated:als_survival:UNC13A']])
    region = json.dumps([['amyotrophic lateral sclerosis', 'EFO_0000253', '19:17650000', 'PMID:1', 'GCST000001'],
                         ['ALS survival', 'EFO_0000253', '19:17641880', 'PMID:', 'curated:als_survival:UNC13A']])
    df = add_provenance(pd.DataFrame({'Lead_SNP_Matches_JSON': [lead, None], 'Region_Overlap_Matches_JSON': [region, None]}))
    assert df.loc[0, 'Lead_SNP_Match_Sources'] == 'curated:als_survival'
    assert df.loc[0, 'Region_Overlap_Sources'] == 'curated:als_survival;gwas_catalog'
    assert df.loc[0, 'Region_Overlap_Curated_Loci'] == 'UNC13A'
    assert bool(df.loc[0, 'Known_From_Curated']) and bool(df.loc[0, 'Known_From_GWAS_Catalog'])
    assert not bool(df.loc[1, 'Known_From_Curated']) and df.loc[1, 'Region_Overlap_Sources'] == ''
