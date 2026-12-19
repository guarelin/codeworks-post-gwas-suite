"""pytest for the LDSC helpers in bin/. Run from the repo root: pytest tests/bin"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'bin'))

from ldsc_h2_summary import liability_multiplier, parse_log, summarise  # noqa: E402
from ldsc_merge_ref import merge  # noqa: E402
from ldsc_prep_sumstats import prep  # noqa: E402

LOG = """Using two-step estimator with cutoff at 30.
Reading regression weight LD Score from w...
After merging with reference panel LD, 9000 SNPs remain.
After merging with regression SNP LD, 8800 SNPs remain.
Total Observed scale h2: 0.2944 (0.0412)
Lambda GC: 1.2011
Mean Chi^2: 1.4123
Intercept: 1.0123 (0.0081)
Ratio: 0.0298 (0.0197)
"""


def ssf(rows):
    return pd.DataFrame(rows, columns=['chromosome', 'base_pair_location', 'effect_allele', 'other_allele', 'beta',
                                       'standard_error', 'effect_allele_frequency', 'p_value', 'variant_id', 'n'])


def test_parse_log():
    r = parse_log(LOG)
    assert (r['h2_obs'], r['h2_obs_se'], r['intercept'], r['ratio_se'], r['n_snps']) == (0.2944, 0.0412, 1.0123, 0.0197, 8800)


def test_parse_log_ratio_below_zero():
    r = parse_log(LOG.replace('Ratio: 0.0298 (0.0197)', 'Ratio < 0 (usually indicates GC correction).'))
    assert np.isnan(r['ratio']) and np.isnan(r['ratio_se'])


def test_liability_multiplier_known_value():
    # K = P = 0.5: K^2(1-K)^2 / (P(1-P) phi(0)^2) = 0.0625 / (0.25 * 0.15915) = 1.5708 (pi/2)
    assert abs(liability_multiplier(0.5, 0.5) - np.pi / 2) < 1e-4
    assert np.isnan(liability_multiplier(np.nan, 0.5))


def test_summarise_scales(tmp_path):
    for a in ['bin', 'surv']:
        (tmp_path / f'{a}.ldsc_h2.log').write_text(LOG)
    meta = pd.DataFrame({'analysis': ['bin', 'surv'], 'trait_type': ['binary', 'survival'], 'ancestry': ['EUR', 'EUR'],
                         'pop_prev': ['0.5', np.nan], 'n_cases': ['500', np.nan], 'n_controls': ['500', np.nan]})
    out = summarise(meta, [str(tmp_path / 'bin.ldsc_h2.log'), str(tmp_path / 'surv.ldsc_h2.log')]).set_index('analysis')
    assert abs(out.loc['bin', 'h2_liability'] - 0.2944 * np.pi / 2) < 1e-3
    assert np.isnan(out.loc['surv', 'h2_liability']) and 'survival' in out.loc['surv', 'scale_note']


def test_merge_ref_drops_duplicates_and_sex_chroms():
    a = pd.DataFrame({'CHR': [1, 1, 1], 'SNP': ['a', 'b', 'c'], 'BP': [30, 10, 10], 'A1': ['A', 'C', 'C'],
                      'A2': ['G', 'T', 'T'], 'base': [1.0, 2.0, 3.0]})
    b = pd.DataFrame({'CHR': ['X'], 'SNP': ['x'], 'BP': [5], 'A1': ['A'], 'A2': ['G'], 'base': [1.0]})
    df, n_dup = merge([a, b])
    assert df['SNP'].tolist() == ['a'] and n_dup == 2


def test_prep_matches_reference_by_position_and_alleles():
    ss = ssf([
        ['1', 100, 'A', 'G', 0.2, 0.1, 0.3, 0.05, 'v1', 1000],    # kept, alleles flipped vs reference
        ['1', 200, 'A', 'T', 0.2, 0.1, 0.3, 0.05, 'v2', 1000],    # palindromic
        ['1', 300, 'A', 'C', 0.2, 0.1, 0.3, 0.05, 'v3', 1000],    # allele mismatch with reference (A/G)
        ['1', 400, 'AT', 'A', 0.2, 0.1, 0.3, 0.05, 'v4', 1000],   # indel
        ['1', 500, 'C', 'T', 0.2, 0.1, 0.3, 0.05, 'v5', 1000],    # not in reference
        ['X', 600, 'C', 'T', 0.2, 0.1, 0.3, 0.05, 'v6', 1000],    # non-autosomal
        ['1', 700, 'C', 'T', 0.2, np.nan, 0.3, 0.05, 'v7', 1000], # no Z
    ])
    ref = pd.DataFrame({'CHR': [1, 1, 1], 'SNP': ['rs1', 'rs3', 'rs7'], 'BP': [100, 300, 700],
                        'A1': ['G', 'A', 'C'], 'A2': ['A', 'G', 'T']})
    out, c = prep(ss, ref)
    assert out.to_dict('records') == [{'SNP': 'rs1', 'CHR': 1, 'BP': 100, 'A1': 'A', 'A2': 'G', 'Z': 2.0, 'N': 1000}]
    assert (c['palindromic'], c['allele_mismatch_with_reference'], c['not_snv'], c['non_autosomal'],
            c['missing_z_or_n'], c['output']) == (1, 1, 1, 1, 1, 1)


def test_prep_reference_without_alleles_uses_position():
    ss = ssf([['1', 100, 'A', 'G', 0.2, 0.1, 0.3, 0.05, 'v1', 1000]])
    ref = pd.DataFrame({'CHR': [1], 'SNP': ['rs1'], 'BP': [100]})
    out, c = prep(ss, ref)
    assert out['SNP'].tolist() == ['rs1'] and c['output'] == 1


RG_LOG = """Genetic Correlation: 0.4876 (0.1412)
Z-score: 3.4532

Summary of Genetic Correlation Results
                  p1                  p2     rg     se      z         p  h2_obs  h2_obs_se  h2_int  h2_int_se  gcov_int  gcov_int_se
ss/a.ldsc.parquet ss/b.ldsc.parquet 0.4876 0.1412 3.4532 0.000554  0.1991     0.0432  1.0625     0.0763   -0.0123       0.0501
ss/a.ldsc.parquet ss/c.ldsc.parquet     NA     NA     NA        NA  0.0100     0.0500  1.0000     0.0100        NA           NA

Analysis finished at Fri Dec 18 14:00:00 2026
"""


def test_parse_rg_log_and_summarise(tmp_path):
    from ldsc_rg_summary import parse_rg_log, summarise
    df = parse_rg_log(RG_LOG)
    assert df[['p1', 'p2']].values.tolist() == [['a', 'b'], ['a', 'c']]
    assert (df.loc[0, 'rg'], df.loc[0, 'gcov_int']) == (0.4876, -0.0123) and np.isnan(df.loc[1, 'rg'])
    (tmp_path / 'a.ldsc_rg.log').write_text(RG_LOG)
    meta = pd.DataFrame({'analysis': ['a', 'b', 'c'], 'ancestry': ['EUR'] * 3})
    out = summarise([str(tmp_path / 'a.ldsc_rg.log')], meta)
    assert out.columns[:3].tolist() == ['p1', 'p2', 'ancestry'] and out['ancestry'].tolist() == ['EUR', 'EUR']


def test_prep_uses_n_events_for_survival_and_falls_back():
    ss = ssf([['1', 100, 'A', 'G', 0.2, 0.1, 0.3, 0.05, 'v1', 1000]]).assign(n_events=800)
    ref = pd.DataFrame({'CHR': [1], 'SNP': ['rs1'], 'BP': [100]})
    out, c = prep(ss, ref, 'n_events')
    assert out['N'].tolist() == [800] and c['n_column'] == 'n_events'
    out, c = prep(ss.drop(columns='n_events'), ref, 'n_events')
    assert out['N'].tolist() == [1000] and 'n_column_fallback' in c


def test_hm3_extract_detects_coordinate_convention(tmp_path):
    from hm3_extract import choose, read_list
    bim = pd.DataFrame({'chr': ['22'] * 3, 'pos': [100, 200, 300], 'a1': ['A', 'C', 'G'], 'a2': ['G', 'T', 'A']})
    one_based = tmp_path / 'one.bed'      # position in the start column (PMBB polyfun fork's HapMap3 file)
    one_based.write_text('chr22\t100\t101\trs1\tA\tG\nchr22\t300\t301\trs3\tA\tG\n')
    ucsc = tmp_path / 'ucsc.bed'          # true 0-based start
    ucsc.write_text('chr22\t99\t100\trs1\tG\tA\nchr22\t199\t200\trs2\tC\tT\n')
    pos, used, counts = choose(read_list(str(one_based), '22'), bim)
    assert sorted(pos) == [100, 300] and used.startswith('1-based')
    pos, used, counts = choose(read_list(str(ucsc), '22'), bim)
    assert sorted(pos) == [100, 200] and used.startswith('0-based')
