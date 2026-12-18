"""pytest for the HARMONIZE helpers in bin/. Run from the repo root: pytest tests/bin"""
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'bin'))

from liftover_sumstats import apply_liftover, to_bed6  # noqa: E402
from qc_sumstats import lambda_gc, qc  # noqa: E402
from sumstats_utils import complement, normalize_chrom  # noqa: E402
from to_gwas_ssf import convert  # noqa: E402


def ssf(rows):
    cols = ['chromosome', 'base_pair_location', 'effect_allele', 'other_allele', 'beta',
            'standard_error', 'effect_allele_frequency', 'p_value', 'variant_id', 'n']
    return pd.DataFrame(rows, columns=cols)


def test_normalize_chrom():
    s = pd.Series(['chr1', '23', 'X', 'chrM', 24, 'Chr22'])
    assert normalize_chrom(s).tolist() == ['1', 'X', 'X', 'MT', 'Y', '22']


def test_complement_keeps_order():
    assert complement(pd.Series(['A', 'AC', 'T'])).tolist() == ['T', 'TG', 'A']


def test_jck_cox_effect_allele_is_fourth_field(tmp_path):
    f = tmp_path / 'result.txt'
    f.write_text('x\n19:17752689:T:C:0.12:0.03:1e-5\n')
    df = convert(str(f), 'jck_cox', n=4000)
    r = df.iloc[0]
    assert (r.effect_allele, r.other_allele) == ('C', 'T')
    assert r.variant_id == '19:17752689:T:C' and r.n == 4000 and np.isnan(r.effect_allele_frequency)


def test_saige_effect_is_allele2(tmp_path):
    f = tmp_path / 'saige.txt'
    f.write_text('CHR POS MarkerID Allele1 Allele2 AC_Allele2 AF_Allele2 MissingRate BETA SE Tstat var p.value N\n'
                 'chr22 100 22:100:A:G A G 10 0.2 0 0.5 0.1 1 1 0.01 500\n')
    r = convert(str(f), 'saige').iloc[0]
    assert (r.chromosome, r.effect_allele, r.other_allele, r.effect_allele_frequency, r.n) == ('22', 'G', 'A', 0.2, 500)


def test_wtcoxg_not_implemented(tmp_path):
    with pytest.raises(SystemExit):
        convert(str(tmp_path / 'x'), 'wtcoxg')


def test_bed6_is_zero_based_half_open():
    bed = to_bed6(ssf([['22', 100, 'A', 'G', 0, 1, 0.5, 0.5, 'x', 10]]))
    assert (bed.start[0], bed.end[0], bed.strand[0]) == (99, 100, '+')


def test_apply_liftover_plus_minus_unmapped_moved():
    df = ssf([
        ['22', 100, 'A', 'G', 0.1, 0.1, 0.3, 0.5, '22:100:G:A', 10],     # plus strand
        ['22', 200, 'A', 'C', 0.1, 0.1, 0.3, 0.5, 'rs1', 10],            # minus strand
        ['22', 300, 'A', 'G', 0.1, 0.1, 0.3, 0.5, 'rs2', 10],            # unmapped
        ['22', 400, 'A', 'G', 0.1, 0.1, 0.3, 0.5, 'rs3', 10],            # lands on chr21
        ['22', 500, 'A', 'G', 0.1, 0.1, 0.3, 0.5, 'rs4', 10],            # lands on an alt contig
    ])
    lifted = pd.DataFrame([
        ['chr22', 1099, 1100, '0', 0, '+'],
        ['chr22', 5199, 5200, '1', 0, '-'],
        ['chr21', 9399, 9400, '3', 0, '+'],
        ['chr22_KI270879v1_alt', 10, 11, '4', 0, '+'],
    ], columns=['chrom', 'start', 'end', 'name', 'score', 'strand'])
    out, counts = apply_liftover(df, lifted)
    assert counts == {'input': 5, 'unmapped': 1, 'non_primary_contig': 1, 'chromosome_changed': 1,
                      'minus_strand_complemented': 1, 'collisions_dropped': 0, 'output': 2}
    plus, minus = out.iloc[0], out.iloc[1]
    assert (plus.base_pair_location, plus.variant_id, plus.effect_allele) == (1100, '22:1100:G:A', 'A')
    assert (minus.base_pair_location, minus.effect_allele, minus.other_allele) == (5200, 'T', 'G')
    assert minus.beta == 0.1  # beta follows the (complemented) effect allele unchanged


def test_apply_liftover_drops_collisions():
    df = ssf([['22', 100, 'A', 'G', 0, 1, 0.5, 0.5, 'a', 10], ['22', 101, 'A', 'G', 0, 1, 0.5, 0.5, 'b', 10]])
    lifted = pd.DataFrame([['chr22', 9, 10, '0', 0, '+'], ['chr22', 9, 10, '1', 0, '+']],
                          columns=['chrom', 'start', 'end', 'name', 'score', 'strand'])
    out, counts = apply_liftover(df, lifted)
    assert counts['collisions_dropped'] == 2 and len(out) == 0


def test_qc_drops_and_counts():
    df = ssf([
        ['1', 10, 'A', 'G', 0.1, 0.1, 0.2, 0.01, 'ok', 10],
        ['1', 11, 'A', 'G', 0.1, 0.0, 0.2, 0.01, 'se0', 10],
        ['1', 12, 'A', 'A', 0.1, 0.1, 0.2, 0.01, 'same', 10],
        ['1', 13, 'A', 'G', 0.1, 0.1, 0.2, 1.5, 'p', 10],
        ['6_alt', 14, 'A', 'G', 0.1, 0.1, 0.2, 0.01, 'alt', 10],
        ['1', 15, 'A', 'G', 0.1, 0.1, 0.2, 0.01, 'dup', 10],
        ['1', 15, 'A', 'G', 0.1, 0.1, 0.2, 0.02, 'dup', 10],
    ])
    out, c = qc(df)
    assert out.variant_id.tolist() == ['ok']
    assert (c['se_not_positive'], c['bad_alleles'], c['p_out_of_range'], c['non_primary_chromosome'],
            c['duplicates_dropped']) == (1, 1, 1, 1, 2)


def test_lambda_gc_null_is_about_one():
    rng = np.random.default_rng(0)
    assert abs(lambda_gc(rng.uniform(size=200000)) - 1) < 0.02


def test_saige_family_ssf_sample_size_columns(tmp_path):
    f = tmp_path / 'als.saige.gz'
    pd.DataFrame({'phenotype': ['event'], 'chromosome': ['19'], 'base_pair_location': [17752689],
                  'variant_id': ['chr19:17752689:A:C'], 'other_allele': ['A'], 'effect_allele': ['C'],
                  'effect_allele_frequency': [0.37], 'beta': [0.0986], 'standard_error': [0.0243],
                  'p_value': [5.08e-05], 'N': [4477], 'N_event': [3748], 'N_censor': [729]}
                 ).to_csv(f, sep='\t', index=False, compression='gzip')
    r = convert(str(f), 'gwas-ssf').iloc[0]
    assert (r.n, r.n_events, r.n_censored, r.effect_allele) == (4477, 3748, 729, 'C')
