"""pytest for the MAGMA helpers in bin/."""
import json
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'bin'))

from gmt_to_magma import convert  # noqa: E402
from magma_pvals import match  # noqa: E402
from magma_summarise import genes_table, sets_table  # noqa: E402


def test_match_by_position_and_allele_pair_uses_panel_ids():
    ss = pd.DataFrame({'chromosome': ['1'] * 4, 'base_pair_location': [100, 200, 300, 400],
                       'effect_allele': ['G', 'A', 'A', 'C'], 'other_allele': ['A', 'C', 'G', 'T'],
                       'p_value': [0.1, 0.2, 0.3, 0.4], 'n': [1000] * 4, 'n_events': [800] * 4})
    bim = pd.DataFrame({'chr': ['1'] * 5, 'id': ['1:100:A:G', '1:200:A:T', '1:300:A:G', '1:300:G:A', '1:400:C:T'],
                        'cm': 0, 'pos': [100, 200, 300, 300, 400], 'a1': ['A', 'A', 'A', 'G', 'C'], 'a2': ['G', 'T', 'G', 'A', 'T']})
    out, c = match(ss, bim, 'n_events')
    # 100 matches (flipped), 200 allele mismatch, 300 ambiguous duplicate in the panel, 400 matches
    assert out['SNP'].tolist() == ['1:100:A:G', '1:400:C:T'] and out['N'].tolist() == [800, 800]
    assert c['matched'] == 2 and c['n_column'] == 'n_events'


def test_gmt_conversion_keeps_entrez_ids():
    sets, kept, dropped = convert(['HALLMARK_X\thttp://x\t5\t12\tABC\n', 'EMPTY\tdesc\tFOO\n', 'bad\n'])
    assert sets == ['HALLMARK_X 5 12'] and kept == 2 and dropped == 2


def test_summaries(tmp_path):
    (tmp_path / 'g.genes.out').write_text('GENE CHR START STOP NSNPS NPARAM N ZSTAT P\n'
                                          '10 1 1 2 5 2 100 4.5 1e-7\n20 1 3 4 5 2 100 1.0 0.2\n')
    (tmp_path / 'gene.loc').write_text('10\t1\t1\t2\t+\tGENEA\n20\t1\t3\t4\t-\tGENEB\n')
    g, thr = genes_table(str(tmp_path / 'g.genes.out'), str(tmp_path / 'gene.loc'), 'A')
    assert g['SYMBOL'].tolist() == ['GENEA', 'GENEB'] and g['BONFERRONI_SIG'].tolist() == [True, False] and thr == 0.025
    gsa = tmp_path / 'hallmark.gsa.out'
    gsa.write_text('# MEAN_SAMPLE_SIZE = 100\nVARIABLE TYPE NGENES BETA BETA_STD SE P FULL_NAME\n'
                   'SET_A SET 10 0.5 0.1 0.1 1e-6 HALLMARK_A\nSET_B SET 12 0.1 0.01 0.1 0.5 HALLMARK_B\n')
    s, sthr = sets_table([str(gsa)], 'A')
    assert s['COLLECTION'].unique().tolist() == ['hallmark'] and s['BONFERRONI_SIG_ALL_SETS'].tolist() == [True, False]
