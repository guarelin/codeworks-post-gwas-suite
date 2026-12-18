"""pytest for bin/liftover_bim.py (pure parts; liftOver itself runs in nf-test)."""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'bin'))

from liftover_bim import BIM_COLS, apply_bim_liftover, longest_nondecreasing  # noqa: E402


def test_longest_nondecreasing():
    assert longest_nondecreasing([1, 5, 2, 3, 3, 9, 4]) == [0, 2, 3, 4, 6]
    assert longest_nondecreasing([]) == []
    # one big jump ahead must not wipe out everything after it (a greedy filter would)
    assert longest_nondecreasing([1, 2, 100, 3, 4, 5, 6]) == [0, 1, 3, 4, 5, 6]


def lifted(rows):
    return pd.DataFrame(rows, columns=['chrom', 'start', 'end', 'name', 'score', 'strand'])


def test_apply_bim_liftover_keeps_rows_and_order():
    bim = pd.DataFrame([
        ['22', 'a', 0.1, 100, 'A', 'G'],   # + strand
        ['22', 'b', 0.2, 200, 'A', 'C'],   # - strand, inverted with c: one of b/c can stay sorted
        ['22', 'c', 0.3, 300, 'A', 'G'],   # - strand (on a tie the later variant is kept)
        ['22', 'd', 0.4, 400, 'A', 'G'],   # unmapped
        ['22', 'e', 0.5, 500, 'C', 'T'],   # moves to chr21
        ['22', 'f', 0.6, 600, 'G', 'T'],   # + strand, after the inversion
    ], columns=BIM_COLS)
    lo = lifted([['chr22', 999, 1000, '0', 0, '+'], ['chr22', 1999, 2000, '1', 0, '-'],
                 ['chr22', 1899, 1900, '2', 0, '-'], ['chr21', 50, 51, '4', 0, '+'],
                 ['chr22', 2999, 3000, '5', 0, '+']])
    out, c = apply_bim_liftover(bim, lo)
    assert len(out) == len(bim)                                   # same rows as the .bed
    assert out['pos'].is_monotonic_increasing                     # still sorted
    assert out['id'].tolist() == ['a', 'liftover_dropped_1', 'c', 'liftover_dropped_3', 'liftover_dropped_4', 'f']
    assert out.loc[2, ['pos', 'a1', 'a2']].tolist() == [1900, 'T', 'C']   # complemented
    assert out.loc[1, ['a1', 'a2']].tolist() == ['N', '.'] and out.loc[1, 'pos'] == 1000   # previous kept position
    assert (out['cm'] == 0).all()
    assert c == {'input': 6, 'unmapped': 1, 'chromosome_changed_or_non_primary': 1, 'dropped_out_of_order': 1,
                 'minus_strand_complemented': 1, 'kept': 3}
