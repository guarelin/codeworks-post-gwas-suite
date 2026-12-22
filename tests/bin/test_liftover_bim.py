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
                 'minus_strand_complemented': 1, 'ids_rewritten': 0, 'collisions_dropped': 0, 'kept': 3}


def test_positional_ids_are_rewritten_in_the_new_build():
    bim = pd.DataFrame([['22', '22:100:A:G', 0, 100, 'A', 'G'], ['22', 'chr22:200:A:C', 0, 200, 'A', 'C'],
                        ['22', 'rs5', 0, 300, 'C', 'T']], columns=BIM_COLS)
    lo = lifted([['chr22', 999, 1000, '0', 0, '+'], ['chr22', 1999, 2000, '1', 0, '-'], ['chr22', 2999, 3000, '2', 0, '+']])
    out, c = apply_bim_liftover(bim, lo)
    assert out['id'].tolist() == ['22:1000:A:G', 'chr22:2000:T:G', 'rs5'] and c['ids_rewritten'] == 2


def test_refuses_to_overwrite_its_input(tmp_path):
    import subprocess
    src = tmp_path / 'p.bim'
    src.write_text('22\tv1\t0\t100\tA\tG\n')
    (tmp_path / 'in').mkdir()
    (tmp_path / 'in' / 'p.bim').symlink_to(src)
    script = os.path.join(os.path.dirname(__file__), '..', '..', 'bin', 'liftover_bim.py')
    r = subprocess.run([sys.executable, script, '--bim', 'in/p.bim', '--chain', 'x', '--out', 'in/p.bim',
                        '--report', 'r.json'], cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode != 0 and 'refusing' in r.stderr
    assert src.read_text() == '22\tv1\t0\t100\tA\tG\n'


def test_collisions_after_liftover_are_all_dropped():
    # two hg19 indels that land on the same hg38 position with the same alleles (seen on chr8 in 1000G)
    bim = pd.DataFrame([['8', '8:100:AAC:A', 0, 100, 'A', 'AAC'], ['8', '8:150:A:G', 0, 150, 'A', 'G'],
                        ['8', '8:200:AAC:A', 0, 200, 'A', 'AAC'], ['8', '8:300:C:T', 0, 300, 'C', 'T']], columns=BIM_COLS)
    lo = lifted([['chr8', 999, 1000, '0', 0, '+'], ['chr8', 1099, 1100, '1', 0, '+'],
                 ['chr8', 999, 1000, '2', 0, '+'], ['chr8', 2999, 3000, '3', 0, '+']])
    out, c = apply_bim_liftover(bim, lo)
    assert c['collisions_dropped'] == 2 and c['kept'] == 1
    assert out['id'].tolist()[3] == '8:3000:C:T' and out['id'].str.startswith('liftover_dropped_').sum() == 3
    assert not out.loc[~out['id'].str.startswith('liftover_dropped_'), 'id'].duplicated().any()


def test_chromosome_blocks_and_offset(tmp_path):
    from liftover_bim import chromosome_blocks
    f = tmp_path / 'p.bim'
    f.write_text(''.join('%s\tv%d\t0\t%d\tA\tG\n' % (c, i, 100 + i) for i, c in enumerate(['1'] * 5 + ['2'] * 3 + ['3'] * 4)))
    blocks = list(chromosome_blocks(str(f), chunksize=2))
    assert [b['chr'].iloc[0] for b in blocks] == ['1', '2', '3'] and [len(b) for b in blocks] == [5, 3, 4]
    bim = pd.DataFrame([['2', 'x', 0, 100, 'A', 'G']], columns=BIM_COLS)
    out, c = apply_bim_liftover(bim, lifted([]), offset=5)
    assert out['id'].tolist() == ['liftover_dropped_5']      # global row number, unique across blocks
