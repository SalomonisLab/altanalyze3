"""report_stream.dinucleotides at contig ends (uf cohort aggregate, 2026-12-03: an acceptor at
position 1 made pysam raise 'start out of range (-2)' and stopped the trans-splicing report).

The function is taken from report_stream.py by ast, because the module runs its report on import.
Interior positions must equal the pre-change expressions exactly; windows that run past either end
of a contig must return '' (undefined), the value the function already gives for an unknown contig.
"""
import ast
import random
from pathlib import Path

import pysam
import pytest

SRC = Path(__file__).resolve().parents[2] / 'altanalyze3/components/long_read/noncanonical/xchr/report_stream.py'
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')


def _load(fasta):
    tree = ast.parse(SRC.read_text())
    fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == 'dinucleotides')
    names = set(fasta.references)
    ns = dict(fasta=fasta, names=names, comp=COMP,
              fa_name=lambda c: (c[3:] if c.startswith('chr') else c) if (c[3:] if c.startswith('chr') else c) in names
              else ('MT' if c in ('chrM', 'M') else c))
    exec(compile(ast.Module(body=[fn], type_ignores=[]), str(SRC), 'exec'), ns)
    return ns['dinucleotides']


def _before(fasta, c, strand, pos, kind):
    if kind == 'donor':
        s = fasta.fetch(c, pos, pos + 2) if strand == '+' else fasta.fetch(c, pos - 3, pos - 1).translate(COMP)[::-1]
    else:
        s = fasta.fetch(c, pos - 3, pos - 1) if strand == '+' else fasta.fetch(c, pos, pos + 2).translate(COMP)[::-1]
    return s.upper()


@pytest.fixture()
def genome(tmp_path):
    rng = random.Random(7)
    seqs = {'1': ''.join(rng.choice('ACGTacgtN') for _ in range(500)), '2': 'GTacAG' * 20}
    path = tmp_path / 'g.fa'
    path.write_text(''.join(f'>{k}\n{v}\n' for k, v in seqs.items()))
    pysam.faidx(str(path))
    fasta = pysam.FastaFile(str(path))
    yield fasta, seqs
    fasta.close()


def test_interior_positions_equal_the_previous_expressions(genome):
    fasta, seqs = genome
    din = _load(fasta)
    checked = 0
    for c, seq in seqs.items():
        for pos in range(3, len(seq) - 1):
            for strand in '+-':
                for kind in ('donor', 'acceptor'):
                    assert din('chr' + c, strand, pos, kind) == _before(fasta, c, strand, pos, kind)
                    checked += 1
    assert checked == 4 * ((500 - 4) + (120 - 4))


@pytest.mark.parametrize('strand,kind', [('+', 'acceptor'), ('-', 'donor')])
@pytest.mark.parametrize('pos', [0, 1, 2])
def test_upstream_window_before_contig_start_is_undefined(genome, strand, kind, pos):
    fasta, _ = genome
    assert _load(fasta)('chr1', strand, pos, kind) == ''


@pytest.mark.parametrize('strand,kind', [('+', 'donor'), ('-', 'acceptor')])
@pytest.mark.parametrize('offset', [1, 0, -5])
def test_downstream_window_past_contig_end_is_undefined(genome, strand, kind, offset):
    fasta, seqs = genome
    pos = len(seqs['2']) - offset
    assert _load(fasta)('chr2', strand, pos, kind) == ''


def test_last_full_window_is_kept(genome):
    fasta, seqs = genome
    din = _load(fasta)
    pos = len(seqs['2']) - 2
    assert din('chr2', '+', pos, 'donor') == seqs['2'][pos:pos + 2].upper()
    assert din('chr1', '+', 3, 'acceptor') == seqs['1'][0:2].upper()
