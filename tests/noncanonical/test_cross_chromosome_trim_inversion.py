"""A middle segment trimmed at both read ends can invert; the read keeps its untrimmed structure.

Found on ONT-AML SRR40027965 (bam_uf): pysam refused genome.fetch(start 210638822 > stop 210638774) in
_duplicated_near_partner, because both joints of a three-segment read trimmed the same single exon.
"""
import copy

from altanalyze3.components.bam.isoform_structure_extract import (
    _restore_if_inverted, _segment_junction, _trim_to_junction)


def _segments():
    a = dict(chrom='chr1', strand='+', exons=[(100, 200)], qstart=0, qend=100)
    b = dict(chrom='chr2', strand='+', exons=[(1000, 1030)], qstart=80, qend=140)
    c = dict(chrom='chr3', strand='+', exons=[(5000, 5100)], qstart=115, qend=220)
    return [a, b, c]


def _trim(segments, exon_coordinates):
    untrimmed = [list(s['exons']) for s in segments]
    junctions = [_segment_junction(x, y, exon_coordinates) for x, y in zip(segments[:-1], segments[1:])]
    for (x, y), junction in zip(zip(segments[:-1], segments[1:]), junctions):
        _trim_to_junction(x, y, junction)
    return untrimmed, junctions


def test_double_trim_inverts_the_middle_exon_and_is_restored():
    segments = _segments()
    # An annotated acceptor at chr3:5005 makes the b|c joint take shift 20 of its 25-nt overlap.
    untrimmed, junctions = _trim(segments, {('chr3', 5005, '+', 1): 'E1.1'})
    assert junctions[0]['acceptor'] == 1020 and junctions[1]['donor'] == 1010
    assert segments[1]['exons'] == [(1020, 1010)]  # the exon ends before it starts
    assert _restore_if_inverted(segments, untrimmed) is True
    assert [s['exons'] for s in segments] == untrimmed


def test_ordinary_trim_is_unchanged():
    segments = _segments()
    untrimmed, _ = _trim(segments, {})
    trimmed = copy.deepcopy([s['exons'] for s in segments])
    assert all(start <= end for exons in trimmed for start, end in exons)
    assert _restore_if_inverted(segments, untrimmed) is False
    assert [s['exons'] for s in segments] == trimmed
