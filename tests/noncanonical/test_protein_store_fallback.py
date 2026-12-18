"""stage_protein must fall back to the read-GFF scan for exemplars its structure store does not hold.

ONT-AML uf v11 cohort (2026-12-06): every trans-splicing sample wrote an empty structure_coords.sqlite,
because gff_process writes no store record for a cross-chromosome molecule
(process_cross_chromosome_isoform). stage_protein took the store whenever the file existed and ended
that branch with an unconditional `continue`, so the read-GFF scan never ran: combined.gff.gz had 0 lines
for 1,205,601 novel exemplars and no protein was predicted.

translate_combined is replaced by a stub, so the test needs no genome; the contract under test is the
content of combined.gff.gz.
"""
import gzip

import pytest

from altanalyze3.components.bam import coord_store
from altanalyze3.components.long_read.isoform_collapse import pipeline as P

ATTR = 'gene_id "GENEA";transcript_id "molA";'
CROSS = (f'chr22\tbam\ttranscript\t1000\t1099\t.\t+\t.\t{ATTR}\n'
         f'chr22\tbam\texon\t1000\t1099\t.\t+\t.\t{ATTR}segment "1";\n'
         f'chr9\tbam\texon\t5000\t5199\t.\t+\t.\t{ATTR}segment "2";\n')
OTHER = ('chr1\tbam\texon\t10\t20\t.\t+\t.\tgene_id "GENEZ";transcript_id "molZ";\n')


def _sample(tmp_path, store_rows):
    sample_dir = tmp_path / 'S1'
    (sample_dir / 'gff-output').mkdir(parents=True)
    gff = sample_dir / 'S1.gff.gz'
    with gzip.open(gff, 'wt') as h:
        h.write(CROSS + OTHER)
    writer = coord_store.StructCoordWriter(sample_dir / 'gff-output' / 'structure_coords.sqlite')
    for row in store_rows:
        writer.add(*row)
    writer.close()
    return {'S1': str(gff)}


def _run(tmp_path, monkeypatch, store_rows, canonical=False):
    monkeypatch.setattr(P, 'translate_combined', lambda *a, **k: None)
    gene_results = {'GENEA': {'exemplar_total': ['molA.S1'], 'exemplar_known': {},
                              'struct2exemplar': {'STRUCT_A': 'molA.S1'},
                              'exemplar_sample': {'molA.S1': 'S1'}}}
    kept = {'GENEA': {'STRUCT_A': 'molA.S1'}}
    outdir = tmp_path / 'gff-output'
    logs = []
    combined, _ = P.stage_protein(gene_results, kept, _sample(tmp_path, store_rows), str(outdir),
                                  genome_fasta=None, log=logs.append, canonical_transcript_ids=canonical)
    with gzip.open(combined, 'rt') as h:
        return h.read().splitlines(), logs


def test_empty_store_falls_back_to_gff_scan(tmp_path, monkeypatch):
    lines, logs = _run(tmp_path, monkeypatch, store_rows=[])
    assert lines == CROSS.rstrip('\n').split('\n')
    assert any('0 via coord store, 3 via GFF scan' in m for m in logs)


def test_store_hit_is_unchanged_and_not_duplicated(tmp_path, monkeypatch):
    lines, logs = _run(tmp_path, monkeypatch,
                       store_rows=[('GENEA', 'STRUCT_A', 'chr22', '+', 'bam', [(1000, 1099)])])
    expected = coord_store.format_records('chr22', 'bam', '+', [(1000, 1099)],
                                          coord_store._build_info('GENEA', 'molA')).rstrip('\n').split('\n')
    assert lines == expected
    assert any('1 via coord store, 0 via GFF scan' in m for m in logs)


def test_canonical_ids_stamped_on_scanned_records(tmp_path, monkeypatch):
    lines, _ = _run(tmp_path, monkeypatch, store_rows=[], canonical=True)
    assert len(lines) == 3
    assert all('transcript_id "molA.S1"' in line for line in lines)
    assert not any('transcript_id "molA";' in line for line in lines)


def test_nothing_written_for_novel_exemplars_is_an_error(tmp_path, monkeypatch):
    monkeypatch.setattr(P, 'translate_combined', lambda *a, **k: None)
    gene_results = {'GENEA': {'exemplar_total': ['molQ.S1'], 'exemplar_known': {},
                              'struct2exemplar': {'STRUCT_Q': 'molQ.S1'},
                              'exemplar_sample': {'molQ.S1': 'S1'}}}
    with pytest.raises(ValueError, match='combined.gff.gz is empty for 1 novel exemplars'):
        P.stage_protein(gene_results, {'GENEA': {'STRUCT_Q': 'molQ.S1'}}, _sample(tmp_path, []),
                        str(tmp_path / 'gff-output'), genome_fasta=None, log=lambda m: None)
