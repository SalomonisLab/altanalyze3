"""Transient sources: download, extract and delete one BAM at a time.

1. The config pins the upstream md5 and never a BAM hash; only bulk, sharded, non-standard runs accept it.
2. Extraction measures the BAM and index hashes and binds them in every receipt.
3. After deletion, reruns and the cohort gate check the receipts; a BAM still on disk must match them.
4. Pinned (non-transient) sources keep the original checks.
"""
import json
from pathlib import Path

import pytest

from altanalyze3.components.long_read.noncanonical import pipeline as P
from altanalyze3.components.long_read.noncanonical.manifest import (
    TRANSIENT_SCOPE, check_transient_source, digest, load_config, receipt, receipt_source_hashes)

MD5 = '0123456789abcdef0123456789abcdef'


def _source(tmp_path, sid='S1', **extra):
    s = dict(source_id=sid, uid=sid, library=sid, group='g', reverse='FALSE', transient=True,
             bam=str(tmp_path / f'{sid}.bam'), index=str(tmp_path / f'{sid}.bam.bai'), input_md5=MD5)
    s.update(extra)
    return s


def _config(tmp_path, sources, modalities=('circrna', 'trans-splicing')):
    return {'output': str(tmp_path / 'out'), '_sha256': 'c' * 64, '_code_sha256': 'k' * 64,
            'modalities': list(modalities), 'sources': sources, 'bulk': True, 'ledger_shards': True,
            'exon_model': 'exons.txt', 'genome': 'genome.fa', 'reference': str(tmp_path / 'reference')}


def _write_bam(tmp_path, sid='S1', content=b'bam-bytes'):
    Path(tmp_path / f'{sid}.bam').write_bytes(content)
    Path(tmp_path / f'{sid}.bam.bai').write_bytes(b'index-' + content)


def _fake_detectors(monkeypatch):
    def run(cmd, log, config, cwd=None):
        prefix = Path(str(cmd[cmd.index('--output-prefix') + 1]))
        prefix.parent.mkdir(parents=True, exist_ok=True)
        Path(str(prefix) + '.table.tsv').write_text('status\tquery_name\n')
        if '--cross-chromosome-only' in cmd:
            Path(str(prefix) + '.cross_chromosome_stats.json').write_text('{}')
        Path(log).write_text('ok\n')
    monkeypatch.setattr(P, 'run_command', run)


def test_transient_source_entry_rules(tmp_path):
    check_transient_source(_source(tmp_path))
    with pytest.raises(ValueError, match='records its BAM hashes at extraction'):
        check_transient_source(_source(tmp_path, bam_sha256='a' * 64))
    with pytest.raises(ValueError, match='index path'):
        check_transient_source(_source(tmp_path, index=''))
    for bad in ('', 'xyz', MD5.upper(), MD5[:-1]):
        with pytest.raises(ValueError, match='input_md5'):
            check_transient_source(_source(tmp_path, input_md5=bad))


def _config_file(tmp_path, **overrides):
    config = dict(output=str(tmp_path / 'out'), modalities=['circrna', 'trans-splicing'], bulk=True,
                  ledger_shards=True, sources=[_source(tmp_path)])
    config.update(overrides)
    path = tmp_path / 'noncanonical.json'
    path.write_text(json.dumps(config))
    return path


@pytest.mark.parametrize('overrides', [dict(bulk=False), dict(ledger_shards=False), dict(ledger_shards=None),
                                        dict(modalities=['standard', 'circrna'])])
def test_transient_scope_is_refused_outside_bulk_sharded_nonstandard(tmp_path, overrides):
    with pytest.raises(ValueError, match='transient sources need'):
        load_config(_config_file(tmp_path, **overrides))
    assert TRANSIENT_SCOPE.startswith('transient sources need')


def test_absent_transient_bam_passes_source_checks(tmp_path):
    # Without references the loader stops at the first missing resource, after every source check passed.
    with pytest.raises(FileNotFoundError, match='Required'):
        load_config(_config_file(tmp_path))


def test_pinned_source_still_needs_its_bam(tmp_path):
    pinned = _source(tmp_path, transient=False)
    with pytest.raises(FileNotFoundError):
        load_config(_config_file(tmp_path, sources=[pinned]))


def test_extract_binds_measured_hashes_then_survives_deletion(tmp_path, monkeypatch):
    _fake_detectors(monkeypatch)
    source = _source(tmp_path)
    config = _config(tmp_path, [source])
    _write_bam(tmp_path)
    P.extract_source(config, source)
    paths = P.source_receipts(config, source, config['modalities'])
    inputs = [json.loads(p.read_text())['inputs'] for p in paths]
    assert inputs == [dict(bam=digest(source['bam']), index=digest(source['index']), input_md5=MD5)] * 2
    expected = receipt_source_hashes(paths)
    Path(source['bam']).unlink()
    Path(source['index']).unlink()
    P.extract_source(config, source)            # rerun after deletion: receipts only
    P.require_sources(config)                   # cohort gate without the BAM
    _write_bam(tmp_path)
    assert receipt_source_hashes(paths) == expected
    P.require_sources(config)                   # BAM back with the same bytes


def test_changed_bam_is_refused_against_its_receipts(tmp_path, monkeypatch):
    _fake_detectors(monkeypatch)
    source = _source(tmp_path)
    config = _config(tmp_path, [source])
    _write_bam(tmp_path)
    P.extract_source(config, source)
    _write_bam(tmp_path, content=b'other-bytes')
    with pytest.raises(ValueError, match='earlier receipts'):
        P.extract_source(config, source)
    with pytest.raises(ValueError, match='changed'):
        P.require_sources(config)


def test_partly_removed_source_and_missing_receipts_are_refused(tmp_path, monkeypatch):
    _fake_detectors(monkeypatch)
    source = _source(tmp_path)
    config = _config(tmp_path, [source])
    with pytest.raises(FileNotFoundError):
        P.extract_source(config, source)        # no BAM and no receipts
    _write_bam(tmp_path)
    P.extract_source(config, source)
    Path(source['index']).unlink()
    with pytest.raises(ValueError, match='partly removed'):
        P.require_sources(config)


def test_receipts_that_disagree_are_refused(tmp_path):
    source = _source(tmp_path)
    config = _config(tmp_path, [source])
    out = tmp_path / 'product.tsv'
    out.write_text('x\n')
    a, b = P.source_receipts(config, source, config['modalities'])
    for path, bam in ((a, 'a' * 64), (b, 'b' * 64)):
        path.parent.mkdir(parents=True, exist_ok=True)
        receipt(path, config, dict(bam=bam, index='i' * 64, input_md5=MD5), [out], status='COMPLETE')
    with pytest.raises(ValueError, match='disagree'):
        P.require_sources(config)
    receipt(b, config, dict(bam='a' * 64), [out], status='COMPLETE')
    with pytest.raises(ValueError, match='lacks the BAM and index hashes'):
        P.require_sources(config)


def test_pinned_source_checks_are_unchanged(tmp_path, monkeypatch):
    _fake_detectors(monkeypatch)
    _write_bam(tmp_path)
    source = _source(tmp_path, transient=False)
    del source['input_md5']
    source.update(bam_sha256=digest(source['bam']), index_sha256=digest(source['index']))
    config = _config(tmp_path, [source])
    P.extract_source(config, source)
    paths = P.source_receipts(config, source, config['modalities'])
    assert [json.loads(p.read_text())['inputs'] for p in paths] == [dict(bam=source['bam_sha256'])] * 2
    P.require_sources(config)
    _write_bam(tmp_path, content=b'other-bytes')
    with pytest.raises(ValueError, match='changed'):
        P.require_sources(config)
