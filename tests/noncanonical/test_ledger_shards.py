"""Bulk-scale ledger and standard fan-out reproduce the serial path exactly.

1. Streaming routing assigns every read as the per-read lookup did.
2. Per-source shards merged by merge_ledger give the serial exports, line for line.
3. The per-uid fan-out runs the same calls as the serial loop.
4. The linked integrated catalog cannot change compatibility files unnoticed.
"""
import gzip
import json
import random
import sqlite3
from pathlib import Path

import pytest

from altanalyze3.components.long_read.noncanonical import ledger as L
from altanalyze3.components.long_read.noncanonical import standard as S
from altanalyze3.components.long_read.noncanonical.manifest import receipt

LABELS = ['trans_splicing_candidate', 'gene_fusion_candidate', 'circrna_candidate', 'noncolinear_forward',
          'documented_fusion_pair_candidate', 'ptd_type_topology_unresolved', 'unresolved']
STATUSES = ['kept', 'filtered', 'observed']


def _serial_route(db):
    """The routing loop as it stood before streaming (reference implementation)."""
    for sid, q, feature in db.execute('SELECT source_id,query_name,legacy_feature FROM reads').fetchall():
        evidence = db.execute('SELECT label,status FROM support WHERE source_id=? AND query_name=?', (sid, q)).fetchall()
        labels = sorted({r[0] for r in evidence})
        eligible = any(label in ('trans_splicing_candidate', 'gene_fusion_candidate') and status == 'kept'
                       for label, status in evidence)
        action, reason = L.route(feature, labels, eligible)
        db.execute('INSERT INTO assignments VALUES(?,?,?,?,?,?)', (sid, q, feature, json.dumps(labels), action, reason))
    db.commit()


def _cohort(seed=7, sources=('SRR3', 'SRR1', 'SRR2'), reads=400, fusion=False):
    rng = random.Random(seed)
    rows = {'reads': [], 'segments': [], 'support': []}
    shared = [['chr1', '+', '+', str(i), str(i + 50)] for i in range(5)]  # same geometry -> same event across sources
    for sid in sources:
        for n in range(reads):
            q = f'read{n}' if n % 3 else f'm64/{n}/ccs\tx' if n % 7 == 0 else f'read{n:04d}'
            feature = '' if rng.random() < 0.4 else f'GENE{n % 17}:{sid}{n}'
            meta = json.dumps(dict(flag=0, cigar='10M5N20M', note='quote " and, comma'))
            rows['reads'].append((sid, q, f'{sid}.bulk', f'molecule/{n}', '', 1, feature,
                                  'native_eligible' if feature else 'not_native_eligible', meta))
            for idx in range(rng.choice((1, 1, 2))):
                rows['segments'].append((sid, q, idx, 'chr1', 100 + n, 200 + n, idx, 0 if idx == 0 else 2048, 60, '10M5N20M', ''))
            for k in range(rng.choice((0, 0, 0, 1, 2, 3))):
                label = rng.choice(LABELS); status = rng.choice(STATUSES)
                kind = 'trans-splicing' if 'trans' in label else 'circrna'
                if fusion and label == 'gene_fusion_candidate':
                    kind = 'oncofusion'
                geometry = rng.choice(shared) if rng.random() < 0.5 else ['chr2', '-', '-', str(rng.randrange(10 ** 6)), str(n)]
                eid = L.event_id(kind, geometry)
                rows['support'].append((eid, kind, json.dumps(geometry, sort_keys=True), sid, q, status, label, k,
                                        json.dumps({'k': k, 'text': 'a\tb "c"'}, sort_keys=True)))
    return rows


def _database(path, rows, sources):
    db = sqlite3.connect(path); L.initialize(db)
    for sid in sources:
        db.execute('INSERT INTO sources VALUES(?,?,?,?,?)', (sid, sid, sid, 'g', '{}'))
    db.executemany('INSERT INTO reads VALUES(?,?,?,?,?,?,?,?,?)', [r for r in rows['reads'] if r[0] in sources])
    db.executemany('INSERT INTO segments VALUES(?,?,?,?,?,?,?,?,?,?,?)', [r for r in rows['segments'] if r[0] in sources])
    for eid, kind, geometry, sid, q, status, label, index, evidence in rows['support']:
        if sid not in sources:
            continue
        db.execute('INSERT OR IGNORE INTO events VALUES(?,?,?)', (eid, kind, geometry))
        db.execute('INSERT INTO support VALUES(?,?,?,?,?,?,?)', (eid, sid, q, status, label, index, evidence))
    db.commit()
    return db


def _text(path):
    with gzip.open(path, 'rb') as handle:
        return handle.read()


def test_streaming_routing_equals_per_read_lookup(tmp_path):
    rows = _cohort()
    sources = ('SRR3', 'SRR1', 'SRR2')
    old = _database(tmp_path / 'old.sqlite', rows, sources); _serial_route(old)
    new = _database(tmp_path / 'new.sqlite', rows, sources); routed = L._route_all(new, batch=37)
    sql = 'SELECT * FROM assignments ORDER BY source_id,query_name'
    expected = old.execute(sql).fetchall()
    assert routed == len(expected) == 1200
    assert new.execute(sql).fetchall() == expected
    actions = {r[4] for r in expected}
    assert {'reallocate', 'retain_with_labels', 'retain_standard', 'retain_unassigned'} <= actions


def test_merged_shards_equal_serial_exports(tmp_path):
    rows = _cohort(seed=11)
    sources = ('SRR3', 'SRR1', 'SRR2')
    serial_root = tmp_path / 'serial'; (serial_root / 'reconciliation').mkdir(parents=True)
    db = _database(tmp_path / 'serial.sqlite', rows, sources); L._route_all(db)
    for name, sql in L.EXPORTS:
        L.export_query(db, serial_root / 'reconciliation' / name, sql)
    serial_summary = L._db_summary(db, len(sources), 0)

    root = tmp_path / 'sharded'
    config = dict(output=str(root), _sha256='c' * 64, _code_sha256='d' * 64, ledger_shards=True,
                  sources=[dict(source_id=s) for s in sources])
    for sid in sources:
        shard = root / 'reconciliation/shards' / sid; shard.mkdir(parents=True)
        part = _database(tmp_path / f'{sid}.sqlite', rows, (sid,)); L._route_all(part)
        L.write_tsv(shard / 'count_deltas.tsv', L.DELTA_FIELDS, [])
        L.export_shard(part, shard)
        L.atomic_json(shard / 'SUMMARY.json', L._db_summary(part, 1, 0))
        receipt(shard / 'COMPLETE.json', config, {}, [p for p in shard.iterdir() if p.is_file()], status='COMPLETE')
    merged = L.merge_ledger(config)
    for name, _ in L.EXPORTS:
        assert _text(root / 'reconciliation' / name) == _text(serial_root / 'reconciliation' / name), name
    for name in L.CONCATENATED:  # byte copy: one header member, then one row member per shard
        assert _members(root / 'reconciliation' / name) == 1 + len(sources), name
    assert merged == json.loads(json.dumps(serial_summary))
    assert (root / 'reconciliation/COMPLETE.json').exists()


def _members(path):
    data = Path(path).read_bytes(); count = 0
    while data:
        member = __import__('zlib').decompressobj(31); member.decompress(data); data = member.unused_data; count += 1
    return count


@pytest.mark.parametrize('populated', [True, False])
def test_member_export_equals_export_query(tmp_path, populated):
    if populated:
        db = _database(tmp_path / 'x.sqlite', _cohort(seed=3), ('SRR1', 'SRR2')); L._route_all(db)
    else:  # a source with zero rows still yields a header member and an empty row member
        db = sqlite3.connect(':memory:'); L.initialize(db)
    for name, sql in L.EXPORTS:
        L.export_query(db, tmp_path / 'a.gz', sql)
        offset = L.export_query_members(db, tmp_path / 'b.gz', sql)
        expected = _text(tmp_path / 'a.gz')
        assert _text(tmp_path / 'b.gz') == expected, name
        head = (tmp_path / 'b.gz').read_bytes()[:offset]
        assert gzip.decompress(head) == expected.split(b'\r\n', 1)[0] + b'\r\n', name
        assert _members(tmp_path / 'b.gz') == 2, name
        assert (expected.count(b'\r\n') > 1) == populated or name.startswith('translation'), name


def test_byte_copy_merge_refuses_a_header_mismatch(tmp_path):
    db = sqlite3.connect(':memory:')
    first = L.export_query_members(db, tmp_path / 'a.gz', "SELECT 1 AS x, 2 AS y")
    second = L.export_query_members(db, tmp_path / 'b.gz', "SELECT 1 AS x, 2 AS z")
    with pytest.raises(ValueError, match='header differs'):
        L._concatenate_shards([tmp_path / 'a.gz', tmp_path / 'b.gz'], [first, second], tmp_path / 'out.gz')
    L._concatenate_shards([tmp_path / 'a.gz', tmp_path / 'a.gz'], [first, first], tmp_path / 'out.gz')
    assert _text(tmp_path / 'out.gz') == b'x\ty\r\n1\t2\r\n1\t2\r\n'


def test_staged_plan_runs_compatibility_beside_the_ledger(tmp_path, monkeypatch):
    from altanalyze3.components.long_read.noncanonical import submit as U
    path = tmp_path / 'config.json'; path.write_text('{}')
    config = dict(_sha256='e' * 64, output=str(tmp_path / 'out'), ledger_shards=True,
                  modalities=['standard', 'circrna'], sources=[dict(source_id='A'), dict(source_id='B')])
    monkeypatch.setattr(U, 'load_config', lambda _: config)
    records = {r['stage'] + ':' + str(r['source_id']): r for r in U.submit_staged(str(path), {}, dry_run=True)}
    def waits(key):
        command = records[key]['command']
        return command[command.index('-w') + 1] if '-w' in command else ''
    extracts = ' && '.join(f'done({records[k]["name"]})' for k in ('extract:A', 'extract:B'))
    assert waits('standard-compatibility:None') == extracts
    assert waits('aggregate:None') == extracts
    assert waits('standard:None') == f"done({records['ledger-merge:None']['name']}) && done({records['standard-compatibility:None']['name']})"
    config['modalities'] = ['circrna']
    stages = [r['stage'] for r in U.submit_staged(str(path), {}, dry_run=True)]
    assert 'standard-compatibility' not in stages


def _shards_and_serial(tmp_path, rows, sources):
    """A serial ledger database and the merged shard run built from the same rows."""
    serial = dict(output=str(tmp_path / 'serial'), _sha256='c' * 64, _code_sha256='d' * 64,
                  sources=[dict(source_id=s, uid=s, library=s, group='g', reverse='False') for s in sources],
                  modalities=['standard', 'circrna', 'oncofusion', 'trans-splicing'])
    (tmp_path / 'serial/reconciliation').mkdir(parents=True)
    database = tmp_path / 'serial/reconciliation/evidence.sqlite'
    db = _database(database, rows, sources); L._route_all(db); db.close()
    receipt(tmp_path / 'serial/reconciliation/COMPLETE.json', serial, {}, [database], status='COMPLETE')
    sharded = dict(serial, output=str(tmp_path / 'sharded'), ledger_shards=True)
    for sid in sources:
        shard = tmp_path / 'sharded/reconciliation/shards' / sid; shard.mkdir(parents=True)
        part = _database(tmp_path / f'{sid}.sqlite', rows, (sid,)); L._route_all(part)
        L.write_tsv(shard / 'count_deltas.tsv', L.DELTA_FIELDS, [])
        L.export_shard(part, shard)
        L.atomic_json(shard / 'SUMMARY.json', L._db_summary(part, 1, 0))
        receipt(shard / 'COMPLETE.json', sharded, {}, [p for p in shard.iterdir() if p.is_file()], status='COMPLETE')
    L.merge_ledger(sharded)
    return serial, sharded


JOIN = ("SELECT s.*, r.*, e.modality, e.geometry_json FROM support s JOIN events e USING(event_id) "
        "JOIN reads r USING(source_id, query_name)")


def test_shard_view_answers_downstream_queries_like_the_serial_ledger(tmp_path):
    from altanalyze3.components.long_read.noncanonical import catalog_flow as F
    sources = ('SRR3', 'SRR1', 'SRR2')
    serial, sharded = _shards_and_serial(tmp_path, _cohort(seed=5, fusion=True), sources)
    a, b = L.open_evidence(serial), L.open_evidence(sharded)
    assert sorted(L.read_cells(serial, a)) == sorted(L.read_cells(sharded, b))
    pairs_a, pairs_b = sorted(L.native_eligible_molecules(serial, a)), sorted(L.native_eligible_molecules(sharded, b))
    assert pairs_a == pairs_b and len(pairs_a) > 300
    assert sorted(a.execute(JOIN)) == sorted(b.execute(JOIN))
    rearranged = F.rearrangement_events(a)
    assert rearranged == F.rearrangement_events(b) and {r['modality'] for r in rearranged} == {'oncofusion'}


def test_event_counts_from_the_shard_view_equal_the_serial_ledger(tmp_path):
    import anndata as ad
    from altanalyze3.components.long_read.noncanonical import event_counts as E
    sources = ('SRR3', 'SRR1', 'SRR2')
    roster = tmp_path / 'roster.txt'
    roster.write_text(''.join(f'{s}.{s}\tbulk\n' for s in sources))
    serial, sharded = _shards_and_serial(tmp_path, _cohort(seed=9, fusion=True), sources)
    for config in (serial, sharded):
        E.run(dict(config, barcode_clusters=str(roster)))
    left, right = tmp_path / 'serial/integrated/events', tmp_path / 'sharded/integrated/events'
    names = sorted(p.name for p in left.iterdir() if p.name != 'COMPLETE.json')
    assert names == sorted(p.name for p in right.iterdir() if p.name != 'COMPLETE.json')
    assert (left / 'SUMMARY.json').read_text() == (right / 'SUMMARY.json').read_text()
    assert (left / 'cell_mapping.tsv').read_text() == (right / 'cell_mapping.tsv').read_text()
    checked = 0
    for name in names:
        if not name.endswith('.h5ad'):
            continue
        x, y = ad.read_h5ad(left / name), ad.read_h5ad(right / name)
        assert list(x.obs_names) == list(y.obs_names) and list(x.var_names) == list(y.var_names), name
        assert (x.X != y.X).nnz == 0 and set(x.layers) == set(y.layers), name
        assert all((x.layers[k] != y.layers[k]).nnz == 0 for k in x.layers), name
        assert x.obs.equals(y.obs) and x.var.equals(y.var), name
        checked += 1
    summary = json.loads((left / 'SUMMARY.json').read_text())
    assert checked == 10 and summary['oncofusion']['event_support'] > 0 and summary['circrna']['event_support'] > 0


def test_merge_refuses_a_missing_shard(tmp_path):
    config = dict(output=str(tmp_path), _sha256='c' * 64, _code_sha256='d' * 64, ledger_shards=True,
                  sources=[dict(source_id='SRR1')])
    with pytest.raises(ValueError, match='Incomplete ledger shard'):
        L.merge_ledger(config)


def _write_marker(libs, folder, uid=None, suffix=''):
    Path(folder, f'{uid}.txt').write_text(f'{uid}:{len(libs)}:{suffix}')


def _fail_on(libs, folder, uid=None):
    if uid == 'u3':
        raise RuntimeError('per-sample failure')


@pytest.mark.parametrize('workers', [1, 4])
def test_fan_out_runs_every_uid_like_the_serial_loop(tmp_path, workers):
    samples = {f'u{i}': [dict(library=f'L{i}')] * (1 + i % 2) for i in range(6)}
    S.for_each_uid(dict(standard_workers=workers), samples, _write_marker, str(tmp_path), suffix='x')
    assert sorted(p.name for p in tmp_path.iterdir()) == sorted(f'u{i}.txt' for i in range(6))
    assert Path(tmp_path, 'u1.txt').read_text() == 'u1:2:x'


def test_fan_out_raises_a_per_sample_failure(tmp_path):
    samples = {f'u{i}': [dict(library=f'L{i}')] for i in range(6)}
    with pytest.raises(RuntimeError, match='per-sample failure'):
        S.for_each_uid(dict(standard_workers=3), samples, _fail_on, str(tmp_path))


def _catalog(folder):
    (folder / 'tier1').mkdir(parents=True)
    (folder / 'intronic_source_evidence/sample_0000').mkdir(parents=True)
    (folder / 'FINAL_structure_to_exemplar.tsv.gz').write_bytes(b'exemplar')
    (folder / 'intronic_source_evidence/sample_0000/source_scan.sqlite').write_bytes(b'scan')
    (folder / 'intronic_evidence_manifest.json').write_text('{"source_bindings": {}}')
    (folder / 'tier1/SRR1.mol2struct.tsv').write_text('compatibility')


def test_linked_catalog_binds_without_copying_and_guards_writes(tmp_path):
    source = tmp_path / 'compatibility/gff-output'; _catalog(source)
    target = tmp_path / 'integrated/standard/gff-output'
    S.link_catalog(source, target)
    assert (target / 'FINAL_structure_to_exemplar.tsv.gz').is_symlink()
    assert (target / 'intronic_source_evidence/sample_0000/source_scan.sqlite').is_symlink()
    assert not (target / 'intronic_evidence_manifest.json').is_symlink()
    assert (target / 'tier1').is_dir() and not any((target / 'tier1').iterdir())
    before = S.catalog_snapshot(source)
    with pytest.raises(ValueError, match='did not regenerate tier1'):
        S.verify_regenerated(source, target)
    (target / 'tier1/SRR1.mol2struct.tsv').write_text('integrated')
    S.verify_regenerated(source, target)
    (target / 'intronic_evidence_manifest.json').write_text('{"rewritten": true}')
    S.verify_catalog_unchanged(source, before)
    assert (source / 'tier1/SRR1.mol2struct.tsv').read_text() == 'compatibility'
    with open(target / 'FINAL_structure_to_exemplar.tsv.gz', 'wb') as handle:  # a write through a link
        handle.write(b'changed!!')
    with pytest.raises(ValueError, match='changed compatibility catalog files'):
        S.verify_catalog_unchanged(source, before)


def test_only_the_ledger_opens_the_ledger_database():
    """Shard runs have no cohort evidence.sqlite; every reader must go through ledger.open_evidence."""
    package = Path(L.__file__).parent
    readers = sorted(str(p.relative_to(package)) for p in package.rglob('*.py')
                     if 'evidence.sqlite' in p.read_text() and p.name != 'ledger.py')
    assert readers == []
