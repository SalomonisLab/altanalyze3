"""Lossless read/event tables and auditable, non-destructive count reconciliation."""
from __future__ import annotations
import collections
import gzip
import hashlib
import json
from pathlib import Path
import sqlite3
from .manifest import atomic_json, digest, read_tsv, write_tsv, verify_receipt, receipt, verify_source


def event_id(kind, geometry):
    payload=json.dumps(geometry,separators=(',',':'),sort_keys=True)
    return kind+'|'+hashlib.sha256(payload.encode()).hexdigest()[:32]

def initialize(db):
    db.executescript('''
    CREATE TABLE sources(source_id TEXT PRIMARY KEY, uid TEXT, library TEXT, group_name TEXT, original_json TEXT);
    CREATE TABLE reads(source_id TEXT, query_name TEXT, barcode TEXT, molecule_id TEXT,
      umi TEXT, primary_seen INT, legacy_feature TEXT, legacy_status TEXT, metadata_json TEXT,
      PRIMARY KEY(source_id,query_name));
    CREATE TABLE segments(source_id TEXT, query_name TEXT, alignment_index INT,
      chrom TEXT, start0 INT, end0 INT, reverse INT, flag INT, mapq INT, cigar TEXT, sa TEXT,
      PRIMARY KEY(source_id,query_name,alignment_index));
    CREATE TABLE events(event_id TEXT PRIMARY KEY, modality TEXT, geometry_json TEXT);
    CREATE TABLE support(event_id TEXT, source_id TEXT, query_name TEXT, status TEXT,
      label TEXT, row_index INT, evidence_json TEXT);
    CREATE INDEX support_identity ON support(source_id,query_name);
    CREATE TABLE assignments(source_id TEXT, query_name TEXT, legacy_feature TEXT,
      labels_json TEXT, action TEXT, reason TEXT, PRIMARY KEY(source_id,query_name));
    ''')

def support(db, sid, query, kind, geometry, status, label, evidence, index=0):
    if db.execute('SELECT 1 FROM reads WHERE source_id=? AND query_name=?',(sid,query)).fetchone() is None:
        raise ValueError(f'Unknown source query in detector output: {sid} / {query}')
    eid=event_id(kind,geometry)
    db.execute('INSERT OR IGNORE INTO events VALUES(?,?,?)',(eid,kind,json.dumps(geometry,sort_keys=True)))
    db.execute('INSERT INTO support VALUES(?,?,?,?,?,?,?)',
               (eid,sid,query,status,label,index,json.dumps(evidence,sort_keys=True)))


def export_query(db,path,sql):
    cursor=db.execute(sql)
    with gzip.open(path,'wt') as handle:
        import csv
        writer=csv.writer(handle,delimiter='\t')
        writer.writerow([r[0] for r in cursor.description]);writer.writerows(cursor)


def route(legacy_feature, labels, eligible_crosschrom):
    """The accepted first release policy; interpretation ambiguity is never a vetoed read.

    Native candidate-class cross-chromosome evidence contradicts a single-locus
    whole-read model. PTD/circle ambiguity and variant annotations alone do not.
    """
    if legacy_feature and eligible_crosschrom:
        return 'reallocate','native cross-chromosome candidate contradicts single-locus whole-read identity'
    if legacy_feature and labels:
        return 'retain_with_labels','compatible or unresolved additional identity; no automatic subtraction'
    if legacy_feature:
        return 'retain_standard','no incompatible accepted path evidence'
    return 'retain_unassigned','no original conventional contribution; evidence retained'


def _register_reads(db,config,source):
    import pysam
    from altanalyze3.components.bam import isoform_structure_extract as ise
    sid=source['source_id'];root=Path(config['output'])
    matrix=root/'compatibility/samples'/sid/(sid+'.h5ad')
    # Identity accounting follows the native extractor exactly. Genomic annotation
    # is evaluated in input order, including its original eligibility conditions.
    exon_coordinates,_,_=ise.gff_process.importEnsemblGenes(config['exon_model'])
    bulk=bool(config.get('bulk'))
    if bulk:
        from altanalyze3.components.long_read.bulk_longread import bulk_barcode
    default_barcode=bulk_barcode(sid) if bulk else None
    has_matrix=matrix.exists()
    legacy_counts=collections.Counter()
    alignment_indices=collections.Counter()
    with pysam.AlignmentFile(source['bam'],'rb') as bam:
        for read in bam.fetch(until_eof=True):
            q=read.query_name
            if not q:raise ValueError('BAM record has no query name')
            idx=alignment_indices[q];alignment_indices[q]+=1
            db.execute('INSERT INTO segments VALUES(?,?,?,?,?,?,?,?,?,?,?)',
                (sid,q,idx,read.reference_name,read.reference_start,read.reference_end,int(read.is_reverse),
                 read.flag,read.mapping_quality,read.cigarstring,read.get_tag('SA') if read.has_tag('SA') else ''))
            bc=ise.resolve_barcode(read,['CB'],default_barcode=default_barcode) or ''
            molecule=ise.sanitize_gff_value(ise.resolve_molecule_id(read,'zm'))
            umi=next((str(read.get_tag(t)) for t in ('UB','XM','UR') if read.has_tag(t)),'')
            primary=not (read.is_secondary or read.is_supplementary or read.is_unmapped)
            old=db.execute('SELECT primary_seen FROM reads WHERE source_id=? AND query_name=?',(sid,q)).fetchone()
            if old and old[0] and primary:raise ValueError(f'Duplicate primary query: {sid}/{q}')
            feature='';status='nonprimary_or_unmapped'
            if primary:
                status='not_native_eligible'
                if has_matrix and read.mapping_quality>=1 and ise.has_splice(read.cigartuples) and bc:
                    exons=ise.extract_exons(read)
                    if len(exons)>=2:
                        chrom=ise.normalize_chrom(read.reference_name,exon_coordinates)
                        strand=ise.get_read_strand(read,ts_read_relative=bulk)
                        gene,_,_,genes=ise.gff_process.exonAnnotate(chrom,list(exons),strand,q)
                        if genes and ise.has_known_splice_site(chrom,strand,exons,exon_coordinates):
                            core=molecule.split('molecule/',1)[1] if molecule.startswith('molecule/') else molecule
                            feature=ise.sanitize_gff_value(f'{gene}:{core}')
                            legacy_counts[bc,feature]+=1;status='native_eligible'
            metadata=dict(flag=read.flag,reference=read.reference_name,reference_start=read.reference_start,
                          cigar=read.cigarstring,mapq=read.mapping_quality)
            if old is None:
                db.execute('INSERT INTO reads VALUES(?,?,?,?,?,?,?,?,?)',
                           (sid,q,bc,molecule,umi,int(primary),feature,status,json.dumps(metadata)))
            elif primary:
                db.execute('UPDATE reads SET barcode=?,molecule_id=?,umi=?,primary_seen=1,legacy_feature=?,legacy_status=?,metadata_json=? WHERE source_id=? AND query_name=?',
                           (bc,molecule,umi,feature,status,json.dumps(metadata),sid,q))
    db.commit()
    if has_matrix:
        import anndata as ad
        import numpy as np
        a=ad.read_h5ad(matrix);coo=a.X.tocoo()
        observed={(str(a.obs_names[i]),str(a.var_names[j])):int(v) for i,j,v in zip(coo.row,coo.col,coo.data)}
        if dict(legacy_counts)!=observed:
            differences=[(k,legacy_counts[k],observed.get(k,0)) for k in legacy_counts.keys()|observed.keys() if legacy_counts[k]!=observed.get(k,0)]
            atomic_json(root/'reconciliation'/f'{sid}.identity_mismatch.json',differences[:100])
            raise ValueError(f'{sid}: native read-to-matrix identity mismatch; retained diagnostic, no subtraction performed')
    return matrix


def _cohort_context(config):
    """Cohort-level detector tables that label each source's reads (read-only)."""
    root=Path(config['output'])
    classes={}
    if 'trans-splicing' in config['modalities']:
        for r in read_tsv(root/'trans_splicing/classification/joint_classification.tsv.gz'):
            classes[r['gene_a'],r['gene_b'],r['joint']]=r
    documented={}
    flt3=None
    if 'oncofusion' in config['modalities']:
        for r in read_tsv(root/'oncofusion/native_profile/AML_MDS_FUSION_DOCUMENTED_PAIRS.tsv'):
            documented[tuple(sorted((r['gene_1'],r['gene_2'])))]=r
        events=root/'oncofusion/native_profile/FLT3_exon14_15_events_all_reads.tsv'
        all_events=read_tsv(events) if events.stat().st_size else []
        from .onco_profile import itd_groups
        accepted={(r['uid'],r['read'],r['ref_pos'],r['length'],r['seq']) for g in itd_groups(all_events) if g['accepted'] for r in g['rows']}
        flt3=(all_events,accepted)
    return classes,documented,flt3


def _insert_source_support(db,config,source,classes,documented,flt3):
    root=Path(config['output']);sid=source['source_id']
    if 'circrna' in config['modalities']:
        for i,r in enumerate(read_tsv(root/'circrna/samples'/sid/(sid+'.noncolinear_joints.tsv.gz'))):
            geometry=[r[k] for k in ('chrom','a_strand','b_strand','donor','acceptor')]
            label='circrna_candidate' if r['joint_type']=='back' else 'noncolinear_'+r['joint_type']
            support(db,sid,r['query_name'],'circrna',geometry,r['status'],label,r,i)
    if 'trans-splicing' in config['modalities']:
        for i,r in enumerate(read_tsv(root/'trans_splicing/samples'/sid/(sid+'.cross_chromosome_junctions.tsv.gz'))):
            geometry=[r[k] for k in ('a_chrom','a_strand','donor','b_chrom','b_strand','acceptor')]
            joint=f"{r['a_chrom']}:{r['donor']}:{r['a_strand']} > {r['b_chrom']}:{r['acceptor']}:{r['b_strand']}"
            ga='UNK' if r['gene_a'].startswith('UNK') else r['gene_a']
            gb='UNK' if r['gene_b'].startswith('UNK') else r['gene_b']
            classified=classes.get((ga,gb,joint))
            r['classification']=classified or {'class':'unresolved','reason':'outside legacy detailed-report scope'}
            label=r['classification']['class']
            support(db,sid,r['query_name'],'trans-splicing' if r['cross_chromosome']=='True' else 'cis_edge_in_noncanonical_path',geometry,r['status'],label,r,i)
    if 'oncofusion' in config['modalities']:
        for i,r in enumerate(read_tsv(root/'oncofusion/samples'/sid/(sid+'.fusion_reads.tsv'))):
            for pair in filter(None,r['gene_pairs'].split(';')):
                genes,kind=pair.rsplit(':',1);a,b=genes.split('>');ann=documented.get(tuple(sorted((a,b))))
                label='documented_fusion_pair_candidate' if ann else 'fusion_pair_candidate'
                evidence=dict(r,annotation=ann or {},identity_level='gene_pair_and_observed_path',biological_mechanism='unresolved')
                support(db,sid,r['read'],'oncofusion',{'gene_pair':sorted((a,b)),'resolution':'gene_pair'},'observed',label,evidence,i)
            from .ptd_evidence import classify as classify_ptd
            ptd=classify_ptd(r)
            for gene in filter(None,r['same_gene_noncolinear'].split(';')):
                evidence=dict(r,kmt2a_ptd_evidence=ptd) if gene=='KMT2A' else r
                label='ptd_type_topology_unresolved' if gene=='KMT2A' and ptd else 'same_gene_noncolinear_observed'
                geometry={k:ptd['first_ptd_type_join'][k] for k in ('chrom','strand','donor','acceptor')} if gene=='KMT2A' and ptd else dict(resolution='observed_noncolinear_path',segments=r['segments'])
                support(db,sid,r['read'],'ptd',geometry,'observed',label,evidence,i)
        all_events,accepted=flt3
        original_uid=source['uid']+'__'+source['library']
        own={(r['read'],r['kind'],r['ref_pos'],r['length'],r['seq']) for r in read_tsv(root/'oncofusion/samples'/sid/(sid+'.flt3_events.tsv'))}
        seen=set()
        for i,r in enumerate(all_events):
            key=(r['read'],r['kind'],r['ref_pos'],r['length'],r['seq'])
            if r['uid']!=original_uid or key not in own or key in seen:continue
            seen.add(key)
            tandem=r['kind']=='insertion' and float(r.get('tandem_8mer_fraction') or 0)>=0.8
            label='itd_native_group_candidate' if (r['uid'],r['read'],r['ref_pos'],r['length'],r['seq']) in accepted else ('tandem_sequence_match_observed' if tandem else 'insertion_or_softclip_observed')
            support(db,sid,r['read'],'itd',['chr13',r['ref_pos'],r['kind'],r['length'],r['seq']],
                    'observed',label,r,i)
    db.commit()


def _route_all(db,batch=100000):
    """Route every registered read from its complete support set, streaming in key order.

    Equivalent to one support lookup per read: a read's rows are contiguous in the
    ordered left join, and a read without support has the empty label set. Nothing
    holds the whole read roster in memory.
    """
    import itertools
    cursor=db.execute('''SELECT r.source_id,r.query_name,r.legacy_feature,s.rowid,s.label,s.status
        FROM reads r LEFT JOIN support s ON s.source_id=r.source_id AND s.query_name=r.query_name
        ORDER BY r.source_id,r.query_name''')
    pending=[];routed=0
    for (sid,q),rows in itertools.groupby(cursor,key=lambda x:(x[0],x[1])):
        rows=list(rows);feature=rows[0][2]
        evidence=[(label,status) for _,_,_,rowid,label,status in rows if rowid is not None]
        labels=sorted({r[0] for r in evidence})
        eligible=any(label in ('trans_splicing_candidate','gene_fusion_candidate') and status=='kept' for label,status in evidence)
        action,reason=route(feature,labels,eligible)
        pending.append((sid,q,feature,json.dumps(labels),action,reason));routed+=1
        if len(pending)>=batch:
            db.executemany('INSERT INTO assignments VALUES(?,?,?,?,?,?)',pending);pending=[]
    if pending:db.executemany('INSERT INTO assignments VALUES(?,?,?,?,?,?)',pending)
    db.commit()
    registered=db.execute('SELECT COUNT(*) FROM reads').fetchone()[0]
    if routed!=registered:raise ValueError(f'Routing covered {routed} of {registered} registered reads')
    return routed


def _reallocate_source(db,config,source):
    """Integrated per-source matrix: original counts minus reallocated reads (conserved)."""
    root=Path(config['output']);sid=source['source_id']
    path=root/'compatibility/samples'/sid/(sid+'.h5ad')
    deltas=[]
    if not path.exists():return deltas
    import anndata as ad
    a=ad.read_h5ad(path);before=float(a.X.sum());x=a.X.tolil(copy=True)
    oi={str(v):i for i,v in enumerate(a.obs_names)};vi={str(v):i for i,v in enumerate(a.var_names)}
    for bc,feature,n in db.execute('''SELECT r.barcode,a.legacy_feature,COUNT(*) FROM assignments a
            JOIN reads r USING(source_id,query_name) WHERE a.source_id=? AND a.action='reallocate'
            GROUP BY r.barcode,a.legacy_feature''',(sid,)):
        i,j=oi[bc],vi[feature]
        if x[i,j]<n:raise ValueError('Reallocation exceeds original contribution')
        x[i,j]-=n;deltas.append(dict(source_id=sid,barcode=bc,legacy_feature=feature,removed_reads=n))
    a.X=x.tocsr();a.layers['legacy_counts']=ad.read_h5ad(path).X.copy()
    a.uns['assignment_view']='integrated; original counts retained in legacy_counts'
    if before-float(a.X.sum())!=sum(d['removed_reads'] for d in deltas):raise ValueError('Count conservation failed')
    target=root/'integrated/standard/samples'/sid/(sid+'.h5ad');target.parent.mkdir(parents=True,exist_ok=True);a.write_h5ad(target)
    return deltas


DELTA_FIELDS=['source_id','barcode','legacy_feature','removed_reads']
EXPORTS=(
    ('reads.tsv.gz','SELECT * FROM reads ORDER BY source_id,query_name'),
    ('segments.tsv.gz','SELECT * FROM segments ORDER BY source_id,query_name,alignment_index'),
    ('events.tsv.gz','SELECT * FROM events ORDER BY event_id'),
    ('read_event_support.tsv.gz','SELECT * FROM support ORDER BY source_id,query_name,event_id,row_index'),
    ('assignments.tsv.gz','SELECT * FROM assignments ORDER BY source_id,query_name'),
    ('translation_caveats.tsv.gz', '''SELECT source_id,query_name,legacy_feature,labels_json,
        'reference exon-chain translation does not resolve the observed insertion, duplicated path or circular topology' AS caveat
        FROM assignments WHERE labels_json!='[]' ORDER BY source_id,query_name'''),
    ('event_source_counts.tsv.gz', '''SELECT e.modality,s.event_id,s.source_id,s.status,
        COUNT(DISTINCT s.query_name) AS distinct_source_reads,COUNT(*) AS evidence_rows
        FROM support s JOIN events e USING(event_id) GROUP BY e.modality,s.event_id,s.source_id,s.status
        ORDER BY e.modality,s.event_id,s.source_id,s.status'''),
    ('event_cell_counts.tsv.gz', '''SELECT e.modality,s.event_id,s.source_id,r.barcode,s.status,
        COUNT(DISTINCT s.query_name) AS distinct_source_reads FROM support s JOIN events e USING(event_id)
        JOIN reads r USING(source_id,query_name) GROUP BY e.modality,s.event_id,s.source_id,r.barcode,s.status
        ORDER BY e.modality,s.event_id,s.source_id,r.barcode,s.status'''),
)
# Tables ordered first by source_id concatenate in source order; the others merge by their sort key.
CONCATENATED=('reads.tsv.gz','segments.tsv.gz','read_event_support.tsv.gz','assignments.tsv.gz','translation_caveats.tsv.gz')
MERGED={'events.tsv.gz':1,'event_source_counts.tsv.gz':4,'event_cell_counts.tsv.gz':5}
# Shard mode writes no cohort evidence.sqlite. Downstream readers (event_counts, catalog_flow) query
# a view database instead: events, support, the reads that carry support, and every distinct read cell.
# Native-eligible molecules, a per-read scan, are a separate source-ordered export.
SHARD_VIEW='shard_views'
VIEW_DATABASE='event_evidence.sqlite'
NATIVE_ELIGIBLE='native_eligible.tsv.gz'
NATIVE_ELIGIBLE_SQL="SELECT source_id,molecule_id FROM reads WHERE legacy_status='native_eligible' ORDER BY source_id,query_name"
COUNTING_UNIT='distinct source_id + query_name within each event; overlapping modalities must not be summed'
TOPOLOGY='candidate labels do not establish physical circularity or genomic rearrangement'


def _db_summary(db,source_count,removed):
    summary=dict(source_count=source_count,unique_source_reads=db.execute('SELECT COUNT(*) FROM reads').fetchone()[0],
                 events=db.execute('SELECT COUNT(*) FROM events').fetchone()[0],evidence_rows=db.execute('SELECT COUNT(*) FROM support').fetchone()[0],
                 actions=dict(db.execute('SELECT action,COUNT(*) FROM assignments GROUP BY action')),
                 removed_standard_reads=removed,counting_unit=COUNTING_UNIT,topology=TOPOLOGY)
    if sum(summary['actions'].values())!=summary['unique_source_reads']:raise ValueError('Read partition failed')
    return summary


def build_ledger(config):
    root=Path(config['output']);out=root/'reconciliation';out.mkdir(parents=True,exist_ok=True)
    done=out/'COMPLETE.json'
    if done.exists():return verify_receipt(done,config)
    if config.get('ledger_shards'):return merge_ledger(config)
    database=out/'evidence.sqlite'
    if database.exists():raise FileExistsError('Incomplete ledger retained; use a fresh run directory: '+str(database))
    db=sqlite3.connect(database);initialize(db)
    for source in config['sources']:
        db.execute('INSERT INTO sources VALUES(?,?,?,?,?)',(source['source_id'],source['uid'],source['library'],source['group'],json.dumps(source)))
        _register_reads(db,config,source)
    classes,documented,flt3=_cohort_context(config)
    for source in config['sources']:
        _insert_source_support(db,config,source,classes,documented,flt3)
    _route_all(db)
    # Preserve feature and cell roster, including all-zero features after reallocation.
    deltas=[]
    for source in config['sources']:
        deltas.extend(_reallocate_source(db,config,source))
    write_tsv(out/'count_deltas.tsv',DELTA_FIELDS,deltas)
    for name,sql in EXPORTS:export_query(db,out/name,sql)
    summary=_db_summary(db,len(config['sources']),sum(d['removed_reads'] for d in deltas))
    atomic_json(out/'SUMMARY.json',summary);db.close()
    files=[p for p in out.iterdir() if p.is_file()]+list((root/'integrated/standard/samples').glob('*/*.h5ad'))
    receipt(done,config,{},files,status='COMPLETE',summary=summary)
    return summary


def require_cohort_detectors(config):
    """The per-source ledger labels reads from the completed cohort detector outputs."""
    root=Path(config['output']);proofs=[]
    if 'circrna' in config['modalities']:proofs.append(root/'circrna/AGGREGATE_COMPLETE.json')
    if 'oncofusion' in config['modalities']:proofs.append(root/'oncofusion/native_profile/AGGREGATE_COMPLETE.json')
    if 'trans-splicing' in config['modalities']:
        proofs.extend(root/'trans_splicing'/n for n in ('CATALOG_COMPLETE.json','REPORT_COMPLETE.json','CLASSIFICATION_COMPLETE.json'))
    for proof in proofs:
        if not proof.exists():raise ValueError('Cohort detector stage incomplete: '+str(proof))
        verify_receipt(proof,config)


def _ledger_database(config,shard,sid):
    """Location of the per-source working database.

    Default: a file in the shard folder (retained, as in the serial ledger).
    'memory': an in-memory database; every table is exported before the job ends,
    so no working file is written and none needs removal.
    """
    choice=config.get('ledger_workdir')
    if choice=='memory':return ':memory:'
    folder=Path(choice) if choice else shard
    database=folder/f'evidence.{config["_sha256"][:12]}.{sid}.sqlite'
    if database.exists():raise FileExistsError('Working ledger database already exists: '+str(database))
    return str(database)


def build_ledger_source(config,source):
    """One source's ledger shard: the serial ledger's per-source work, exported in the same order."""
    root=Path(config['output']);sid=source['source_id']
    out=root/'reconciliation';shard=out/'shards'/sid;shard.mkdir(parents=True,exist_ok=True)
    done=shard/'COMPLETE.json'
    if done.exists():return verify_receipt(done,config)
    if (out/'evidence.sqlite').exists():raise FileExistsError('A serial ledger exists in this run; shards would mix two ledgers: '+str(out))
    require_cohort_detectors(config)
    verify_source(source)
    verify_receipt(root/'compatibility/samples'/sid/'COMPLETE.json',config)
    database=_ledger_database(config,shard,sid)
    db=sqlite3.connect(database);initialize(db)
    db.execute('INSERT INTO sources VALUES(?,?,?,?,?)',(sid,source['uid'],source['library'],source['group'],json.dumps(source)))
    _register_reads(db,config,source)
    classes,documented,flt3=_cohort_context(config)
    _insert_source_support(db,config,source,classes,documented,flt3)
    _route_all(db)
    deltas=_reallocate_source(db,config,source)
    write_tsv(shard/'count_deltas.tsv',DELTA_FIELDS,deltas)
    export_shard(db,shard)
    summary=_db_summary(db,1,sum(d['removed_reads'] for d in deltas))
    atomic_json(shard/'SUMMARY.json',summary);db.close()
    files=[p for p in shard.iterdir() if p.is_file()]
    integrated=root/'integrated/standard/samples'/sid/(sid+'.h5ad')
    if integrated.exists():files.append(integrated)
    receipt(done,config,{'bam':source['bam_sha256']},files,status='COMPLETE',summary=summary,source_id=sid,
            working_database=database,working_database_retained=database!=':memory:')
    return summary


def export_query_members(db,path,sql):
    """export_query written as two gzip members, header then rows; returns the header member's byte length.

    The decompressed text is the same as export_query's. Shards then concatenate by byte copy,
    without decompressing or recompressing the rows.
    """
    import csv
    import io
    cursor=db.execute(sql)
    with open(path,'wb') as raw:
        with io.TextIOWrapper(gzip.GzipFile(fileobj=raw,mode='wb'),encoding=io.text_encoding(None)) as handle:
            csv.writer(handle,delimiter='\t').writerow([r[0] for r in cursor.description])
        offset=raw.tell()
        with io.TextIOWrapper(gzip.GzipFile(fileobj=raw,mode='wb'),encoding=io.text_encoding(None)) as handle:
            csv.writer(handle,delimiter='\t').writerows(cursor)
    return offset


def export_shard(db,shard):
    """All ledger tables of one source; tables ordered first by source_id carry a separate header member.

    Also writes the source's downstream view (VIEW_DATABASE) and native-eligible molecules (NATIVE_ELIGIBLE).
    """
    layout={}
    for name,sql in EXPORTS:
        if name in CONCATENATED:layout[name]=export_query_members(db,shard/name,sql)
        else:export_query(db,shard/name,sql)
    unresolved=db.execute("""SELECT COUNT(*) FROM reads WHERE legacy_status='native_eligible'
        AND (molecule_id IS NULL OR source_id IS NULL)""").fetchone()[0]
    if unresolved:
        raise ValueError(f'{unresolved} native-eligible reads lack a molecule_id; a text export cannot reproduce NULL')
    layout[NATIVE_ELIGIBLE]=export_query_members(db,shard/NATIVE_ELIGIBLE,NATIVE_ELIGIBLE_SQL)
    write_event_evidence(db,shard/VIEW_DATABASE)
    atomic_json(shard/'EXPORT_LAYOUT.json',dict(header_member_bytes=layout))
    return layout


def _view_schema(db):
    initialize(db);db.execute('CREATE TABLE read_cells(source_id TEXT, barcode TEXT)');db.commit()


def _view_counts(db):
    return {t:db.execute(f'SELECT COUNT(*) FROM {t}').fetchone()[0] for t in ('events','support','reads','read_cells')}


def write_event_evidence(db,path):
    """The ledger rows downstream readers join against, copied with their SQLite types.

    events, support, the complete reads rows that carry support, and every distinct
    (source_id, barcode) of the ledger's reads. Inner joins of support with reads and events,
    and the distinct cell roster, then return what the full ledger returns.
    """
    import os
    path=Path(path);tmp=path.with_name(path.name+f'.{os.getpid()}.tmp')
    if tmp.exists():raise FileExistsError(str(tmp))
    view=sqlite3.connect(tmp);_view_schema(view);view.close()
    db.commit();db.execute('ATTACH DATABASE ? AS shardview',(str(tmp),))
    try:
        db.execute('INSERT INTO shardview.events SELECT * FROM events ORDER BY event_id')
        db.execute('INSERT INTO shardview.support SELECT * FROM support ORDER BY rowid')
        db.execute("""INSERT INTO shardview.reads SELECT * FROM reads r WHERE EXISTS
            (SELECT 1 FROM support s WHERE s.source_id=r.source_id AND s.query_name=r.query_name) ORDER BY rowid""")
        db.execute('INSERT INTO shardview.read_cells SELECT DISTINCT source_id,barcode FROM reads')
        db.commit()
    except BaseException:
        db.rollback();raise
    finally:
        db.execute('DETACH DATABASE shardview')
    view=sqlite3.connect(tmp);counts=_view_counts(view);view.close()
    expected=dict(events=db.execute('SELECT COUNT(*) FROM events').fetchone()[0],
                  support=db.execute('SELECT COUNT(*) FROM support').fetchone()[0],
                  reads=db.execute('SELECT COUNT(*) FROM (SELECT DISTINCT source_id,query_name FROM support)').fetchone()[0],
                  read_cells=db.execute('SELECT COUNT(*) FROM (SELECT DISTINCT source_id,barcode FROM reads)').fetchone()[0])
    if counts!=expected:raise ValueError(f'Event evidence view lost rows: {counts} != {expected}')
    os.replace(tmp,path)
    return counts


def merge_event_evidence(paths,target):
    """One view database from the source views; an event identity must carry one geometry in every source."""
    import os
    target=Path(target);target.parent.mkdir(parents=True,exist_ok=True)
    tmp=target.with_name(target.name+f'.{os.getpid()}.tmp')
    if tmp.exists():raise FileExistsError(str(tmp))
    db=sqlite3.connect(tmp);_view_schema(db)
    expected=collections.Counter();cells=0
    for path in paths:
        db.execute('ATTACH DATABASE ? AS part',(str(path),))
        try:
            conflict=db.execute("""SELECT COUNT(*) FROM part.events p JOIN events e USING(event_id)
                WHERE p.modality IS NOT e.modality OR p.geometry_json IS NOT e.geometry_json""").fetchone()[0]
            if conflict:raise ValueError(f'{conflict} event identities differ in geometry across shards: {path}')
            for table in ('support','reads','read_cells'):
                expected[table]+=db.execute(f'SELECT COUNT(*) FROM part.{table}').fetchone()[0]
            db.execute('INSERT OR IGNORE INTO events SELECT * FROM part.events ORDER BY event_id')
            db.execute('INSERT INTO support SELECT * FROM part.support ORDER BY rowid')
            db.execute('INSERT INTO reads SELECT * FROM part.reads ORDER BY rowid')
            db.execute('INSERT INTO read_cells SELECT * FROM part.read_cells ORDER BY rowid')
            db.commit()
        except BaseException:
            db.rollback();raise
        finally:
            db.execute('DETACH DATABASE part')
    counts=_view_counts(db);db.close()
    if any(counts[t]!=expected[t] for t in ('support','reads','read_cells')):
        raise ValueError(f'Event evidence merge lost rows: {counts} != {dict(expected)}')
    os.replace(tmp,target)
    return counts


def open_evidence(config):
    """Read-only ledger connection for downstream readers: the serial evidence.sqlite, or the shard view."""
    out=Path(config['output'])/'reconciliation'
    path=out/SHARD_VIEW/VIEW_DATABASE if config.get('ledger_shards') else out/'evidence.sqlite'
    if not path.exists():raise FileNotFoundError('Ledger evidence database missing: '+str(path))
    return sqlite3.connect(f'file:{path}?mode=ro',uri=True)


def read_cells(config,db):
    """Every distinct (source_id, barcode) among the ledger's reads."""
    if config.get('ledger_shards'):return db.execute('SELECT DISTINCT source_id,barcode FROM read_cells')
    return db.execute('SELECT DISTINCT source_id,barcode FROM reads')


def native_eligible_molecules(config,db):
    """(source_id, molecule_id) of every native-eligible ledger read."""
    if not config.get('ledger_shards'):
        return db.execute("SELECT source_id, molecule_id FROM reads WHERE legacy_status='native_eligible'")
    return _stream_pairs(Path(config['output'])/'reconciliation'/SHARD_VIEW/NATIVE_ELIGIBLE,['source_id','molecule_id'])


def _stream_pairs(path,header):
    import csv
    with gzip.open(path,'rt',newline='') as handle:
        rows=csv.reader(handle,delimiter='\t')
        if next(rows)!=header:raise ValueError('Unexpected header in '+str(path))
        for row in rows:
            if len(row)!=2:raise ValueError(f'Malformed row in {path}: {row!r}')
            yield row[0],row[1]


def _concatenate_shards(paths,offsets,target):
    """One header member, then every shard's row member copied byte for byte (multi-member gzip)."""
    import shutil
    header=None
    with open(target,'wb') as out:
        for path,offset in zip(paths,offsets):
            with open(path,'rb') as handle:
                head=handle.read(offset)
                text=gzip.decompress(head)
                if header is None:
                    header=text;out.write(head)
                elif text!=header:
                    raise ValueError('Shard table header differs: '+str(path))
                shutil.copyfileobj(handle,out,16*1024*1024)


def _merge_shards(paths,target,key_columns,deduplicate):
    """Key-ordered merge of shard tables that each carry the serial ORDER BY."""
    import csv
    import heapq
    handles=[gzip.open(p,'rt',newline='') for p in paths]
    try:
        readers=[csv.reader(h,delimiter='\t') for h in handles]
        headers=[next(r) for r in readers]
        if any(h!=headers[0] for h in headers):raise ValueError('Shard table header differs: '+str(target))
        written=0;previous_key=None;previous=None
        with gzip.open(target,'wt',newline='') as handle:
            writer=csv.writer(handle,delimiter='\t');writer.writerow(headers[0])
            for row in heapq.merge(*readers,key=lambda r:r[:key_columns]):
                key=row[:key_columns]
                if previous_key is not None and key<previous_key:raise ValueError('Shard table out of order: '+str(target))
                if key==previous_key:
                    if not deduplicate or row!=previous:raise ValueError('Conflicting shard rows for key %s in %s'%(key,target))
                    continue
                writer.writerow(row);written+=1;previous_key=key;previous=row
    finally:
        for h in handles:h.close()
    return written


def _fresh(path):
    Path(path).parent.mkdir(parents=True,exist_ok=True)
    return path


def merge_ledger(config):
    """Combine verified per-source shards into the serial ledger's reconciliation outputs."""
    root=Path(config['output']);out=root/'reconciliation';out.mkdir(parents=True,exist_ok=True)
    done=out/'COMPLETE.json'
    if done.exists():return verify_receipt(done,config)
    if (out/'evidence.sqlite').exists():raise FileExistsError('A serial ledger exists in this run: '+str(out))
    for source in config['sources']:
        proof=out/'shards'/source['source_id']/'COMPLETE.json'
        if not proof.exists():raise ValueError('Incomplete ledger shard: '+source['source_id'])
        verify_receipt(proof,config)
    ordered=sorted(s['source_id'] for s in config['sources'])
    deltas=[]
    for source in config['sources']:
        deltas.extend(read_tsv(out/'shards'/source['source_id']/'count_deltas.tsv'))
    write_tsv(out/'count_deltas.tsv',DELTA_FIELDS,deltas)
    layouts={sid:json.loads((out/'shards'/sid/'EXPORT_LAYOUT.json').read_text())['header_member_bytes'] for sid in ordered}
    events=None
    for name,_ in EXPORTS:
        paths=[out/'shards'/sid/name for sid in ordered]
        if name in CONCATENATED:
            _concatenate_shards(paths,[layouts[sid][name] for sid in ordered],out/name)
        else:
            written=_merge_shards(paths,out/name,MERGED[name],deduplicate=(name=='events.tsv.gz'))
            if name=='events.tsv.gz':events=written
    parts=[json.loads((out/'shards'/sid/'SUMMARY.json').read_text()) for sid in ordered]
    actions=collections.Counter()
    for part in parts:actions.update(part['actions'])
    summary=dict(source_count=len(config['sources']),unique_source_reads=sum(p['unique_source_reads'] for p in parts),
                 events=events,evidence_rows=sum(p['evidence_rows'] for p in parts),actions=dict(sorted(actions.items())),
                 removed_standard_reads=sum(int(d['removed_reads']) for d in deltas),counting_unit=COUNTING_UNIT,topology=TOPOLOGY)
    if sum(summary['actions'].values())!=summary['unique_source_reads']:raise ValueError('Read partition failed')
    if summary['removed_standard_reads']!=sum(p['removed_standard_reads'] for p in parts):raise ValueError('Count delta conservation failed')
    views=out/SHARD_VIEW
    _concatenate_shards([out/'shards'/sid/NATIVE_ELIGIBLE for sid in ordered],[layouts[sid][NATIVE_ELIGIBLE] for sid in ordered],
                        _fresh(views/NATIVE_ELIGIBLE))
    view=merge_event_evidence([out/'shards'/sid/VIEW_DATABASE for sid in ordered],views/VIEW_DATABASE)
    if view['events']!=events or view['support']!=summary['evidence_rows']:
        raise ValueError(f'Event evidence view disagrees with the merged tables: {view}')
    atomic_json(out/'SUMMARY.json',summary)
    files=[p for p in out.iterdir() if p.is_file()]+[views/NATIVE_ELIGIBLE,views/VIEW_DATABASE]
    files+=list((root/'integrated/standard/samples').glob('*/*.h5ad'))
    receipt(done,config,{},files,status='COMPLETE',summary=summary,ledger_mode='source_shards',
            shards={sid:str(out/'shards'/sid/'COMPLETE.json') for sid in ordered})
    return summary
