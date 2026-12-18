"""Stage and validate lipid-only CellRef2 updates; never edits served originals.

SQLite guards reject non-lipid differential writes. Fast arrays are rebuilt by
copying all non-lipid feature slices byte-for-byte and replacing lipid slices.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import shutil
import sqlite3
import time

import anndata as ad
import numpy as np
import pandas as pd

ROOT=Path('/data/salomonis2/LungMAP/CellRef2')
WORK=ROOT/'model_updates/rna2lipid_lipidCPTT_20261126'
SOURCE=ROOT/'backend_v8_repaired'
STAGE=WORK/'release'
SHA='4753b09db27ccb4f628751aa35427641e0e012e854ee6a650596070c840158ad'
MODEL_ID='rna2lipid:sha256:91648644188242bd3965e5dfa3928a91e6b794b5b9d49479972674d5186f5c4c'


def dump(path,value):
    Path(path).write_text(json.dumps(value,indent=2,default=str,allow_nan=False)+'\n')


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()


def table_hash(db,table):
    h=hashlib.sha256();n=0
    for row in db.execute('SELECT * FROM "'+table+'" ORDER BY rowid'):
        h.update(json.dumps(row,separators=(',',':'),default=str).encode());n+=1
    return {'rows':n,'sha256':h.hexdigest()}


def install_write_guards(db,ids):
    for operation,prefix in [('DELETE','OLD'),('UPDATE','OLD'),('INSERT','NEW')]:
        condition=f'{prefix}.feature_id NOT IN ({ids})'
        if operation=='UPDATE':condition+=f' OR NEW.feature_id NOT IN ({ids})'
        db.execute(f"CREATE TRIGGER lipid_refresh_guard_{operation} BEFORE {operation} ON differential WHEN {condition} BEGIN SELECT RAISE(ABORT,'Non-lipid differential modification forbidden'); END")


def stage_database():
    STAGE.mkdir(exist_ok=True)
    path=STAGE/'cellref2_backend.sqlite'
    if path.exists():raise ValueError('Staged database already exists; preserve it and reconcile before repeating')
    expected=(WORK/'frozen/expected_contrasts.txt').read_text().splitlines()
    assert len(expected)==118
    records=[]
    for contrast in expected:
        p=WORK/'differentials'/contrast/'COMPLETE.json'
        if not p.exists():raise ValueError('Incomplete required contrast: '+contrast)
        m=json.loads(p.read_text());assert m['model_sha256']==SHA
        assert {r['unit'] for r in m['records']}=={'PB','MC'}
        records.extend((contrast,r) for r in m['records'])
    source_path=SOURCE/'cellref2_backend.sqlite';source=sqlite3.connect('file:'+str(source_path)+'?mode=ro',uri=True)
    db=sqlite3.connect(path);source.backup(db)
    db.execute('PRAGMA synchronous=OFF');db.execute('PRAGMA journal_mode=OFF')
    preserved=[r[0] for r in source.execute("SELECT name FROM sqlite_master WHERE type='table' AND name NOT IN ('differential','analysis_coverage','analysis_preferred_unit','sqlite_stat1')")]
    before={table:table_hash(source,table) for table in preserved}
    features=dict(source.execute("SELECT name,feature_id FROM feature WHERE modality='lipid'"))
    bundle=ad.read_h5ad(WORK/'predictions/real_PB_v12.h5ad',backed='r');panel=list(bundle.var_names);bundle.file.close()
    assert len(features)==len(panel)==202 and set(features)==set(panel)
    ids=','.join(map(str,features.values()));nonlipid_before=source.execute(f'SELECT count(*) FROM differential WHERE feature_id NOT IN ({ids})').fetchone()[0]
    original_columns=[v[1] for v in source.execute('PRAGMA table_info(differential)')]
    # Enforce the update's declared boundary, rather than relying on comments.
    install_write_guards(db,ids)
    for key in ['model_version_id','model_sha256','model_input_scale','model_release_id']:
        if key not in [v[1] for v in db.execute('PRAGMA table_info(differential)')]:db.execute('ALTER TABLE differential ADD COLUMN '+key+' TEXT')
    db.execute('''CREATE TABLE IF NOT EXISTS lipid_model_release (
        model_sha256 TEXT PRIMARY KEY, model_version_id TEXT, version TEXT, RNA_input_scale TEXT,
        target_scale TEXT, recorded_at TEXT, metadata_json TEXT)''')
    db.execute('INSERT OR REPLACE INTO lipid_model_release VALUES (?,?,?,?,?,?,?)',(SHA,MODEL_ID,'v1.2','log2(CP10k + 1)','log2p1_lipid_CPTT',time.strftime('%Y-%m-%dT%H:%M:%S'),json.dumps({'profiles':45,'RNA_inputs':1303,'lipids':202,'profile_roles':{'differential':'real_unmixed','database_expression':'controlled_access_compliant_release'},'source':'model_updates/rna2lipid_v1_2_20261126','BH_family':202,'fold':'ratio of arithmetic means of lipid CPTT; no fold pseudocount'})))
    cids=dict(db.execute('SELECT name,contrast_id FROM contrast'));pids=dict(db.execute('SELECT name,population_id FROM population'))
    coverage=[];total=0
    for contrast,r in records:
        unit='pseudobulk' if r['unit']=='PB' else 'metacell';status=r['status'];cid=cids[contrast]
        if status not in ['ok','underpowered']:
            coverage.append({'contrast':contrast,'unit':unit,'status':status,'replaced':False});continue
        folder=WORK/'differentials'/contrast/r['unit'];file=folder/'DEG_detailed_CASE_vs_CONTROL.tsv'
        frame=pd.read_csv(file,sep='\t') if file.exists() else pd.DataFrame()
        db.execute(f'DELETE FROM differential WHERE contrast_id=? AND replicate_unit=? AND feature_id IN ({ids})',(cid,unit))
        for pop in r['tested_populations']:
            if pop not in pids:raise ValueError('New unresolved population identity: '+pop)
        if len(frame):
            assert set(frame.gene)<=set(panel) and set(frame.population)<=set(r['tested_populations'])
            assert frame.pval.between(0,.05,inclusive='left').all() and frame.fdr.between(0,1).all()
            if not np.isfinite(frame[['log2fc','pval','fdr','case_mean_expr','control_mean_expr']]).all().all():raise ValueError('Nonfinite database statistics')
            values=[(cid,features[x.gene],pids[x.population],float(x.log2fc),float(x.pval),float(x.fdr),int(x.n_case),int(x.n_control),float(x.case_mean_expr),float(x.control_mean_expr),'adjacent_state' if '__vs__' in x.population else 'standard',unit,'v8','eBayes' if unit=='pseudobulk' else 'wilcoxon',MODEL_ID,SHA,'log2(CP10k + 1)','hs_lung_CPTT_v1_2_20261126') for x in frame.itertuples()]
            db.executemany('''INSERT INTO differential (contrast_id,feature_id,population_id,log2fc,pval,fdr,n_case,n_control,case_mean,control_mean,source,replicate_unit,analysis_version,statistical_method,model_version_id,model_sha256,model_input_scale,model_release_id) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)''',values)
        inserted=len(frame);total+=inserted
        db.execute("DELETE FROM analysis_coverage WHERE contrast_key=? AND replicate_unit=? AND modality='lipid'",(contrast,unit))
        db.execute('INSERT INTO analysis_coverage VALUES (?,?,?,?,?,?,?)',(contrast,unit,'lipid','replaced' if inserted else 'tested_empty',json.dumps(r['tested_populations']),inserted,'CPTT v1.2; REAL unmixed profiles; all 202 lipids BH corrected; no abundance filter'))
        for pop in r['tested_populations']:
            preferred=db.execute("SELECT replicate_unit FROM analysis_preferred_unit WHERE contrast_id=? AND population_id=? AND modality='lipid'",(cid,pids[pop])).fetchone()
            if unit=='pseudobulk' or preferred is None:db.execute("INSERT OR REPLACE INTO analysis_preferred_unit VALUES (?,?,'lipid',?)",(cid,pids[pop],unit))
        coverage.append({'contrast':contrast,'unit':unit,'status':status,'replaced':True,'rows':inserted,'tested_populations':len(r['tested_populations'])})
        db.commit()
    nonlipid_after=db.execute(f'SELECT count(*) FROM differential WHERE feature_id NOT IN ({ids})').fetchone()[0]
    assert nonlipid_after==nonlipid_before
    for table,expected_table in before.items():
        actual=table_hash(db,table)
        if actual!=expected_table:raise ValueError('Protected metadata table changed: '+table)
    assert db.execute('SELECT count(*) FROM differential WHERE model_sha256=?',(SHA,)).fetchone()[0]==total
    for operation in ['DELETE','UPDATE','INSERT']:db.execute('DROP TRIGGER lipid_refresh_guard_'+operation)
    db.commit();assert db.execute('PRAGMA quick_check').fetchone()[0]=='ok'
    db.close();source.close()
    dump(STAGE/'database_validation.json',{'source':str(source_path),'staged_database':str(path),'all_118_contrasts_accounted':True,'records':coverage,'new_lipid_rows':total,'nonlipid_rows_before':nonlipid_before,'nonlipid_rows_after':nonlipid_after,'nonlipid_write_guards_enforced':True,'protected_metadata_tables':before,'model_sha256':SHA,'model_version_id':MODEL_ID,'quick_check':'ok','analysis_version_note':'v8 denotes the retained analysis generation; exact model version is recorded separately in each lipid row.'})
    print('Staged database validated:',total,'new lipid rows; nonlipid rows preserved',nonlipid_before,flush=True)


def build_fast():
    source=SOURCE/'fast';out=STAGE/'fast'
    if out.exists():raise ValueError('Staged fast index already exists; preserve it')
    out.mkdir();dims=json.loads((source/'dims.json').read_text());old_ptr=np.load(source/'feature_ptr.npy',mmap_mode='r')
    db=sqlite3.connect('file:'+str(STAGE/'cellref2_backend.sqlite')+'?mode=ro',uri=True)
    fields=['contrast','population','log2fc','neglog10fdr','n_case','n_control','case_mean','control_mean','source','pval','exact_fdr','replicate_unit','analysis_version']
    arrays={name:np.load(source/(name+'.npy'),mmap_mode='r') for name in fields}
    features=dims['features'];assert [f['code'] for f in features]==list(range(len(features)))
    lipid={f['code']:f for f in features if f['modality']=='lipid'};assert len(lipid)==202
    counts=np.diff(old_ptr).astype(np.int64)
    for code,f in lipid.items():counts[code]=db.execute('SELECT count(*) FROM differential WHERE feature_id=?',(f['source_id'],)).fetchone()[0]
    ptr=np.r_[0,np.cumsum(counts)].astype(old_ptr.dtype);size=int(ptr[-1]);np.save(out/'feature_ptr.npy',ptr)
    output={name:np.lib.format.open_memmap(out/(name+'.npy'),mode='w+',dtype=a.dtype,shape=(size,)) for name,a in arrays.items()}
    cm={x['source_id']:x['code'] for x in dims['contrasts']};pm={x['source_id']:x['code'] for x in dims['populations']}
    source_codes=dims.get('source',dims.get('sources'))
    print('Fast index rows',int(old_ptr[-1]),'->',size,'source codes',str(source_codes)[:300],flush=True)
    def enum(mapping,value):
        if isinstance(mapping,dict):
            if value in mapping:return mapping[value]
            if 'values' in mapping:return mapping['values'].index(value)
        if isinstance(mapping,list):
            for i,item in enumerate(mapping):
                if item==value:return i
                if isinstance(item,dict) and item.get('name',item.get('value'))==value:return item.get('code',i)
        raise ValueError('Unresolved existing fast-index source code: '+str(value))
    start=0
    while start<len(features):
        if start not in lipid:
            stop=start+1
            while stop<len(features) and stop not in lipid:stop+=1
            lo,hi=int(old_ptr[start]),int(old_ptr[stop]);a,b=int(ptr[start]),int(ptr[stop]);assert hi-lo==b-a
            for name in fields:
                output[name][a:b]=arrays[name][lo:hi]
                # Exact comparison, including NaNs, of every copied non-lipid slice.
                for first in range(a,b,2_000_000):
                    last=min(first+2_000_000,b);orig=arrays[name][lo+first-a:lo+last-a]
                    if not np.array_equal(output[name][first:last].view(np.uint8),np.asarray(orig).view(np.uint8)):
                        raise ValueError('Non-lipid fast bytes changed: '+name)
            start=stop;continue
        f=lipid[start];rows=db.execute('SELECT contrast_id,population_id,log2fc,fdr,n_case,n_control,case_mean,control_mean,source,pval,replicate_unit,analysis_version FROM differential WHERE feature_id=? ORDER BY rowid',(f['source_id'],)).fetchall()
        lo,hi=map(int,ptr[start:start+2]);assert len(rows)==hi-lo
        for j,row in enumerate(rows,lo):
            c,p,fc,fdr,nc,nn,ca,co,src,raw,unit,version=row
            output['contrast'][j]=cm[c];output['population'][j]=pm[p]
            for name,value in [('log2fc',fc),('case_mean',ca),('control_mean',co)]:
                output[name][j]=round(float(value or 0)*1000)
            output['neglog10fdr'][j]=min(-np.log10(float(fdr) if fdr is not None and fdr>0 else (1. if fdr is None else 1e-320)),320.)
            output['n_case'][j]=nc;output['n_control'][j]=nn;output['source'][j]=enum(source_codes,src)
            output['pval'][j]=raw if raw is not None else np.nan;output['exact_fdr'][j]=fdr if fdr is not None else np.nan
            output['replicate_unit'][j]={'unknown':0,'pseudobulk':1,'metacell':2}[unit];output['analysis_version'][j]=0 if version=='legacy' else 1
        start+=1
    for a in output.values():a.flush()
    exclude={name+'.npy' for name in fields}|{'feature_ptr.npy','dims.json'}
    for p in source.iterdir():
        if p.name not in exclude and p.is_file():shutil.copy2(p,out/p.name)
    dims['rows']=size;dims['analysis_coverage']=[dict(zip([x[1] for x in db.execute('PRAGMA table_info(analysis_coverage)')],r)) for r in db.execute('SELECT * FROM analysis_coverage')]
    dims['analysis_preferred_unit']=[dict(zip(['contrast_id','population_id','modality','replicate_unit'],r)) for r in db.execute('SELECT * FROM analysis_preferred_unit')]
    dims['lipid_model']={'version':'v1.2','model_version_id':MODEL_ID,'bundle_sha256':SHA,'input_scale':'log2(CP10k + 1)','target_scale':'native_relative_log2','expression_scale':'log2p1','lipid_units':'CPTT','normalization_total':10000}
    dump(out/'dims.json',dims);db.close()
    dump(STAGE/'fast_validation.json',{'source':str(source),'rows_before':int(old_ptr[-1]),'rows_after':size,'all_nonlipid_array_slices_byte_identical':True,'all_original_dimension_codes_preserved':True,'lipid_feature_slices':202,'model_sha256':SHA})


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('task',choices=['database','fast']);a=p.parse_args()
    stage_database() if a.task=='database' else build_fast()
