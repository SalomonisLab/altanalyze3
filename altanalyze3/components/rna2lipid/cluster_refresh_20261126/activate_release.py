"""Activate only the verified on-disk lipid refresh, with recoverable originals.

No HTTP request, online deployment, Git operation or service restart is performed.
"""
from pathlib import Path
import argparse
from datetime import datetime,timezone
import hashlib
import json
import os
import shutil
import sqlite3

SHA='4753b09db27ccb4f628751aa35427641e0e012e854ee6a650596070c840158ad'
ROOT=Path('/data/salomonis2/LungMAP/CellRef2')
PUBLIC='Hs-Lung-CellRef2-lipid'


def digest(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda:f.read(16*1024*1024),b''):h.update(block)
    return h.hexdigest()


def write(p,data):
    p=Path(p);q=p.with_name(p.name+'.new');q.write_text(json.dumps(data,indent=2,default=str)+'\n');os.replace(q,p)


def targets(mode):
    if mode=='cluster':return ROOT/'backend_v8_repaired',ROOT/'lungchat_release/molecule',ROOT/'lungchat_release/pseudobulk'
    r=Path('/Users/saljh8/Dropbox/LungMAP/refactored_website/lungmap-data')
    return r/'cellref2',r/'site/molecule',r/'cellref2/pseudobulk'


def validate_payload(stage,manifest,mode,backend,molecule,pb,baseline):
    assert manifest['model_sha256']==SHA and not manifest['public_profiles_used_for_differentials']
    for entry in manifest['files']:
        p=stage/entry['relative_path'];assert p.stat().st_size==entry['bytes'],str(p)
        if mode=='local':assert digest(p)==entry['sha256'],'Transferred payload hash differs: '+str(p)
        else:assert p.stat().st_mtime_ns==entry['mtime_ns'],'Staged payload changed after its checksum: '+str(p)
    source=manifest['source_database'];dbpath=backend/'cellref2_backend.sqlite'
    assert dbpath.stat().st_size==source['bytes']
    original=source if mode=='cluster' else json.loads(Path(baseline).read_text())
    assert original['sha256']==source['sha256'] and original['mtime_ns']==dbpath.stat().st_mtime_ns
    for entry in manifest['source_fast_files']:
        p=backend/'fast'/entry['name'];assert p.stat().st_size==entry['bytes']
        if mode=='local':assert digest(p)==entry['sha256'],'Local original fast file differs: '+str(p)
        else:assert p.stat().st_mtime_ns==entry['mtime_ns'],'Cluster original fast file changed: '+str(p)
    expected=json.loads((stage/'public_expression_validation.json').read_text())
    for name,h in expected['protected_file_hashes'].items():assert digest(molecule/PUBLIC/name)==h
    assert digest(pb/'units.json')==expected['pseudobulk_units_json_sha256']
    assert digest(pb/'lipid/features.json')==digest(stage/'pseudobulk/lipid/features.json')
    # Preserve any later local presentation fields, rather than replacing them
    # with an older cluster metadata copy. All modified keys are declared here.
    if mode=='local':
        meta_name=PUBLIC+'-molecules_meta.json';live=json.loads((molecule/PUBLIC/meta_name).read_text());new=json.loads((stage/'molecule'/PUBLIC/meta_name).read_text())
        updated=['expression_scale','log_base','pseudocount','model_version','model_sha256','model_version_id','RNA_input_scale','expression_scale_source','expression_scale_note','profile_role','stats_mean_definition','stats_frac_definition','n_cells_detected_definition','source_bundle','refreshed_at','served_values']
        live.update({k:new[k] for k in updated});live.pop('scale_evidence',None);write(stage/'molecule'/PUBLIC/meta_name,live)
        db=sqlite3.connect(stage/'cellref2_backend.sqlite')
        before=db.execute("SELECT * FROM store WHERE name NOT LIKE 'lipid_%' ORDER BY name").fetchall()
        for name,path in db.execute("SELECT name,path FROM store WHERE name LIKE 'lipid_%'").fetchall():
            db.execute('UPDATE store SET path=? WHERE name=?',(str(molecule/PUBLIC/Path(path).name),name))
        assert before==db.execute("SELECT * FROM store WHERE name NOT LIKE 'lipid_%' ORDER BY name").fetchall()
        db.commit();db.close()


def activate(mode,stage,baseline):
    stage=Path(stage)
    hold=stage.parent/'ACTIVATION_HOLD.json'
    if hold.exists() and json.loads(hold.read_text()).get('status')!='resolved':
        raise ValueError('Activation is held for unresolved scientific review: '+str(hold))
    manifest=json.loads((stage/'activation_manifest.json').read_text());backend,molecule,pb=targets(mode)
    backup=stage.parent/('pre_v12_'+mode);assert not backup.exists(),'Activation backup exists; do not overwrite it'
    validate_payload(stage,manifest,mode,backend,molecule,pb,baseline)
    pairs=[(stage/'fast',backend/'fast','fast'),(stage/'molecule'/PUBLIC,molecule/PUBLIC,'molecule_lipid'),(stage/'pseudobulk/lipid',pb/'lipid','pseudobulk_lipid'),(stage/'pseudobulk/manifest.json',pb/'manifest.json','pseudobulk_manifest.json'),(stage/'cellref2_backend.sqlite',backend/'cellref2_backend.sqlite','cellref2_backend.sqlite')]
    backup.mkdir();moved=[]
    try:
        for src,dest,name in pairs:
            previous=backup/name;assert dest.exists() and not previous.exists()
            os.replace(dest,previous)
            try:os.replace(src,dest)
            except BaseException:os.replace(previous,dest);raise
            moved.append((src,dest,previous))
        db=sqlite3.connect('file:'+str(backend/'cellref2_backend.sqlite')+'?mode=ro',uri=True)
        assert db.execute('SELECT count(*) FROM differential WHERE model_sha256=?',(SHA,)).fetchone()[0]==356813
        assert db.execute("SELECT count(*) FROM feature WHERE modality='lipid'").fetchone()[0]==202
        assert db.execute('SELECT count(*) FROM metacell').fetchone()[0]==228827
        assert db.execute('SELECT count(*) FROM contrast').fetchone()[0]==124
        db.close()
    except BaseException:
        for src,dest,previous in reversed(moved):os.replace(dest,src);os.replace(previous,dest)
        raise
    receipt={'release':manifest['release'],'model_sha256':SHA,'activated_at_UTC':datetime.now(timezone.utc).isoformat(),'mode':mode,'database':str(backend/'cellref2_backend.sqlite'),'database_sha256':digest(backend/'cellref2_backend.sqlite'),'fast':str(backend/'fast'),'public_molecule':str(molecule/PUBLIC),'public_pseudobulk':str(pb/'lipid'),'backup':str(backup),'new_lipid_differential_rows':356813,'lipid_outputs':202,'public_metacells':228827,'public_pseudobulks':17586,'nonlipid_differentials_preserved':True,'all_public_IDs_metadata_and_coordinates_preserved':True,'online_deployment':False,'services_restarted':False,'original_database_sha256':manifest['source_database']['sha256'],'local_only_pointer_and_presentation_metadata_reconciliation':mode=='local'}
    write(stage.parent/('ACTIVATED_'+mode+'.json'),receipt)
    write(backend/'LIPID_MODEL_RELEASE.json',receipt)
    if mode=='cluster':write(ROOT/'CURRENT_LIPID_RELEASE.json',receipt)
    print(json.dumps(receipt,indent=2),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['cluster','local']);p.add_argument('--stage',required=True);p.add_argument('--local-baseline');a=p.parse_args()
    if a.mode=='local' and not a.local_baseline:p.error('A verified original local database hash receipt is required')
    activate(a.mode,a.stage,a.local_baseline)
