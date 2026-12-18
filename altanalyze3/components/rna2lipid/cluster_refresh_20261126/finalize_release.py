"""Finalize staged lipid store pointers and publish a checksum manifest, not online."""
from pathlib import Path
import json
import sqlite3
import os
import shutil
import time
import numpy as np
from run_refresh import ROOT, WORK, SHA, dump, digest

STAGE=WORK/'release'


def main():
    required=['database_validation.json','fast_validation.json','final_database_parity.json','public_expression_validation.json','public_DE_validation.json']
    for name in required:assert json.loads((STAGE/name).read_text())['model_sha256']==SHA
    raw=json.loads((WORK/'validation/COPD_real_raw_membership.json').read_text())
    assert raw['multiple_donor_metacells']==raw['multiple_sample_metacells']==raw['unmatched_member_cells']==0
    assert raw['raw_reconstructed_metacells']==12
    scales=json.loads((WORK/'validation/COPD_all_profile_scale_equivalence.json').read_text())
    assert [r['rows'] for r in scales['records']]==[84646,4781]
    de=json.loads((WORK/'validation/all_differential_panels.json').read_text());assert de['expected_contrasts']==118 and de['unit_records']==236
    parity=json.loads((WORK/'validation/prior_method_and_replicate_ID_parity.json').read_text());assert parity['identical_case_control_ID_sets'] and parity['population_unit_contexts']==578
    ipf=json.loads((WORK/'validation/IPF_states/VERIFICATION.json').read_text());assert ipf['model_sha256']==SHA
    dbpath=Path(os.environ.get('LIPID_DB_LOCAL_COPY',str(STAGE/'cellref2_backend.sqlite')))
    db=sqlite3.connect(dbpath);old=sqlite3.connect('file:'+str(ROOT/'backend_v8_repaired/cellref2_backend.sqlite')+'?mode=ro',uri=True)
    original=old.execute("SELECT * FROM store WHERE name NOT LIKE 'lipid_%' ORDER BY name").fetchall()
    prefix=ROOT/'lungchat_release/molecule/Hs-Lung-CellRef2-lipid/Hs-Lung-CellRef2-lipid-molecules'
    entries=[('lipid_expression','expr_data.npy','native relative log2 lipid predictions, public compliant profiles'),('lipid_expression_index','expr_indices.npy','public metacell index per predicted value'),('lipid_expression_offset','expr_indptr.npy','lipid feature offsets'),('lipid_abundance_mean','stats_mean.npy','arithmetic mean native-log2 prediction per cell state'),('lipid_abundance_frac','stats_frac.npy','fraction with finite prediction, no detection threshold'),('lipid_abundance_n','stats_n.npy','public metacells per cell state')]
    for name,suffix,note in entries:
        staged=STAGE/'molecule/Hs-Lung-CellRef2-lipid'/('Hs-Lung-CellRef2-lipid-molecules_'+suffix);arr=np.load(staged,mmap_mode='r')
        db.execute('INSERT OR REPLACE INTO store VALUES (?,?,?,?,?,?)',(name,'npy',str(prefix)+'_'+suffix,str(arr.shape),str(arr.dtype),note+'; CPTT v1.2; model SHA256 '+SHA))
    assert original==db.execute("SELECT * FROM store WHERE name NOT LIKE 'lipid_%' ORDER BY name").fetchall()
    db.commit();assert db.execute('PRAGMA quick_check').fetchone()[0]=='ok';db.close();old.close()
    if dbpath!=STAGE/'cellref2_backend.sqlite':
        temporary=STAGE/'cellref2_backend.sqlite.final'
        shutil.copyfile(dbpath,temporary)
        assert digest(dbpath)==digest(temporary),'Local worker database copy-back changed bytes'
        os.replace(temporary,STAGE/'cellref2_backend.sqlite')
    dump(STAGE/'store_pointer_validation.json',{'model_sha256':SHA,'only_lipid_store_entries_updated':True,'nonlipid_store_entries_identical':True,'updated_entries':[r[0] for r in entries]})
    # A receipt contains no private donor/cell identifiers. The private source
    # membership table and selected-replicate files stay on the cluster.
    files=[]
    roots=[STAGE/'cellref2_backend.sqlite',STAGE/'fast',STAGE/'molecule',STAGE/'pseudobulk']
    for root in roots:
        paths=sorted(root.rglob('*')) if root.is_dir() else [root]
        for p in paths:
            if p.is_file():files.append({'relative_path':str(p.relative_to(STAGE)),'bytes':p.stat().st_size,'sha256':digest(p),'mtime_ns':p.stat().st_mtime_ns})
    dump(STAGE/'activation_manifest.json',{'release':'lung_CPTT_v1.2_20261126','model_sha256':SHA,'generated_at_UTC':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),'source_database':json.loads((WORK/'source_database_hash.json').read_text()),'source_fast_files':json.loads((WORK/'source_fast_hashes.json').read_text()),'files':files,'checks':required+['store_pointer_validation.json'],'scientific_validation':{'REAL_MC':230057,'REAL_PB':26639,'public_MC':228827,'public_PB':17586,'contrasts':118,'lipids':202,'RNA_genes':1303},'online_deployment':False,'public_profiles_used_for_differentials':False})
    print('Final staged manifest:',len(files),'files',sum(p['bytes'] for p in files),'bytes',flush=True)


if __name__=='__main__':main()
