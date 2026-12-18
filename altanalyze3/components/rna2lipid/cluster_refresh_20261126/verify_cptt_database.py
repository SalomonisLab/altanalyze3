"""Independent SQL/fast lipid parity and preservation checks before activation."""
from pathlib import Path
import json
import sqlite3
import os
import numpy as np
import pandas as pd
from run_cptt_refresh import ROOT, WORK, SHA, dump, digest

STAGE=WORK/'release'


def main():
    validation=json.loads((STAGE/'database_validation.json').read_text());assert validation['model_sha256']==SHA
    fast=json.loads((STAGE/'fast_validation.json').read_text());assert fast['all_nonlipid_array_slices_byte_identical']
    db=sqlite3.connect('file:'+os.environ.get('LIPID_DB_LOCAL_COPY',str(STAGE/'cellref2_backend.sqlite'))+'?mode=ro',uri=True)
    old=sqlite3.connect('file:'+str(ROOT/'backend_v8_repaired/cellref2_backend.sqlite')+'?mode=ro',uri=True)
    for table in ['analysis_coverage','analysis_preferred_unit']:
        a=old.execute("SELECT * FROM "+table+" WHERE modality!='lipid' ORDER BY rowid").fetchall()
        b=db.execute("SELECT * FROM "+table+" WHERE modality!='lipid' ORDER BY rowid").fetchall()
        assert a==b,table+' changed another modality'
    dims=json.loads((STAGE/'fast/dims.json').read_text());ptr=np.load(STAGE/'fast/feature_ptr.npy',mmap_mode='r')
    fields=['contrast','population','log2fc','neglog10fdr','n_case','n_control','case_mean','control_mean','source','pval','exact_fdr','replicate_unit','analysis_version']
    arrays={k:np.load(STAGE/f'fast/{k}.npy',mmap_mode='r') for k in fields}
    cm={r['source_id']:r['code'] for r in dims['contrasts']};pm={r['source_id']:r['code'] for r in dims['populations']};sources=dims['sources']
    checked=0;maxerr=0.
    for f in dims['features']:
        if f['modality']!='lipid':continue
        code=f['code'];lo,hi=map(int,ptr[code:code+2]);rows=db.execute('SELECT contrast_id,population_id,log2fc,fdr,n_case,n_control,case_mean,control_mean,source,pval,replicate_unit,analysis_version FROM differential WHERE feature_id=? ORDER BY rowid',(f['source_id'],)).fetchall()
        assert len(rows)==hi-lo;checked+=len(rows)
        for j,k in [(2,'log2fc'),(6,'case_mean'),(7,'control_mean')]:
            values=np.asarray([r[j] or 0 for r in rows],float);scaled=np.rint(values*1000)
            limits=np.iinfo(arrays[k].dtype);assert (scaled>=limits.min).all() and (scaled<=limits.max).all()
            np.testing.assert_array_equal(arrays[k][lo:hi],scaled)
            if len(values):maxerr=max(maxerr,float(abs(arrays[k][lo:hi].astype(float)/1000-values).max()))
        for j,k,mapping in [(0,'contrast',cm),(1,'population',pm),(8,'source',{x:i for i,x in enumerate(sources)}),(10,'replicate_unit',{'unknown':0,'pseudobulk':1,'metacell':2}),(11,'analysis_version',{'legacy':0,'v8':1})]:
            np.testing.assert_array_equal(arrays[k][lo:hi],[mapping[r[j]] for r in rows])
        for j,k in [(3,'exact_fdr'),(9,'pval')]:
            np.testing.assert_array_equal(arrays[k][lo:hi],np.asarray([r[j] if r[j] is not None else np.nan for r in rows],dtype=arrays[k].dtype))
        for j,k in [(4,'n_case'),(5,'n_control')]:
            values=np.asarray([r[j] for r in rows]);limits=np.iinfo(arrays[k].dtype);assert values.min(initial=0)>=limits.min and values.max(initial=0)<=limits.max
            np.testing.assert_array_equal(arrays[k][lo:hi],values)
        fdr=np.asarray([r[3] if r[3] is not None else 1 for r in rows]);approx=np.minimum(-np.log10(np.where(fdr>0,fdr,1e-320)),320).astype(arrays['neglog10fdr'].dtype)
        np.testing.assert_array_equal(arrays['neglog10fdr'][lo:hi],approx)
    assert maxerr<=.0005000001
    bycontrast=[]
    for r in validation['records']:
        if not r['replaced']:continue
        unit='PB' if r['unit']=='pseudobulk' else 'MC';folder=WORK/'differentials'/r['contrast']/unit
        tests=pd.read_csv(folder/'all_202_tests.tsv.gz',sep='\t');sig=tests[tests.pval.lt(.05)&tests.log2fc.abs().gt(0)]
        saved=pd.read_sql_query('''SELECT p.name AS population,f.name AS gene,d.log2fc,d.pval,d.fdr,d.n_case,d.n_control,d.case_mean,d.control_mean FROM differential d JOIN feature f USING(feature_id) JOIN population p USING(population_id) JOIN contrast c USING(contrast_id) WHERE c.name=? AND d.replicate_unit=? AND d.model_sha256=?''',db,params=(r['contrast'],r['unit'],SHA))
        a=sig.set_index(['population','gene']).sort_index();b=saved.set_index(['population','gene']).sort_index()
        assert a.index.equals(b.index) and len(a)==r['rows']
        for original,column in [('log2fc','log2fc'),('pval','pval'),('fdr','fdr'),('n_case','n_case'),('n_control','n_control'),('case_mean_expr','case_mean'),('control_mean_expr','control_mean')]:np.testing.assert_array_equal(a[original],b[column])
        bycontrast.append({'contrast':r['contrast'],'unit':r['unit'],'rows':len(b)})
    integrity=db.execute('PRAGMA quick_check').fetchall();assert integrity==[('ok',)]
    dump(STAGE/'final_database_parity.json',{'model_sha256':SHA,'all_202_fast_feature_slices_verified_against_SQL':True,'lipid_rows_in_fast_and_SQL':checked,'max_quantized_log2_error':maxerr,'raw_p_and_BH_exact_arrays_preserved':True,'nonlipid_coverage_and_preferred_unit_rows_unchanged':True,'new_rows_independently_match_all_tests_significance_gate':True,'new_rows':sum(r['rows'] for r in bycontrast),'quick_check':'ok','records':bycontrast})
    print('Independent database/fast parity passed:',checked,'lipid rows',flush=True)


if __name__=='__main__':main()
