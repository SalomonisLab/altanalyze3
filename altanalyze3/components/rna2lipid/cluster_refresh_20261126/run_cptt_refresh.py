"""Full-coverage CPTT inference and original cellHarmony tests on LSF.

REAL profiles alone enter DE. Public profiles preserve the release row order.
No source model, raw input, served database or existing expression store is edited.
"""
from pathlib import Path
import argparse
import hashlib
import importlib.util
import json
import os
import sys
import time

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.special import logsumexp
from statsmodels.stats.multitest import multipletests
from threadpoolctl import threadpool_limits

ROOT=Path('/data/salomonis2/LungMAP/CellRef2')
WORK=ROOT/'model_updates/rna2lipid_lipidCPTT_20261126'
SHA='4753b09db27ccb4f628751aa35427641e0e012e854ee6a650596070c840158ad'
MISSING_ALLOWED={'GPX1','JMJD7-PLA2G4B'}


def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()


def dump(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(value,indent=2,default=str,allow_nan=False)+'\n')


def model():
    source_manifest=WORK/'frozen/SOURCE_SHA256.json'
    for name,expected in json.loads(source_manifest.read_text()).items():
        if digest(WORK/'frozen'/name)!=expected:raise ValueError('Frozen method/source changed: '+name)
    from altanalyze3.components.rna2lipid import load_bundle
    b=load_bundle()
    assert b.metadata['model_object_class']=='lung_single_cell_CPTT'
    assert digest(b.bundle_path)==SHA and len(b.input_genes)==1303 and len(b.output_lipids)==202
    assert b.metadata['RNA_input_scale']=='log2(CP10k + 1)'
    return b


def align_genes(genes,b):
    if len(set(genes))!=len(genes):raise ValueError('Duplicate RNA gene identities')
    positions=pd.Index(genes).get_indexer(b.input_genes)
    missing=[g for g,p in zip(b.input_genes,positions) if p<0]
    if not set(missing)<=MISSING_ALLOWED:
        raise ValueError('New unresolved required RNA genes; do not omit: '+str(missing))
    return positions,missing


def read_rows(handle,start,stop):
    x=handle['X']
    if not isinstance(x,h5py.Group):return np.asarray(x[start:stop])
    encoding=x.attrs.get('encoding-type','csr_matrix')
    if isinstance(encoding,bytes):encoding=encoding.decode()
    if encoding!='csr_matrix':raise ValueError('Unsupported source matrix encoding '+encoding)
    ptr=x['indptr'][start:stop+1];lo,hi=int(ptr[0]),int(ptr[-1]);shape=tuple(x.attrs['shape'])
    return sparse.csr_matrix((x['data'][lo:hi],x['indices'][lo:hi],ptr-lo),shape=(stop-start,shape[1]))


def infer_real(unit):
    b=model();name='mc_persample' if unit=='MC' else 'pbsample_ALL'
    source=ROOT/f'inputs/cellref2_v8_{name}_log2cp10k.h5ad'
    obj=ad.read_h5ad(source,backed='r')
    assert str(obj.uns.get('normalization'))=='log2(1 + counts per 10,000)'
    expected=230057 if unit=='MC' else 26639
    assert obj.n_obs==expected and obj.obs_names.is_unique
    inventory=json.loads((WORK/'source_inventory.json').read_text())
    reviewed=next(v for v in inventory['h5ad'] if v['path']==str(source))
    identity=hashlib.sha256(json.dumps(list(map(str,obj.obs_names)),separators=(',',':')).encode()).hexdigest()
    assert identity==reviewed['ordered_row_hash']
    positions,missing=align_genes(list(map(str,obj.var_names)),b)
    result=np.empty((obj.n_obs,202),dtype=np.float32)
    with h5py.File(source,'r') as handle,threadpool_limits(limits=2):
        for start in range(0,obj.n_obs,2048):
            stop=min(start+2048,obj.n_obs);raw=read_rows(handle,start,stop)
            x=np.zeros((stop-start,1303),dtype=float);valid=positions>=0
            block=raw[:,positions[valid]];x[:,valid]=block.toarray() if sparse.issparse(block) else block
            pred=b.predict_from_dataframe(pd.DataFrame(x,columns=b.input_genes), output_space="model").predictions
            if not np.isfinite(pred.to_numpy()).all():raise ValueError('Nonfinite predictions; no filling or clipping')
            result[start:stop]=pred.to_numpy(dtype=np.float32)
            if start%20480==0:print('REAL',unit,stop,'/',obj.n_obs,flush=True)
    obs=obj.obs.copy();obs.index.name='observation_id'
    out=ad.AnnData(result,obs=obs,var=pd.DataFrame(index=b.output_lipids),uns={
        'expression_scale':'native_relative_log2','log1p':{'base':2.},'model_sha256':SHA,
        'profile_role':'real_unmixed_differential_input','RNA_scale':'log2(CP10k + 1)',
        'BH_policy':'full_panel_no_abundance_filter','model_provenance':{'model_version_id':b.model_provenance['model_version_id'],'model_version':'v1.2','bundle_sha256':SHA},'model_provenance_json':json.dumps(b.model_info(),default=str)})
    if unit=='PB':out.uns['pseudobulk_method']='pseudobulk'
    path=WORK/f'predictions/real_{unit}_v12.h5ad';path.parent.mkdir(exist_ok=True)
    out.write_h5ad(path,compression='lzf')
    dump(path.with_suffix('.audit.json'),{'source':str(source),'source_size':source.stat().st_size,
        'source_mtime_ns':source.stat().st_mtime_ns,'input_rows':obj.n_obs,'output_rows':out.n_obs,
        'RNA_genes':1303,'lipids':202,'missing_genes_original_API_zero_fill':missing,'model_sha256':SHA,
        'prediction_min':float(result.min()),'prediction_max':float(result.max()),
        'retained_identifiers':list(obs.index)==list(obj.obs_names),'role':'REAL only, permitted for DE'})
    obj.file.close()


def public_reference():
    import sqlite3
    folder=ROOT/'lungchat_release/molecule/Hs-Lung-CellRef2'
    prefix=folder/'Hs-Lung-CellRef2-molecules'
    meta=json.loads(Path(str(prefix)+'_meta.json').read_text())
    cats=json.loads(Path(str(prefix)+'_categories.json').read_text())
    cells=np.load(str(prefix)+'_cells.npz',allow_pickle=True)
    db=sqlite3.connect('file:'+str(ROOT/'backend_v8_repaired/cellref2_backend.sqlite')+'?mode=ro',uri=True)
    rows=db.execute('SELECT m.name,m.sample,m.study_acronym,s.short_name,m.umap_x,m.umap_y FROM metacell m JOIN cell_state s USING(cell_state_id) ORDER BY m.metacell_id').fetchall();db.close()
    assert len(rows)==meta['n_cells']==228827
    for key,col in [('sample',1),('study_acronym',2),('short_name',3)]:
        codes=cells['code__'+key];names=cats[key]
        decoded=[str(names[int(i)]) for i in codes]
        expected=['' if r[col] is None else str(r[col]) for r in rows]
        if decoded!=expected:raise ValueError('Public bundle/database row metadata differ for '+key)
    # Stable cell_ids are authoritative. The bundle and SQL retain distinct
    # historical UMAP projections; projection coordinates are not identifiers.
    if list(map(str,cells['cell_ids']))!=[r[0] for r in rows]:
        raise ValueError('Public bundle/database stable metacell IDs differ')
    return prefix,meta,cats,cells,rows


def infer_public_mc():
    b=model();prefix,meta,cats,cells,rows=public_reference()
    table=pd.read_csv(str(prefix)+'_genes.tsv',sep='\t');genes=table.symbol.astype(str).tolist()
    gene_rows={}
    for i,g in enumerate(genes):gene_rows.setdefault(g,[]).append(i)
    missing=[g for g in b.input_genes if g not in gene_rows]
    if not set(missing)<=MISSING_ALLOWED:raise ValueError('New unmatched public genes: '+str(missing))
    data=np.load(str(prefix)+'_expr_data.npy',mmap_mode='r')
    indices=np.load(str(prefix)+'_expr_indices.npy',mmap_mode='r')
    ptr=np.load(str(prefix)+'_expr_indptr.npy',mmap_mode='r')
    assert len(ptr)==len(genes)+1
    x=np.zeros((len(rows),1303),dtype=np.float32)
    for col,gene in enumerate(b.input_genes):
        matches=gene_rows.get(gene,[])
        for g in matches:
            lo,hi=map(int,ptr[g:g+2]);x[indices[lo:hi],col]+=data[lo:hi]/len(matches)
    result=np.empty((len(rows),202),dtype=np.float32)
    with threadpool_limits(limits=2):
        for start in range(0,len(rows),2048):
            stop=min(start+2048,len(rows));p=b.predict_from_dataframe(pd.DataFrame(x[start:stop],columns=b.input_genes), output_space="model").predictions
            if not np.isfinite(p.to_numpy()).all():raise ValueError('Nonfinite public prediction')
            result[start:stop]=p.to_numpy(dtype=np.float32)
    obs=pd.DataFrame({'sample':[r[1] for r in rows],'study_acronym':[r[2] for r in rows],'short_name':[r[3] for r in rows]},index=[r[0] for r in rows]);obs.index.name='observation_id'
    out=ad.AnnData(result,obs=obs,var=pd.DataFrame(index=b.output_lipids),uns={
        'expression_scale':'native_relative_log2','model_sha256':SHA,
        'profile_role':'controlled_access_compliant_release_abundance_only_NOT_FOR_DE',
        'RNA_scale':'log2(CP10k + 1)','model_provenance':{'model_version_id':b.model_provenance['model_version_id'],'model_version':'v1.2','bundle_sha256':SHA},'model_provenance_json':json.dumps(b.model_info(),default=str)})
    path=WORK/'predictions/public_MC_v12.h5ad';path.parent.mkdir(exist_ok=True)
    out.write_h5ad(path,compression='lzf')
    dump(path.with_suffix('.audit.json'),{'source_prefix':str(prefix),'rows':len(obs),'lipids':202,
        'model_sha256':SHA,'missing_genes_original_API_zero_fill':missing,
        'all_public_stable_row_IDs_and_covariates_match_database':True,
        'existing_bundle_and_SQL_coordinates_preserved_without_reprojection':True,
        'prediction_min':float(result.min()),'prediction_max':float(result.max()),'differentials_permitted':False})


def infer_public_pb():
    b=model();src=ROOT/'lungchat_release/pseudobulk'
    manifest=json.loads((src/'manifest.json').read_text());units=json.loads((src/'units.json').read_text())
    prefix,meta,cats,cells,rows=public_reference()
    state_codes=cells['code__short_name'].astype(np.int64);sample_codes=cells['code__sample'].astype(np.int64)
    states=cats['short_name'];samples=cats['sample'];pair=state_codes*len(samples)+sample_codes
    present=np.unique(pair);unit_state=present//len(samples);unit_sample=present%len(samples)
    assert [states[i] for i in unit_state]==units['unit_state']
    assert [samples[i] for i in unit_sample]==units['unit_donor']
    slot=np.full(len(states)*len(samples),-1,dtype=np.int64);slot[present]=np.arange(len(present));cell_unit=slot[pair]
    n=np.bincount(cell_unit,minlength=len(present));assert list(n)==units['unit_metacells']
    obj=ad.read_h5ad(WORK/'predictions/public_MC_v12.h5ad')
    assert obj.uns['profile_role']=='controlled_access_compliant_release_abundance_only_NOT_FOR_DE'
    assert list(obj.obs_names)==[r[0] for r in rows] and list(obj.var_names)==list(b.output_lipids)
    # Approved imputed-pseudobulk method: arithmetic means of existing positive
    # linear predictions, then log2. Stable scaling retains every valid log2 value.
    prediction=np.asarray(obj.X,dtype=np.float64);means=np.empty((202,len(present)),dtype=np.float32)
    for j in range(202):
        values=prediction[:,j];shift=np.full(len(present),-np.inf);np.maximum.at(shift,cell_unit,values)
        linear=np.exp2(values-shift[cell_unit])
        summed=np.bincount(cell_unit,weights=linear,minlength=len(present))
        means[j]=(np.log2(summed/n)+shift).astype(np.float32)
    assert np.isfinite(means).all()
    folder=WORK/'predictions/public_PB_v12';folder.mkdir(parents=True,exist_ok=True)
    for state,(lo,hi) in units['state_bounds'].items():
        name=''.join(c if (c.isalnum() or c in '-_.') else '_' for c in state)+'.npy'
        old=np.load(src/'lipid'/name,mmap_mode='r');assert old.shape==(202,hi-lo)
        np.save(folder/name,means[:,lo:hi])
    dump(folder/'manifest.json',{'rows':len(present),'lipids':202,'model_sha256':SHA,
        'expression_scale':'native_relative_log2','source_units_sha256':digest(src/'units.json'),
        'source_manifest_sha256':digest(src/'manifest.json'),'aggregation':'log2 arithmetic mean of 2**existing MC prediction',
        'model_recomputed':False,'feature_panel_normalized':False,
        'profile_role':'release_abundance_only_NOT_FOR_DE','metadata_and_row_orders_unchanged':True})


def differential(index):
    import selection_v8 as select
    from cellref2_cell_states import canonical_or_fatal,crosswalk
    b=model();frozen=WORK/'frozen';registry=pd.read_csv(frozen/'registry.tsv',sep='\t',dtype=str)
    expected=(frozen/'expected_contrasts.txt').read_text().splitlines()
    assert len(expected)==118 and len(set(expected))==118
    contrast=expected[index-1];row=registry.set_index('contrast_id').loc[contrast].to_dict();row['contrast_id']=contrast
    nn3=pd.read_csv(frozen/'nn3.tsv',sep='\t',dtype=str)
    ovs=pd.read_csv(frozen/'overrides.tsv',sep='\t',dtype=str);ovs=ovs[ovs.contrast_id==contrast]
    overrides=list(dict.fromkeys((select.canon(r.cell2_disease_state),select.canon(r.cell1_reference_state)) for r in ovs.itertuples()))
    spec=importlib.util.spec_from_file_location('frozen_lipid_cellharmony',frozen/'cellHarmony_differential.py')
    engine=importlib.util.module_from_spec(spec);spec.loader.exec_module(engine)
    # Already approved full 202-lipid BH family. Original raw test functions remain intact.
    engine._independent_filter_mask=lambda x:np.ones(x.shape[1],dtype=bool)
    if not hasattr(pd.Series,'nonzero'):pd.Series.nonzero=lambda self:np.asarray(self).nonzero()
    base=WORK/'differentials'/contrast;base.mkdir(parents=True,exist_ok=True)
    manifest=[]
    for unit in ['PB','MC']:
        if str(row.get('sample_key'))=='Library':
            # Existing pipeline declares lipid profiles unavailable at library resolution.
            manifest.append({'unit':unit,'status':'not_applicable: library resolution unavailable','tested_populations':[]});continue
        minimum=3 if unit=='PB' else 5;pop='cell_state' if unit=='PB' else 'short_name'
        source=WORK/f'predictions/real_{unit}_v12.h5ad';obj=ad.read_h5ad(source)
        if obj.uns.get('profile_role')!='real_unmixed_differential_input':raise ValueError('PUBLIC/MIXED DATA MUST NEVER ENTER DE')
        assert list(obj.var_names)==list(b.output_lipids)
        obs=obj.obs.copy();obs['_row']=np.arange(len(obs));obs[pop]=obs[pop].map(select.canon)
        sub,census,reason=select.select_arms(obs,row,unit,pop,minimum,print,nn3)
        folder=base/unit;folder.mkdir(exist_ok=True)
        if sub is None:
            manifest.append({'unit':unit,'status':'unsupported: '+reason,'tested_populations':[]});continue
        counts=sub.groupby([pop,'Condition'],observed=True).size().unstack(fill_value=0)
        pairs={str(s):(str(s),str(s)) for s in counts.index if counts.loc[s].get('CASE',0)>=minimum and counts.loc[s].get('CONTROL',0)>=minimum}
        for d,r in overrides:
            if d in counts.index and r in counts.index and counts.loc[d].get('CASE',0)>=minimum and counts.loc[r].get('CONTROL',0)>=minimum:pairs[d+'__vs__'+r]=(d,r)
        all_rows=[];summary=[]
        with threadpool_limits(limits=2):
            for population,(d,r) in pairs.items():
                ca=sub[(sub[pop]==d)&sub.Condition.eq('CASE')];co=sub[(sub[pop]==r)&sub.Condition.eq('CONTROL')]
                selected=np.r_[ca._row.to_numpy(),co._row.to_numpy()];values=np.asarray(obj.X[selected],dtype=np.float64)
                conditions=pd.Categorical(['CASE']*len(ca)+['CONTROL']*len(co))
                block=ad.AnnData(values,obs=pd.DataFrame({'Condition':conditions}),var=pd.DataFrame(index=b.output_lipids),uns={'log1p':{'base':2.}})
                if unit=='PB':
                    frame,_=engine._moderated_t_test(block,'Condition','CASE','CONTROL',population)
                    frame=frame.set_index('gene').reindex(b.output_lipids)
                else:
                    names,_,_,p=engine._rank_genes_scanpy(block,'Condition','CASE','CONTROL','wilcoxon')
                    frame=pd.DataFrame({'pval':p}).reindex(b.output_lipids)
                assert frame.pval.notna().all() and np.isfinite(frame.pval).all() and len(frame)==202
                frame['fdr']=multipletests(frame.pval,method='fdr_bh')[1]
                linear=np.expm1(values*np.log(2))
                np.testing.assert_allclose(linear.sum(axis=1),10000.,rtol=1e-11)
                case_mean=np.log2(linear[:len(ca)].mean(axis=0))
                control_mean=np.log2(linear[len(ca):].mean(axis=0))
                frame['log2fc']=case_mean-control_mean;frame['case_mean_expr']=np.logaddexp2(0.,case_mean);frame['control_mean_expr']=np.logaddexp2(0.,control_mean)
                frame['population']=population;frame['case_label']='CASE';frame['control_label']='CONTROL'
                frame['n_case']=len(ca);frame['n_control']=len(co);frame['sig_metric']=frame.pval
                frame.index.name='gene';frame=frame.reset_index()
                all_rows.append(frame)
                significant=frame.pval.lt(.05)&frame.log2fc.abs().gt(0)
                summary.append({'population':population,'n_case':len(ca),'n_control':len(co),'num_DEG':int(significant.sum()),'tested_genes':202})
        full=pd.concat(all_rows,ignore_index=True) if all_rows else pd.DataFrame(columns=['gene','log2fc','fdr','pval','population','n_case','n_control','case_mean_expr','control_mean_expr','sig_metric'])
        full.to_csv(folder/'all_202_tests.tsv.gz',sep='\t',index=False)
        sig=full[full.pval.lt(.05)&full.log2fc.abs().gt(0)]
        sig.to_csv(folder/'DEG_detailed_CASE_vs_CONTROL.tsv',sep='\t',index=False)
        pd.DataFrame(summary,columns=['population','n_case','n_control','num_DEG','tested_genes']).to_csv(folder/'DEG_summary_CASE_vs_CONTROL.tsv',sep='\t',index=False)
        sub[['replicate_id','Condition',pop]].to_csv(folder/'selected_real_replicates.tsv.gz',sep='\t',index=False)
        dump(folder/'analysis_method.json',{'model_sha256':SHA,'raw_test':'original frozen moderated t shrinkage .2' if unit=='PB' else 'original frozen Scanpy Wilcoxon',
            'raw_engine_sha256':digest(frozen/'cellHarmony_differential.py'),'selection_sha256':digest(frozen/'selection_v8.py'),
            'min_per_arm':minimum,'rawp_cutoff':.05,'fold_cutoff':1,'BH_family':202,'BH_no_abundance_filter':True,
            'fold':'ratio of arithmetic means of lipid CPTT; invert log2p1; no fold pseudocount','profile_role':'REAL_UNMIXED',
            'contrast':contrast,'unit':unit,'selected_rows':len(sub),'n_tests':len(full),'significant_rows':len(sig)})
        manifest.append({'unit':unit,'status':'ok' if pairs else 'underpowered','tested_populations':list(pairs),'rows':len(sig),'all_tests':len(full)})
        del obj
    dump(base/'COMPLETE.json',{'contrast':contrast,'model_sha256':SHA,'records':manifest})


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('task',choices=['real_PB','real_MC','public_MC','public_PB','differential']);p.add_argument('--index',type=int)
    a=p.parse_args()
    if a.task.startswith('real_'):infer_real(a.task[5:])
    elif a.task=='public_MC':infer_public_mc()
    elif a.task=='public_PB':infer_public_pb()
    else:differential(a.index or int(os.environ['LSB_JOBINDEX']))
