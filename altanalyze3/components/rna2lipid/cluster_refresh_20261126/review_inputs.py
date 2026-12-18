"""Independent cluster checks of inference, raw COPD membership and all DE panels."""
from pathlib import Path
import json
import pickle
import warnings

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from statsmodels.stats.multitest import multipletests

from run_refresh import ROOT, WORK, SHA, model, read_rows, align_genes, dump


def inference():
    b=model()
    with warnings.catch_warnings():
        warnings.simplefilter('ignore');raw=pickle.loads(Path(b.bundle_path).read_bytes())
    records=[]
    for unit,name in [('MC','mc_persample'),('PB','pbsample_ALL')]:
        src=ROOT/f'inputs/cellref2_v8_{name}_log2cp10k.h5ad'
        x=ad.read_h5ad(src,backed='r');pred=ad.read_h5ad(WORK/f'predictions/real_{unit}_v12.h5ad',backed='r')
        assert list(x.obs_names)==list(pred.obs_names)
        pd.testing.assert_frame_equal(x.obs,pred.obs,check_names=False)
        assert pred.uns['profile_role']=='real_unmixed_differential_input' and pred.uns['model_sha256']==SHA
        positions,missing=align_genes(x.var_names,b)
        selected=np.unique(np.r_[np.linspace(0,x.n_obs-1,32,dtype=int),np.flatnonzero(x.obs.study_acronym.astype(str).eq('Zhang 2026 NatGenet'))[::5000]])
        with h5py.File(src) as handle:
            matrix=np.vstack([read_rows(handle,int(i),int(i)+1).toarray() for i in selected])
        totals=np.expm1(matrix*np.log(2)).sum(axis=1)
        np.testing.assert_allclose(totals,10000,rtol=2e-6)
        inputs=np.zeros((len(selected),1303));valid=positions>=0;inputs[:,valid]=matrix[:,positions[valid]]
        inputs=pd.DataFrame(inputs,columns=b.input_genes)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore');z=pd.DataFrame(raw['scaler_x'].transform(inputs),columns=raw['X_columns'])
            direct=raw['scaler_y'].inverse_transform(np.column_stack([raw['models'][lipid]['model'].predict(z[raw['models'][lipid]['genes']]) for lipid in raw['Y_columns']]))
        saved=np.asarray(pred[selected].X);np.testing.assert_allclose(saved,direct,atol=2e-6,rtol=1e-6)
        copd=x.obs[x.obs.study_acronym.astype(str).eq('Zhang 2026 NatGenet')]
        records.append({'unit':unit,'rows':x.n_obs,'COPD_rows':len(copd),'COPD_samples':copd.Sample.nunique(),'COPD_donors':copd.Donor.nunique(),'all_ordered_IDs_and_metadata_preserved':True,'RNA_rows_checked':len(selected),'inverse_RNA_normalization_totals':list(map(float,[totals.min(),totals.max()])),'direct_all_202_estimator_max_error':float(abs(saved-direct).max()),'known_absent_RNA_inputs_original_zero_fill':missing})
        x.file.close();pred.file.close()
    dump(WORK/'validation/real_inference.json',{'model_sha256':SHA,'records':records})


def copd():
    from metacell_random_review import build_feature_map
    membership=pd.read_csv(WORK/'CellRef2.0_metacells_v8_persample_membership.tsv.gz',sep='\t')
    membership=membership[membership.dataset.eq('COPD-full')].copy()
    assert len(membership)==1678054 and not membership.CellBarcode.duplicated().any()
    trace=json.loads((WORK/'validation/raw_source_trace.json').read_text())
    assert trace['fraction_whole']==1 and all(v['exact_equal'] for v in trace['metadata_checks'].values())
    src=Path(trace['path'])
    def vector(group,key):
        node=group[key]
        if isinstance(node,h5py.Dataset):return node.asstr()[:] if node.dtype.kind in 'OSU' else node[:]
        return vector(node,'categories')[node['codes'][:]]
    # Read metadata only. AnnData's backed mode still eagerly loads layers,
    # which would needlessly materialize this entire raw-count matrix.
    with h5py.File(src) as f:
        raw_ids=pd.Index(vector(f['obs'],f['obs'].attrs['_index']))
        raw_libraries=vector(f['obs'],'Library')
        raw_genes=vector(f['var'],f['var'].attrs['_index'])
    libs=pd.read_csv(WORK/'frozen/library_metadata.tsv',sep='\t',dtype=str).set_index('Library')
    assert libs.index.is_unique and raw_ids.is_unique
    pos=raw_ids.get_indexer(membership.CellBarcode);assert (pos>=0).all()
    library=raw_libraries[pos];assert pd.Index(library).isin(libs.index).all()
    membership['Sample']=libs.loc[library,'Sample'].to_numpy();membership['Donor']=libs.loc[library,'Donor'].to_numpy()
    grouped=membership.groupby('metacell_id',sort=False)
    n_sample=grouped.Sample.nunique();n_donor=grouped.Donor.nunique()
    assert n_sample.eq(1).all() and n_donor.eq(1).all()
    mc=ad.read_h5ad(ROOT/'inputs/cellref2_v8_mc_persample_log2cp10k.h5ad',backed='r')
    expected=mc.obs[mc.obs.study_acronym.astype(str).eq('Zhang 2026 NatGenet')]
    assert set(expected.index)==set(n_sample.index) and len(expected)==84646
    summary=grouped.agg(Sample=('Sample','first'),Donor=('Donor','first'),n_cells=('CellBarcode','size')).reindex(expected.index)
    for col in ['Sample','Donor']:assert summary[col].astype(str).equals(expected[col].astype(str))
    np.testing.assert_array_equal(summary.n_cells,expected.n_cells)
    # Check 12 dispersed metacells against the raw integer counts, using their
    # saved memberships and CellRef2 feature mapping, never HLCA cell labels.
    sampled=expected.index[np.linspace(0,len(expected)-1,12,dtype=int)]
    column_map,renames=build_feature_map(list(raw_genes),list(mc.var_names),dataset='COPD-full raw reconstruction')
    raw_positions=pd.Series(pos,index=membership.index);max_error=0.
    with h5py.File(src) as handle:
        node=handle['layers/counts'];ptr=node['indptr'][:]
        for mid in sampled:
            cells=membership.index[membership.metacell_id.eq(mid)];counts=np.zeros(mc.n_vars,dtype=np.float64)
            for cell in raw_positions.loc[cells]:
                lo,hi=map(int,ptr[cell:cell+2]);values=node['data'][lo:hi]
                assert np.isfinite(values).all() and (values>=0).all() and (values==np.rint(values)).all()
                np.add.at(counts,column_map[node['indices'][lo:hi]],values)
            normalized=np.log1p(counts/counts.sum()*10000)/np.log(2)
            position=mc.obs_names.get_loc(mid)
            with h5py.File(mc.filename) as mh:
                saved=read_rows(mh,position,position+1).toarray().ravel()
            error=float(abs(normalized-saved).max());max_error=max(max_error,error)
            np.testing.assert_allclose(saved,normalized,atol=2e-6,rtol=1e-6)
    dump(WORK/'validation/COPD_real_raw_membership.json',{'raw_source':str(src),'annotation_source':trace['annotation_file'],'raw_source_trace':'validation/raw_source_trace.json','raw_counts_layer':'counts','member_cells':len(membership),'metacells':len(summary),'samples':summary.Sample.nunique(),'donors':summary.Donor.nunique(),'unmatched_member_cells':int((pos<0).sum()),'multiple_sample_metacells':int(n_sample.gt(1).sum()),'multiple_donor_metacells':int(n_donor.gt(1).sum()),'all_counts_and_donor_sample_labels_match':True,'raw_reconstructed_metacells':len(sampled),'raw_reconstructed_genes':mc.n_vars,'max_log2_CP10k_error':max_error,'feature_renames':renames,'HLCA_labels_used':False})
    mc.file.close()


def differentials():
    expected=(WORK/'frozen/expected_contrasts.txt').read_text().splitlines();records=[]
    for contrast in expected:
        complete=json.loads((WORK/'differentials'/contrast/'COMPLETE.json').read_text());assert complete['model_sha256']==SHA
        for r in complete['records']:
            if r['status']!='ok':records.append({'contrast':contrast,**r});continue
            folder=WORK/'differentials'/contrast/r['unit'];d=pd.read_csv(folder/'all_202_tests.tsv.gz',sep='\t')
            method=json.loads((folder/'analysis_method.json').read_text());assert method['profile_role']=='REAL_UNMIXED'
            assert len(d)==r['all_tests']==202*len(r['tested_populations'])
            for state,x in d.groupby('population',sort=False):
                assert len(x)==202 and x.gene.nunique()==202 and np.isfinite(x[['pval','fdr','log2fc']]).all().all()
                np.testing.assert_allclose(x.fdr,multipletests(x.pval,method='fdr_bh')[1],atol=1e-12,rtol=1e-10)
                np.testing.assert_allclose(x.log2fc,x.case_mean_expr-x.control_mean_expr,atol=1e-12,rtol=1e-10)
            records.append({'contrast':contrast,**r})
    dump(WORK/'validation/all_differential_panels.json',{'expected_contrasts':len(expected),'unit_records':len(records),'all_successful_panels_have_all_202_lipids':True,'full_panel_BH_independently_recalculated':True,'all_folds_match_native_log2_group_mean_difference':True,'records':records,'model_sha256':SHA})


if __name__=='__main__':
    inference();print('Independent inference checked',flush=True)
    copd();print('Raw COPD reconstruction checked',flush=True)
    differentials();print('All differential panels checked',flush=True)
