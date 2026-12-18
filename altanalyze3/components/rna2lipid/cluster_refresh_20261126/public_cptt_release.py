"""Stage public lipid stores, preserving public identities and other modalities."""
from pathlib import Path
import argparse
import csv
import io
import json
import os
import shutil
import sqlite3
import time

import anndata as ad
import numpy as np
import pandas as pd
from scipy.special import logsumexp

from run_cptt_refresh import ROOT, WORK, SHA, dump, digest, public_reference

STAGE=WORK/'release'
FOLDER='Hs-Lung-CellRef2-lipid'
PREFIX=FOLDER+'-molecules'
SOURCE=ROOT/'lungchat_release/molecule'/FOLDER
OUT=STAGE/'molecule'/FOLDER


def stores():
    _,_,cats,cells,rows=public_reference()
    if OUT.exists():raise ValueError('Public staged store exists; preserve and reconcile before rerunning')
    OUT.parent.mkdir(parents=True,exist_ok=True);shutil.copytree(SOURCE,OUT)
    source_base=SOURCE/PREFIX;base=OUT/PREFIX
    pred=ad.read_h5ad(WORK/'predictions/public_MC_v12.h5ad')
    assert pred.uns['model_sha256']==SHA and 'NOT_FOR_DE' in pred.uns['profile_role']
    assert list(pred.obs_names)==[r[0] for r in rows]
    genes=pd.read_csv(str(base)+'_genes.tsv',sep='\t');names=genes.symbol.astype(str).tolist()
    assert len(names)==len(set(names))==202 and set(names)==set(pred.var_names)
    order=pred.var_names.get_indexer(names);values=np.asarray(pred.X[:,order],dtype=np.float64)
    assert np.isfinite(values).all() and values.shape==(228827,202)
    state_codes=cells['code__short_name'];states=cats['short_name'];n=len(values)
    source_cells=np.load(str(base)+'_cells.npz',allow_pickle=True)
    assert list(map(str,source_cells['cell_ids']))==list(map(str,cells['cell_ids']))
    for key in source_cells.files:np.testing.assert_array_equal(source_cells[key],cells[key])
    data=values.T.ravel();indices=np.tile(np.arange(n,dtype=np.uint32),202);ptr=np.arange(203,dtype=np.int64)*n
    for key,value in [('expr_data',data),('expr_indices',indices),('expr_indptr',ptr)]:np.save(str(base)+'_'+key+'.npy',value)
    means=np.empty((202,len(states)),dtype=np.float64);counts=np.bincount(state_codes,minlength=len(states))
    for j in range(len(states)):
        assert counts[j]>0;means[:,j]=values[state_codes==j].mean(axis=0,dtype=np.float64)
    np.save(str(base)+'_stats_mean.npy',means)
    np.save(str(base)+'_stats_frac.npy',np.ones(means.shape,dtype=np.float64))
    np.save(str(base)+'_stats_n.npy',counts.astype(np.int64))
    genes['n_cells_detected']=n;genes.to_csv(str(base)+'_genes.tsv',sep='\t',index=False)
    meta=json.loads(Path(str(base)+'_meta.json').read_text())
    meta.update(expression_scale='log2p1',log_base=2,pseudocount=1,
        model_version='v1.2',model_sha256=SHA,
        model_version_id=pred.uns['model_provenance']['model_version_id'],RNA_input_scale='log2(CP10k + 1)',
        expression_scale_source='hash-verified CPTT v1.2 model release',
        expression_scale_note='Lipid CPTT across all 202 lipids. Stored log2(1+CPTT); inverse expm1(value*ln(2)). Each linear profile sums to 10000. This is not a calibrated molar concentration.',
        profile_role='controlled_access_compliant_release_abundance_only_NOT_FOR_DE',
        stats_mean_definition='arithmetic mean of stored log2(1+lipid CPTT) per state',
        stats_frac_definition='fraction with finite predicted value; no expression/detection threshold',
        n_cells_detected_definition='number of finite predictions, not measured detections',
        source_bundle=str(WORK/'predictions/public_MC_v12.h5ad'),
        refreshed_at=time.strftime('%Y-%m-%dT%H:%M:%S'),
        served_values={'n_values':len(data),'min':float(data.min()),'max':float(data.max()),'n_negative':int((data<0).sum()),'method':'exact, all stored values','measured':time.strftime('%Y-%m-%dT%H:%M:%S')})
    meta.pop('scale_evidence',None) # Historical cross-arm offsets describe the replaced model.
    dump(str(base)+'_meta.json',meta)
    # All original public metadata and coordinates are retained byte-for-byte.
    protected={}
    for suffix in ['cells.npz','categories.json','markers.tsv']:
        name=PREFIX+'_'+suffix;assert digest(SOURCE/name)==digest(OUT/name);protected[name]=digest(OUT/name)
    pbsource=ROOT/'lungchat_release/pseudobulk';pbout=STAGE/'pseudobulk';pbout.mkdir()
    shutil.copy2(pbsource/'units.json',pbout/'units.json');shutil.copytree(pbsource/'lipid',pbout/'lipid')
    features=json.loads((pbsource/'lipid/features.json').read_text())
    assert len(features)==202 and set(features)==set(pred.var_names)
    pb_order=pred.var_names.get_indexer(features);unit=json.loads((pbout/'units.json').read_text())
    unit_state=unit['unit_state'];unit_sample=unit['unit_donor'];samples=cats['sample'];samplecodes=cells['code__sample']
    pairs=state_codes.astype(np.int64)*len(samples)+samplecodes
    unique=np.unique(pairs);assert len(unique)==len(unit_state)==17586
    checked=0;max_error=0.
    for state,(lo,hi) in unit['state_bounds'].items():
        name=''.join(c if c.isalnum() or c in '-_.' else '_' for c in state)+'.npy'
        saved=np.load(WORK/'predictions/public_PB_v12'/name)[pb_order]
        assert saved.shape==(202,hi-lo) and np.isfinite(saved).all()
        # Independent log-sum-exp verification of dispersed units per state.
        for u in np.unique(np.linspace(lo,hi-1,min(3,hi-lo),dtype=int)):
            mask=pairs==unique[u];v=np.asarray(pred.X[mask],dtype=np.float64)[:,pb_order]
            actual=np.log1p(np.expm1(v*np.log(2)).mean(axis=0))/np.log(2)
            max_error=max(max_error,float(abs(actual-saved[:,u-lo]).max()))
            np.testing.assert_allclose(actual,saved[:,u-lo],atol=2e-6,rtol=1e-6);checked+=1
        np.save(pbout/'lipid'/name,saved)
    manifest=json.loads((pbsource/'manifest.json').read_text());original_other={k:v for k,v in manifest['modalities'].items() if k!='lipid'}
    manifest['modalities']['lipid'].update(scale='log2p1',logged=True,log_base=2,pseudocount=1,
        model_sha256=SHA,model_version='v1.2',aggregation='log2(1+arithmetic mean(existing lipid CPTT))',
        panel_total_normalization=True,profile_role='release_abundance_only_NOT_FOR_DE')
    manifest['lipid_refreshed_at']=time.strftime('%Y-%m-%dT%H:%M:%S');dump(pbout/'manifest.json',manifest)
    assert original_other=={k:v for k,v in manifest['modalities'].items() if k!='lipid'}
    assert digest(pbsource/'units.json')==digest(pbout/'units.json')
    dump(STAGE/'public_expression_validation.json',{'model_sha256':SHA,'public_metacells':n,'lipids':202,'public_pseudobulks':len(unit_state),'negative_predictions_retained':int((data<0).sum()),'lipid_CPTT':True,'max_profile_total_error':float(abs(np.expm1(values*np.log(2)).sum(axis=1)-10000).max()),'all_public_ordered_IDs_covariates_and_coordinates_preserved':True,'protected_file_hashes':protected,'pseudobulk_units_json_sha256':digest(pbout/'units.json'),'pseudobulk_independent_logsumexp_units_checked':checked,'pseudobulk_max_error':max_error,'other_modality_manifest_entries_unchanged':True,'differentials_on_mixed_profiles':False})
    print('Public stores validated:',n,'metacells,',len(unit_state),'pseudobulks',flush=True)


def deg():
    # Read the final REAL-only database rows; public profiles never enter a test.
    db=sqlite3.connect('file:'+os.environ.get('LIPID_DB_LOCAL_COPY',str(STAGE/'cellref2_backend.sqlite'))+'?mode=ro',uri=True);db.row_factory=sqlite3.Row
    base=OUT/PREFIX;old=pd.read_csv(SOURCE/(PREFIX+'_deg.tsv'),sep='\t',dtype=str,keep_default_na=False)
    meta={}
    for r in old.to_dict('records'):
        meta.setdefault(r['contrast_id'],{k:r[k] for k in ['Study','Comparison','Condition','Reference','evidence_class']})
    labels=pd.read_csv(ROOT/'metadata/contrast_display_names.tsv',sep='\t',dtype=str).fillna('')
    assert labels.contrast_id.is_unique
    verified_labels=labels.set_index('contrast_id').to_dict('index')
    contrasts={r['contrast_id']:dict(r) for r in db.execute('SELECT * FROM contrast')}
    rows=[];panel=[r[0] for r in db.execute("SELECT name FROM feature WHERE modality='lipid'")]
    query='''SELECT c.name AS contrast_key,p.name AS state,f.name AS gene,d.* FROM differential d JOIN contrast c USING(contrast_id) JOIN population p USING(population_id) JOIN feature f USING(feature_id) WHERE f.modality='lipid' ORDER BY upper(f.name),d.rowid'''
    columns=list(old.columns)+['model_version_id','model_sha256','statistical_method','model_refresh_status']
    assert len(columns)==len(set(columns))
    for r in db.execute(query):
        key=r['contrast_key'];info=meta.get(key)
        if info is None:
            # The frozen registry independently names contrasts that had no old
            # significant lipid rows; never infer arm labels from identifier text.
            c=contrasts[r['contrast_id']]
            if key in verified_labels:
                source=verified_labels[key];study=source.get('study_acronym','');display=source.get('display_name',key)
            else:
                # Newly registered comparisons may not have a presentation alias.
                # Keep the verified SQL identifier itself, without inventing a
                # title; recover cohort names from the actual CASE replicates.
                candidates=[]
                for unit in ['PB','MC']:
                    selection=WORK/'differentials'/key/unit/'selected_real_replicates.tsv.gz'
                    if selection.exists():candidates.append((unit,selection))
                if not candidates:raise ValueError('No verified comparison/replicate metadata for '+key)
                unit,selection=candidates[0];chosen=pd.read_csv(selection,sep='\t')
                source=ad.read_h5ad(WORK/f'predictions/real_{unit}_v12.h5ad',backed='r')
                selected=source.obs[source.obs.replicate_id.astype(str).isin(set(chosen.loc[chosen.Condition.eq('CASE'),'replicate_id'].astype(str)))]
                assert len(selected)>0
                study='; '.join(sorted(selected.study_acronym.astype(str).unique()));source.file.close();display=key
            info={'Study':study,'Comparison':display,'Condition':c['case_label'] or '', 'Reference':c['control_label'] or '', 'evidence_class':c['evidence_class'] or ''};meta[key]=info
        record={**info,'Cell Type':r['state'],'Gene':r['gene'],'Log Fold Change':format(r['log2fc'],'.17g'),'P-Value':format(r['pval'],'.17g'),'FDR-Corrected P-Value':format(r['fdr'],'.17g'),'contrast_id':key,'modality':'lipid','cell_state_as_analysed':r['state'],'effect_type':'log2 fold change','replicate_unit':r['replicate_unit'],'comparison_source':r['source'],'model_version_id':r['model_version_id'] or '', 'model_sha256':r['model_sha256'] or '', 'statistical_method':r['statistical_method']}
        record['model_refresh_status']='current_candidate_REAL_profiles' if r['model_sha256']==SHA else 'historical_not_refreshed'
        rows.append(record)
    path=Path(str(base)+'_deg.tsv');index={};comparisons=set()
    with path.open('wb') as out:
        out.write(('\t'.join(columns)+'\n').encode());current=None;count=0;start=out.tell()
        for r in rows:
            key=r['Gene'].upper()
            if key!=current:
                if current is not None:index[current]=[start,out.tell(),count]
                current=key;start=out.tell();count=0
            values=[str(r.get(k,'')) for k in columns];assert all('\t' not in s and '\n' not in s for s in values)
            out.write(('\t'.join(values)+'\n').encode());count+=1;comparisons.add(r['Comparison'])
        if current is not None:index[current]=[start,out.tell(),count]
    dump(str(base)+'_deg_index.json',{'columns':columns,'key':'Gene','comparisons':sorted(comparisons),'genes':index})
    readable=0
    with path.open('rb') as f:
        for key,(lo,hi,n) in index.items():
            f.seek(lo);chunk=f.read(hi-lo).decode().splitlines();assert len(chunk)==n
            assert all(len(row.split('\t'))==len(columns) and row.split('\t')[columns.index('Gene')].upper()==key for row in chunk);readable+=n
    assert readable==len(rows)
    dump(STAGE/'public_DE_validation.json',{'source':'staged SQL; current candidate rows use REAL profiles; historical rows explicitly labelled','rows':len(rows),'keys':len(index),'all_byte_ranges_and_column_widths_verified':True,'model_sha256':SHA,'legacy_rows_retained_and_explicitly_unversioned':sum(not r['model_sha256'] for r in rows),'new_v12_rows':sum(r['model_sha256']==SHA for r in rows),'scientific_activation_held':(WORK/'ACTIVATION_HOLD.json').exists()})
    print('REAL differential store validated:',len(rows),'rows',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('task',choices=['stores','deg']);a=p.parse_args()
    stores() if a.task=='stores' else deg()
