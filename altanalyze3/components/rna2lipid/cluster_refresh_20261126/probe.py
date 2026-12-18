"""Read-only source/identity inventory, executed as an LSF diagnostic job."""
from pathlib import Path
import hashlib
import json
import sqlite3
import sys

import h5py
import numpy as np

ROOT=Path('/data/salomonis2/LungMAP/CellRef2')


def ids_hash(values):
    return hashlib.sha256(json.dumps(list(map(str,values)),separators=(',',':')).encode()).hexdigest()


def read_vector(group,name):
    item=group[name]
    if isinstance(item,h5py.Dataset):
        return item.asstr()[:] if item.dtype.kind in ('S','O','U') else item[:]
    categories=read_vector(item,'categories');codes=item['codes'][:]
    return np.asarray([categories[i] if i>=0 else '' for i in codes])


def h5ad(path):
    result={'path':str(path),'exists':path.exists()}
    if not path.exists():return result
    result['bytes']=path.stat().st_size
    with h5py.File(path,'r') as f:
        obs=f['obs'];index=obs.attrs.get('_index','_index');index=index.decode() if isinstance(index,bytes) else index
        names=read_vector(obs,index);result['rows']=len(names);result['unique_rows']=len(set(names));result['ordered_row_hash']=ids_hash(names)
        var=f['var'];index=var.attrs.get('_index','_index');index=index.decode() if isinstance(index,bytes) else index
        genes=read_vector(var,index);result['columns']=len(genes);result['ordered_feature_hash']=ids_hash(genes)
        result['obs_columns']=list(obs)
        result['var_columns']=list(var)
        for column in ['Study_internal','Study_acronym','study_acronym','Container','container','Sample','Donor','replicate_id']:
            if column in obs:
                values=read_vector(obs,column);result[column+'_unique']=len(set(map(str,values)))
                if column.lower() in ['study_acronym','container']:
                    u,n=np.unique(values.astype(str),return_counts=True);result[column+'_counts']=dict(zip(u,map(int,n)))
        result['uns_keys']=list(f.get('uns',{}));result['layers']=list(f.get('layers',{}))
        result['normalization']={}
        for key in ['normalization','expression_scale','log_base','source','pseudobulk_method','modality']:
            if key in f.get('uns',{}) and isinstance(f['uns'][key],h5py.Dataset):
                v=f['uns'][key][()];result['normalization'][key]=v.decode() if isinstance(v,bytes) else str(v)
        x=f['X'];values=x['data'][:4096] if isinstance(x,h5py.Group) else np.asarray(x[:min(4,len(x))]).ravel()
        result['X_encoding']=str(x.attrs.get('encoding-type','dense'))
        result['X_probe']={'dtype':str(values.dtype),'min':float(np.min(values)),'max':float(np.max(values)),
                           'integer_fraction':float(np.mean(values==np.rint(values))),'finite':bool(np.isfinite(values).all())}
    return result


def database(path):
    out={'path':str(path),'exists':path.exists()}
    if not path.exists():return out
    db=sqlite3.connect('file:'+str(path)+'?mode=ro',uri=True)
    out['bytes']=path.stat().st_size
    out['schema']={name:sql for name,sql in db.execute("SELECT name,sql FROM sqlite_master WHERE type='table'")}
    for table in ['contrast','cell_state','metacell','feature']:
        out[table+'_rows']=db.execute('SELECT count(*) FROM '+table).fetchone()[0]
    out['store']=[dict(zip(['name','kind','path','shape','dtype','note'],r)) for r in db.execute('SELECT name,kind,path,shape,dtype,note FROM store')]
    out['lipid_features']=db.execute("SELECT count(*) FROM feature WHERE modality='lipid'").fetchone()[0]
    db.close();return out


def main(output):
    paths=[ROOT/'inputs'/s for s in ['cellref2_v8_mc_persample_log2cp10k.h5ad','cellref2_v8_pbsample_ALL_log2cp10k.h5ad','copd_mc_ln1pcp10k.h5ad','copd_pb_ln1pcp10k.h5ad']]
    paths += [Path('/data/salomonis2/LabFiles/Frank-Li/scTriangulate/Hs_COPD/HLCA/COPD_combined_with_umap_and_markers.h5ad')]
    report={'scope':'Diagnostic inventory only; no imputation, fitting, differential analysis or database writes',
            'h5ad':[h5ad(p) for p in paths],
            'databases':[database(ROOT/s/'cellref2_backend.sqlite') for s in ['backend','backend_v8_repaired']],
            'public_expression_store':{p.name:p.stat().st_size for p in (ROOT/'scalable_viewer').glob('Hs-Lung-CellRef2*') if p.is_file()}}
    Path(output).write_text(json.dumps(report,indent=2)+'\n')
    print('Source inventory complete:',output,flush=True)


if __name__=='__main__':main(sys.argv[1])
