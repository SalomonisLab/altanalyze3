from pathlib import Path
import json,pickle,warnings
import numpy as np,pandas as pd,anndata as ad,h5py
from scipy.sparse import csc_matrix
from run_refresh import ROOT,WORK,model,read_rows,align_genes,dump,digest
out=WORK/'validation/dominance_legacy_comparison';out.mkdir(exist_ok=True)
b=model(); names=list(b.output_lipids); summaries=[]; leaders=[]; strata=[]
def assess(label,z,obs=None):
 z=np.asarray(z,float);assert z.shape[1]==202 and np.isfinite(z).all()
 w=np.exp2(z-z.max(axis=1,keepdims=True)); shares=w/w.sum(axis=1,keepdims=True); top=shares.max(axis=1); win=shares.argmax(axis=1)
 summaries.append(dict(dataset=label,profiles=len(z),lipids=202,dominant_gt90=int((top>.9).sum()),dominant_gt50=int((top>.5).sum()),median_top_share=float(np.median(top)),p95_top_share=float(np.quantile(top,.95)),min_stored=float(z.min()),max_stored=float(z.max())))
 for j,name in enumerate(names):leaders.append(dict(dataset=label,lipid=name,winner_profiles=int((win==j).sum()),dominant_gt90=int(((win==j)&(top>.9)).sum())))
 if obs is not None:
  state='short_name' if 'short_name' in obs else 'cell_state'
  for (study,s),ix in obs.groupby(['study_acronym',state],observed=True).indices.items():strata.append(dict(dataset=label,study=str(study),state=str(s),profiles=len(ix),dominant_gt90=int((top[ix]>.9).sum()),median_top_share=float(np.median(top[ix]))))
 return top,win
train=pd.read_csv(WORK/'frozen/candidate_training_lipids_log2.csv',index_col=0);assert list(train.columns)==names
assess('training targets native log2',train.values)
base=ROOT/'lungchat_release/molecule/Hs-Lung-CellRef2-lipid/Hs-Lung-CellRef2-lipid-molecules'
genes=pd.read_csv(str(base)+'_genes.tsv',sep='\t').symbol.astype(str).tolist();assert set(genes)==set(names)
meta=json.loads(Path(str(base)+'_meta.json').read_text()); cells=np.load(str(base)+'_cells.npz',allow_pickle=True)
legacy=csc_matrix((np.load(str(base)+'_expr_data.npy'),np.load(str(base)+'_expr_indices.npy'),np.load(str(base)+'_expr_indptr.npy')),shape=(meta['n_cells'],202)).toarray()[:,pd.Index(genes).get_indexer(names)]
pub=ad.read_h5ad(WORK/'predictions/public_MC_v12.h5ad');assert list(map(str,cells['cell_ids']))==list(pub.obs_names)
assess('legacy public MC declared log2 abundance',legacy,pub.obs)
assess('new public MC native log2',pub.X,pub.obs)
del legacy,pub
units=json.loads((ROOT/'lungchat_release/pseudobulk/units.json').read_text());features=json.loads((ROOT/'lungchat_release/pseudobulk/lipid/features.json').read_text());assert set(features)==set(names)
blocks=[]
for state,(lo,hi) in units['state_bounds'].items():
 fn=''.join(c if c.isalnum() or c in '-_.' else '_' for c in state)+'.npy';v=np.load(ROOT/'lungchat_release/pseudobulk/lipid'/fn);assert v.shape==(202,hi-lo);blocks.append(v[pd.Index(features).get_indexer(names)].T)
assess('legacy public PB declared log2 abundance',np.vstack(blocks));del blocks
with warnings.catch_warnings():warnings.simplefilter('ignore');raw=pickle.loads(b.bundle_path.read_bytes())
training=pd.read_csv(WORK/'frozen/training_RNA_log2_CP10k1.csv',index_col=0);terms=[]
for unit,src in [('MC','mc_persample'),('PB','pbsample_ALL')]:
 obj=ad.read_h5ad(WORK/f'predictions/real_{unit}_v12.h5ad');z=np.asarray(obj.X,float);top,win=assess('new real '+unit,z,obj.obs)
 source=ROOT/f'inputs/cellref2_v8_{src}_log2cp10k.h5ad';rna=ad.read_h5ad(source,backed='r');pos,missing=align_genes(rna.var_names,b)
 # All dominant profiles counted; trace one most dominant profile for each winning lipid (no exclusions).
 with h5py.File(source) as h:
  for j in np.unique(win[top>.9]):
   rows=np.flatnonzero((win==j)&(top>.9));i=int(rows[np.argmax(top[rows])]);v=read_rows(h,i,i+1);v=v.toarray().ravel() if hasattr(v,'toarray') else np.asarray(v).ravel();x=np.zeros(1303);x[pos>=0]=v[pos[pos>=0]]
   est=raw['models'][names[j]];ix=pd.Index(b.input_genes).get_indexer(est['genes']);c=((x-raw['scaler_x'].mean_)/raw['scaler_x'].scale_)[ix]*est['model'].coef_*raw['scaler_y'].scale_[j];inter=float(est['model'].intercept_*raw['scaler_y'].scale_[j]+raw['scaler_y'].mean_[j]);np.testing.assert_allclose(inter+c.sum(),z[i,j],atol=2e-5,rtol=1e-6)
   for k in np.argsort(abs(c))[-5:][::-1]:
    gene=est['genes'][k];terms.append(dict(unit=unit,lipid=names[j],dominant_profiles=len(rows),prediction=z[i,j],share=top[i],target_min=train.iloc[:,j].min(),target_max=train.iloc[:,j].max(),gene=gene,RNA=x[ix[k]],RNA_training_min=training[gene].min(),RNA_training_max=training[gene].max(),contribution=c[k],intercept=inter))
 rna.file.close()
pd.DataFrame(summaries).to_csv(out/'summary.csv',index=False);pd.DataFrame(leaders).to_csv(out/'lipid_leaders.csv',index=False);pd.DataFrame(strata).to_csv(out/'cohort_state.csv',index=False);pd.DataFrame(terms).to_csv(out/'coefficient_traces.csv',index=False)
dump(out/'provenance.json',dict(legacy_meta=meta['expression_scale'],legacy_meta_hash=digest(str(base)+'_meta.json'),all202_retained=True,public_MC_exact_same_ordered_IDs=True,legacy_inverse='2**stored, per declared metadata; not assumed CPTT',new_inverse='2**native prediction',data_changed=False))
print(pd.DataFrame(summaries).to_string(index=False),flush=True)
