from pathlib import Path
import json,numpy as np,anndata as ad
from run_cptt_refresh import WORK,ROOT,dump,SHA
obj=ad.read_h5ad(WORK/'predictions/public_MC_v12.h5ad');assert 'NOT_FOR_DE' in obj.uns['profile_role']
p=ROOT/'lungchat_release/molecule/Hs-Lung-CellRef2/Hs-Lung-CellRef2-molecules'
cells=np.load(str(p)+'_cells.npz',allow_pickle=True);cats=json.loads(Path(str(p)+'_categories.json').read_text());units=json.loads((ROOT/'lungchat_release/pseudobulk/units.json').read_text())
assert list(map(str,cells['cell_ids']))==list(obj.obs_names)
s=cells['code__short_name'].astype(int);d=cells['code__sample'].astype(int);pairs=s*len(cats['sample'])+d;unique,codes=np.unique(pairs,return_inverse=True)
assert [cats['short_name'][v//len(cats['sample'])] for v in unique]==units['unit_state']
assert [cats['sample'][v%len(cats['sample'])] for v in unique]==units['unit_donor']
n=np.bincount(codes);assert list(n)==units['unit_metacells'];a=np.expm1(obj.X*np.log(2));means=np.empty((len(n),202))
for j in range(202):means[:,j]=np.bincount(codes,weights=a[:,j])/n
np.testing.assert_allclose(means.sum(axis=1),10000,rtol=1e-12)
features=json.loads((ROOT/'lungchat_release/pseudobulk/lipid/features.json').read_text());order=obj.var_names.get_indexer(features);assert (order>=0).all()
out=WORK/'predictions/public_PB_v12';out.mkdir(exist_ok=False)
for state,(lo,hi) in units['state_bounds'].items():
 name=''.join(c if c.isalnum() or c in '-_.' else '_' for c in state)+'.npy';np.save(out/name,(np.log1p(means[lo:hi][:,order])/np.log(2)).T)
dump(out/'manifest.json',{'model_sha256':SHA,'profiles':len(n),'features':202,'scale':'log2p1','linear_units':'lipid CPTT','aggregation':'mean existing linear CPTT per public sample/state','model_recomputed':False,'differentials_permitted':False,'max_total_error':float(abs(means.sum(axis=1)-10000).max())})
print('Validated public pseudobulks',len(n),flush=True)
