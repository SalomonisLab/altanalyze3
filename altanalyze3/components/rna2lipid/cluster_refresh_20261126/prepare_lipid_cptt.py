"""Authorized full-panel output normalization; preserve immutable source predictions."""
from pathlib import Path
import json
import numpy as np
import anndata as ad
from output_scale import native_to_cptt,cptt_metadata
from run_cptt_refresh import WORK,ROOT,SHA,dump,model
OLD=ROOT/'model_updates/rna2lipid_v1_2_20261126'
WORK.mkdir(exist_ok=True)
for name in ['frozen','package']:
 p=WORK/name
 if not p.exists():p.symlink_to(OLD/name,target_is_directory=True)
b=model();out=WORK/'predictions';out.mkdir(exist_ok=True);checks=[]
for name in ['real_PB_v12','real_MC_v12','public_MC_v12']:
 obj=ad.read_h5ad(OLD/'predictions'/f'{name}.h5ad')
 assert list(obj.var_names)==list(b.output_lipids) and obj.uns['model_sha256']==SHA
 z=np.asarray(obj.X,dtype=float);linear=native_to_cptt(z);logged=np.log1p(linear)/np.log(2)
 obj.X=logged;obj.uns.update(cptt_metadata());obj.uns['log1p']={'base':2.};obj.uns['modality']='lipids'
 dest=out/f'{name}.h5ad'
 if dest.exists():raise ValueError('Preserve existing CPTT output: '+str(dest))
 obj.write_h5ad(dest,compression='lzf')
 checks.append(dict(source=name,profiles=obj.n_obs,features=obj.n_vars,min_linear=float(linear.min()),max_linear=float(linear.max()),max_total_error=float(abs(linear.sum(axis=1)-10000).max()),profiles_one_lipid_over_90_percent=int((linear.max(axis=1)>9000).sum()),negative_values=int((logged<0).sum())))
 print(checks[-1],flush=True)
 del obj,z,linear,logged
 dump(WORK/'NORMALIZATION_VALIDATION.json',dict(model_sha256=SHA,checks=checks,normalization='10000 * per-lipid linear prediction / sum of all 202 predictions',fitted_weights_changed=False,profile_or_feature_exclusions=False))
# Only the prespecified Natri smoke runs precede broader execution.
import run_cptt_refresh as run
expected=(WORK/'frozen/expected_contrasts.txt').read_text().splitlines()
for key in ['Natri2024__IPF_vs_Healthy','Natri2024__IPF_MoreFibrotic_vs_Healthy','Natri2024__IPF_LessFibrotic_vs_Healthy']:
 run.differential(expected.index(key)+1)
