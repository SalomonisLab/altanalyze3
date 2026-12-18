"""Verify every real COPD RNA profile against its independent ln1p counterpart."""
import h5py
import anndata as ad
import numpy as np
from scipy import sparse
from run_refresh import ROOT, WORK, read_rows, dump


def main():
    records=[]
    for unit,name in [('MC','mc_persample'),('PB','pbsample_ALL')]:
        src=ROOT/f'inputs/cellref2_v8_{name}_log2cp10k.h5ad';old=ROOT/f'inputs/copd_{unit.lower()}_ln1pcp10k.h5ad'
        a=ad.read_h5ad(src,backed='r');b=ad.read_h5ad(old,backed='r');index=a.obs_names.get_indexer(b.obs_names)
        assert (index>=0).all() and len(set(index))==len(index)
        assert list(a.var_names)==list(b.var_names)
        assert a.obs.iloc[index].study_acronym.astype(str).eq('Zhang 2026 NatGenet').all()
        for col in ['Sample','Donor']:
            np.testing.assert_array_equal(a.obs.iloc[index][col].astype(str),b.obs[col].astype(str))
        worst=0.;checked=0
        with h5py.File(src) as ah,h5py.File(old) as bh:
            for start in range(0,len(index),512):
                stop=min(start+512,len(index));positions=index[start:stop]
                # Chunked contiguous sparse reads avoid AnnData/SciPy's backed
                # fancy-index incompatibility without changing any values.
                order=np.argsort(positions);sorted_pos=positions[order];blocks=[];run=0
                for j in range(1,len(sorted_pos)+1):
                    if j==len(sorted_pos) or sorted_pos[j]!=sorted_pos[j-1]+1:
                        blocks.append(read_rows(ah,int(sorted_pos[run]),int(sorted_pos[j-1])+1));run=j
                target=sparse.vstack(blocks).tocsr()[np.argsort(order)]
                expected=read_rows(bh,start,stop).astype(np.float64)/np.log(2)
                delta=(target-expected).tocsr();maximum=float(abs(delta.data).max(initial=0));worst=max(worst,maximum)
                if maximum>3e-6:raise ValueError(f'{unit}: ln/log2 source discrepancy {maximum}; do not silently substitute')
                checked+=target.shape[0]
        records.append({'unit':unit,'rows':checked,'genes':a.n_vars,'values_checked_including_structural_zeros':checked*a.n_vars,'max_log2_difference':worst,'all_IDs_samples_and_donors_match':True,'source_log2':str(src),'source_ln':str(old),'conversion':'ln(1+CP10k) / ln(2); no additional normalization'})
        a.file.close();b.file.close();print(unit,'verified',checked,'rows; max error',worst,flush=True)
    dump(WORK/'validation/COPD_all_profile_scale_equivalence.json',{'records':records,'no_data_changed':True})


if __name__=='__main__':main()
