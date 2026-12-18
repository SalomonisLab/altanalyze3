"""Diagnostic only: characterize prediction extrapolation without changing values."""
import pickle
import warnings
import numpy as np
import pandas as pd
import anndata as ad
import h5py
from run_refresh import ROOT, WORK, model, read_rows, align_genes, dump, SHA


def main():
    b=model();training=pd.read_csv(WORK/'frozen/training_RNA_log2_CP10k1.csv',index_col=0)
    targets=pd.read_csv(WORK/'frozen/candidate_training_lipids_log2.csv',index_col=0)
    assert training.shape==(45,1303) and targets.shape==(45,202)
    assert list(training.columns)==list(b.input_genes) and list(targets.columns)==list(b.output_lipids)
    with warnings.catch_warnings():warnings.simplefilter('ignore');raw=pickle.loads(b.bundle_path.read_bytes())
    records=[];extreme=[];contributions=[];states=[]
    for unit,name in [('MC','mc_persample'),('PB','pbsample_ALL')]:
        pred=ad.read_h5ad(WORK/f'predictions/real_{unit}_v12.h5ad');x=np.asarray(pred.X,dtype=float)
        source=ROOT/f'inputs/cellref2_v8_{name}_log2cp10k.h5ad';rna=ad.read_h5ad(source,backed='r');positions,missing=align_genes(rna.var_names,b)
        outside=(x<targets.min().to_numpy())|(x>targets.max().to_numpy())
        records.append({'unit':unit,'profiles':len(x),'lipids':202,'training_target_min':float(targets.min().min()),'training_target_max':float(targets.max().max()),'prediction_min':float(x.min()),'prediction_max':float(x.max()),'outside_per_lipid_training_range_values':int(outside.sum()),'all_values':x.size,'values_above_log2_127':int((x>127).sum()),'values_below_log2_minus126':int((x< -126).sum()),'values_abs_gt20':int((abs(x)>20).sum()),'values_abs_gt50':int((abs(x)>50).sum())})
        for (study,state),ix in pred.obs.groupby(['study_acronym','short_name' if unit=='MC' else 'cell_state'],observed=True).indices.items():
            v=x[ix];states.append({'unit':unit,'study':str(study),'state':str(state),'profiles':len(ix),'min':float(v.min()),'max':float(v.max()),'values_above_log2_127':int((v>127).sum()),'values_abs_gt50':int((abs(v)>50).sum()),'outside_per_lipid_training_range_fraction':float(outside[ix].mean())})
        selected=np.unique(np.r_[np.argpartition(x.ravel(),-12)[-12:],np.argpartition(x.ravel(),12)[:12]])
        with h5py.File(source) as handle:
            for flat in selected:
                i,j=divmod(int(flat),202);lipid=b.output_lipids[j];row=pred.obs.iloc[i]
                record={'unit':unit,'private_profile_index':i,'lipid':lipid,'native_log2_prediction':float(x[i,j]),'study':str(row.study_acronym),'state':str(row.short_name if unit=='MC' else row.cell_state),'training_lipid_min':float(targets.iloc[:,j].min()),'training_lipid_max':float(targets.iloc[:,j].max())};extreme.append(record)
                data=read_rows(handle,i,i+1).toarray().ravel();inputs=np.zeros(1303);valid=positions>=0;inputs[valid]=data[positions[valid]]
                z=(inputs-raw['scaler_x'].mean_)/raw['scaler_x'].scale_;est=raw['models'][lipid];genes=est['genes'];ix=pd.Index(b.input_genes).get_indexer(genes)
                contribution=z[ix]*est['model'].coef_*raw['scaler_y'].scale_[j]
                intercept=float(est['model'].intercept_*raw['scaler_y'].scale_[j]+raw['scaler_y'].mean_[j])
                reconstructed=intercept+float(contribution.sum());np.testing.assert_allclose(reconstructed,x[i,j],rtol=1e-6,atol=2e-5)
                for k in np.argsort(abs(contribution))[-8:][::-1]:
                    gene=genes[k];value=float(inputs[ix[k]])
                    contributions.append({**record,'gene':gene,'RNA_log2_CP10k1':value,'RNA_training_min':float(training[gene].min()),'RNA_training_max':float(training[gene].max()),'native_log2_contribution':float(contribution[k]),'model_intercept_native_log2':intercept,'RNA_input_absent_original_API_zero_fill':gene in missing})
        rna.file.close()
    folder=WORK/'validation/prediction_range';folder.mkdir(exist_ok=True)
    pd.DataFrame(states).to_csv(folder/'all_state_ranges.csv',index=False)
    pd.DataFrame(extreme).to_csv(folder/'extreme_predictions_PRIVATE.csv',index=False)
    pd.DataFrame(contributions).to_csv(folder/'extreme_contributions_PRIVATE.csv',index=False)
    dump(folder/'DIAGNOSTIC.json',{'model_sha256':SHA,'records':records,'data_changed':False,'features_or_profiles_excluded':False,'clipping_applied':False,'purpose':'Diagnose extrapolation before activation; no model or inference changes'})
    print(records,flush=True)


if __name__=='__main__':main()
