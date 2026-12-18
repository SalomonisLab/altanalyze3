import numpy as np
import pandas as pd
from altanalyze3.components.rna2lipid.output_scale import native_to_cptt,cptt_metadata

def test_complete_panel_normalization_matches_independent_ratio():
 a=np.arange(1,203,dtype=float)[None,:]
 expected=10000*a/a.sum(axis=1,keepdims=True)
 np.testing.assert_allclose(native_to_cptt(np.log2(a)),expected,rtol=1e-13)
 np.testing.assert_allclose(native_to_cptt(np.log2(a)+2000),expected,rtol=1e-12)

def test_public_api_and_grouping_normalize_before_averaging():
 from altanalyze3.components.rna2lipid.api import load_bundle
 b=load_bundle();x=pd.read_csv('components/rna2lipid/artifacts/lung_CPTT_model_20261126/training_RNA_log2_CP10k1.csv',index_col=0)
 z=b.predict_from_dataframe(x,output_space='model').predictions
 p=b.predict_from_dataframe(x).predictions
 a=np.expm1(p.to_numpy()*np.log(2))
 np.testing.assert_allclose(a.sum(axis=1),10000,rtol=1e-12)
 np.testing.assert_allclose(a,native_to_cptt(z.to_numpy()),rtol=1e-12)
 g=pd.Series(['all']*len(z),index=z.index)
 np.testing.assert_allclose(np.exp2(b._mean_prediction_groups(z,g)),a.mean(axis=0)[None,:],rtol=1e-12)

def test_cptt_folds_and_pseudobulks_use_normalized_linear_means():
 import anndata as ad
 from altanalyze3.components.rna2lipid.release import single_cell_release_manifest
 from altanalyze3.components.cellHarmony.cellHarmony_differential import _compute_pseudobulk_log2fc
 from altanalyze3.components.cellHarmony.imputed_pseudobulk import aggregate_imputed_predictions
 a=np.full((8,202),10000/202);a[:4,0]=100;a[4:,0]=50
 a[:,1:]=(10000-a[:,0,None])/201
 obj=ad.AnnData(np.log1p(a)/np.log(2),obs=pd.DataFrame({'condition':['case']*4+['control']*4,'sample':['a','a','b','b','c','c','d','d'],'state':'s'},index=[str(i) for i in range(8)]),var=pd.DataFrame(index=single_cell_release_manifest()['Y_columns']),uns={'modality':'lipids',**cptt_metadata()})
 f=_compute_pseudobulk_log2fc(obj,'condition','case','control');np.testing.assert_allclose(f.log2fc.iloc[0],1,atol=1e-13)
 pb,audit=aggregate_imputed_predictions(obj,population_col='state',sample_col='sample',covariate_col='condition',min_cells=2)
 np.testing.assert_allclose(pb.layers['counts'].sum(axis=1),10000,rtol=1e-12)
 assert audit['feature_panel_total_normalized'] and not audit['model_recomputed']
