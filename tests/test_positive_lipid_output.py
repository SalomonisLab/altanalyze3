"""Protect positivity and real fold magnitudes, including very low abundances."""
import numpy as np
import pytest
from altanalyze3.components.rna2lipid.output_scale import (
    native_to_expression,expression_to_native,expression_to_abundance,
    native_to_abundance,mean_native_log2)


def test_actual_negative_prediction_has_positive_logged_expression():
    z=-1.9998391742433017
    x=native_to_expression(z)
    assert x>0
    np.testing.assert_allclose(expression_to_abundance(x),.250027870533372,rtol=1e-14)
    np.testing.assert_allclose(expression_to_native(x),z,atol=1e-14)


def test_entire_observed_prediction_range_roundtrips_without_clipping():
    z=np.r_[np.linspace(-360.1138000488281,656.7752075195312,10001),-2,0,2]
    x=native_to_expression(z)
    assert np.isfinite(x).all() and (x>0).all() and x.dtype==np.float64
    np.testing.assert_allclose(expression_to_native(x),z,atol=3e-13,rtol=1e-14)
    np.testing.assert_allclose(expression_to_abundance(x),native_to_abundance(z),rtol=2e-13)


def test_small_abundance_does_not_get_lost_by_adding_one():
    x=native_to_expression(-360.)
    assert x>0 and np.float32(x)==0 # float32 storage would silently erase it.
    assert expression_to_abundance(x)>0


def test_pseudobulk_means_and_folds_are_in_abundance_space():
    case=np.log2([.25,.75]);control=np.log2([.125,.375])
    c=expression_to_abundance(native_to_expression(case)).mean()
    n=expression_to_abundance(native_to_expression(control)).mean()
    np.testing.assert_allclose(c/n,2.,rtol=1e-14)
    np.testing.assert_allclose(mean_native_log2(case)-mean_native_log2(control),1.,atol=1e-14)
    # Merely subtracting the public logged means must not be used as log2FC.
    assert not np.isclose(native_to_expression(mean_native_log2(case))-native_to_expression(mean_native_log2(control)),1.)


@pytest.mark.parametrize('values',[np.array([np.nan]),np.array([np.inf]),np.array([-np.inf])])
def test_nonfinite_predictions_fail_instead_of_changing_coverage(values):
    with pytest.raises(ValueError,match='Nonfinite'):native_to_expression(values)


def test_unrepresentable_abundance_fails_without_clipping():
    with pytest.raises(ValueError,match='not representable'):native_to_abundance([2000.])
    with pytest.raises(ValueError,match='not representable'):native_to_expression([-2000.])


def lipid_pair():
    import anndata as ad
    import pandas as pd
    from altanalyze3.components.rna2lipid.release import single_cell_release_manifest
    from altanalyze3.components.rna2lipid.output_scale import public_metadata
    z=np.random.default_rng(173).normal(-6,.3,(12,202))
    z[:6,:5]+=1
    obs=pd.DataFrame({'condition':['case']*6+['control']*6,'state':'AT2-prolif',
                      'sample':[f'd{i//2}' for i in range(12)]},index=[f'c{i}' for i in range(12)])
    var=pd.DataFrame(index=single_cell_release_manifest()['Y_columns'])
    native=ad.AnnData(z,obs=obs,var=var,uns={'modality':'lipids','expression_scale':'native_relative_log2'})
    positive=ad.AnnData(native_to_expression(z),obs=obs.copy(),var=var.copy(),
                       uns={'modality':'lipids',**public_metadata()})
    return native,positive


def test_actual_differential_path_recovers_twofold_at_low_abundance():
    from altanalyze3.components.cellHarmony.cellHarmony_differential import _compute_pseudobulk_log2fc
    native,positive=lipid_pair()
    z=np.full((12,202),-2.);z[:6]=-1.
    positive.X=native_to_expression(z)
    result=_compute_pseudobulk_log2fc(positive,'condition','case','control')
    np.testing.assert_allclose(result.log2fc,1.,atol=1e-14)
    np.testing.assert_allclose(result.case_mean_linear,.5,atol=1e-14)
    np.testing.assert_allclose(result.control_mean_linear,.25,atol=1e-14)
    assert (result.case_mean_expr>0).all() and (result.control_mean_expr>0).all()
    assert not np.isclose(result.case_mean_expr.iloc[0]-result.control_mean_expr.iloc[0],1.)


@pytest.mark.parametrize('test',['wilcoxon','moderated'])
def test_output_encoding_does_not_change_original_tests_or_full_panel_BH(test):
    from altanalyze3.components.cellHarmony.cellHarmony_differential import _rank_genes_scanpy,_moderated_t_test
    native,positive=lipid_pair()
    if test=='wilcoxon':
        a=_rank_genes_scanpy(native,'condition','case','control','wilcoxon')
        b=_rank_genes_scanpy(positive,'condition','case','control','wilcoxon')
        for x,y in zip(a[1:],b[1:]):np.testing.assert_allclose(x.sort_index(),y.sort_index(),atol=1e-12,rtol=1e-10)
    else:
        a,n=_moderated_t_test(native,'condition','case','control','AT2-prolif')
        b,m=_moderated_t_test(positive,'condition','case','control','AT2-prolif')
        assert n==m==202
        for column in ['log2fc','pval','fdr']:
            np.testing.assert_allclose(a[column],b[column],atol=1e-12,rtol=1e-10)


def test_positive_streaming_and_disk_tests_retain_values_and_folds(tmp_path):
    import anndata as ad
    from altanalyze3.components.cellHarmony.flask.disk_predictions import PredictionWriter
    from altanalyze3.components.cellHarmony.flask.pipeline import _read_differential_h5ad
    from altanalyze3.components.cellHarmony.cellHarmony_differential import _moderated_t_test,_rank_genes_scanpy
    native,positive=lipid_pair()
    # The full observed range must survive both X and linear layers unchanged.
    positive.X[:, -2]=native_to_expression(-360.)
    positive.X[:, -1]=native_to_expression(657.)
    path=tmp_path/'positive.h5ad'
    writer=PredictionWriter(path,positive.obs,positive.var,dict(positive.uns),{},expression_scale='log2p1',log_base=2.)
    for start in range(0,12,3):writer.append(positive.X[start:start+3])
    writer.close()
    saved=ad.read_h5ad(path)
    assert saved.X.dtype==np.float64 and saved.layers['counts'].dtype==np.float64
    np.testing.assert_array_equal(saved.X,positive.X)
    assert (saved.X>0).all() and (saved.layers['counts']>0).all()
    disk=_read_differential_h5ad(path,disk_backed=True)
    try:
        a,_=_moderated_t_test(positive,'condition','case','control','AT2-prolif')
        b,_=_moderated_t_test(disk,'condition','case','control','AT2-prolif')
        for column in ['log2fc','pval','fdr']:
            np.testing.assert_allclose(a[column],b[column],atol=2e-12,rtol=1e-9)
        a=_rank_genes_scanpy(positive,'condition','case','control','wilcoxon')
        b=_rank_genes_scanpy(disk,'condition','case','control','wilcoxon')
        for x,y in zip(a[1:],b[1:]):np.testing.assert_allclose(x.sort_index(),y.sort_index(),atol=1e-12,rtol=1e-9)
    finally:disk._analysis_h5_handle.close()


def test_pseudobulk_decodes_then_means_and_encodes_without_panel_normalization():
    from altanalyze3.components.cellHarmony.imputed_pseudobulk import aggregate_imputed_predictions
    native,positive=lipid_pair()
    positive.X[:,-1]=native_to_expression(-360.)
    result,audit=aggregate_imputed_predictions(positive,population_col='state',sample_col='sample',covariate_col='condition',min_cells=2)
    expected=expression_to_abundance(positive.X).reshape(6,2,202).mean(axis=1)
    np.testing.assert_allclose(expression_to_abundance(result.X),expected,rtol=3e-13)
    assert (result.X>0).all() and result.X.dtype==np.float64
    assert not audit['feature_panel_total_normalized'] and not audit['model_recomputed']
