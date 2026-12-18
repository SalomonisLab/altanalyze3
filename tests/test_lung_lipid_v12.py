"""Prevent a bulk model from returning as the single-cell deployment default."""
import json
import shutil
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
from fastapi.testclient import TestClient

from altanalyze3.components.rna2lipid.api import (
    load_bundle, load_bulk_evaluation_bundle, DEFAULT_BUNDLE_PATH,
    BULK_EVALUATION_BUNDLE_PATH, LungSingleCellLipidBundle, LungBulkEvaluationLipidBundle)
from altanalyze3.components.rna2lipid.release import file_sha256, single_cell_release_manifest
from altanalyze3.components.rna2lipid.cli import build_parser
from altanalyze3.components.rna2lipid import candidate_integrity as gate

ROOT=Path(__file__).resolve().parents[1]/'altanalyze3'


def test_exact_artifact_identity_selects_class_after_copy(tmp_path):
    for original,cls in [(DEFAULT_BUNDLE_PATH,LungSingleCellLipidBundle),
                         (BULK_EVALUATION_BUNDLE_PATH,LungBulkEvaluationLipidBundle)]:
        destination=tmp_path/original.name
        shutil.copy2(original,destination)
        assert type(load_bundle(destination)) is cls


def test_registered_bulk_path_cannot_be_silently_replaced_by_single_cell_weights(tmp_path):
    import pickle
    import pytest
    from altanalyze3.components.rna2lipid import release
    destination=tmp_path/'bulk.pkl'
    shutil.copy2(DEFAULT_BUNDLE_PATH,destination)
    with patch.object(release,'RELEASE_BUNDLE_PATH',destination):
        with pytest.raises(ValueError,match='not the exact validated release'):
            release.verify_release_bundle(destination,pickle.loads(destination.read_bytes()))


def test_cli_defaults_to_single_cell_and_bulk_is_explicit():
    args=build_parser().parse_args(['model-info'])
    assert args.model_class=='single-cell'
    args=build_parser().parse_args(['model-info','--model-class','bulk-evaluation'])
    assert args.model_class=='bulk-evaluation'
    assert type(load_bundle()) is LungSingleCellLipidBundle
    assert type(load_bulk_evaluation_bundle()) is LungBulkEvaluationLipidBundle


def test_registry_stores_both_exact_artifacts_but_only_cptt_is_deployed_default():
    repo=ROOT/'model_repository'
    catalog=json.loads((repo/'catalog.json').read_text())
    models={m.get('model_object_class'):m for m in catalog['models'] if m.get('model_object_class')}
    for name in ['lung_single_cell_CPTT','lung_bulk_CPM_evaluation']:
        record=models[name];artifact=record['artifacts']['bundle']
        assert file_sha256(repo/artifact['repository_path'])==artifact['sha256']
    single,bulk=models['lung_single_cell_CPTT'],models['lung_bulk_CPM_evaluation']
    assert single['model_version']=='v1.2' and bulk['model_version']=='v1.1'
    assert all(d['model_version_id']!=bulk['model_version_id'] for d in catalog['defaults'])
    defaults=[d for d in catalog['defaults'] if d['component']=='rna2lipid']
    assert len(defaults)==6
    assert all(d['model_version_id']==single['model_version_id'] for d in defaults)
    assert bulk['status']=='internal-evaluation'


def test_web_reports_installed_artifact_without_predicting(tmp_path):
    from altanalyze3.components.cellHarmony.webapp.app import create_app
    app=create_app({'TESTING':True,'JOB_STORAGE':str(tmp_path)})
    with patch.object(LungSingleCellLipidBundle,'predict_from_adata',side_effect=AssertionError('No inference for metadata')):
        response=TestClient(app).get('/api/meta/lung-lipid-model')
    assert response.status_code==200
    record=response.json()
    assert record['model_version']=='v1.2'
    assert record['model_object_class']=='lung_single_cell_CPTT'
    assert record['artifacts']['bundle']['sha256']==single_cell_release_manifest()['bundle_sha256']
    assert record['RNA_input_scale']=='log2(CP10k + 1)'


def test_corrupt_original_snapshot_cannot_pass_historical_gate(tmp_path):
    contract=gate.read_json(gate.CONTRACT)
    folder=tmp_path/'integrity/snapshots';folder.mkdir(parents=True)
    (folder/('api_original_'+contract['pinned_code']['api']['sha256']+'.py')).write_text('corrupted')
    import pytest
    with patch.object(gate,'HERE',tmp_path):
        with pytest.raises(gate.IntegrityError,match='hash changed'):
            gate.validate_contract(contract)


def test_corrected_rna_normalization_and_full_lipid_fold_scale():
    model=load_bundle()
    source=ROOT/'components/rna2lipid/artifacts/lung_CPTT_model_20261126/training_RNA_log2_CP10k1.csv'
    x=pd.read_csv(source,index_col=0)
    pred=model.predict_from_dataframe(x,output_space='model').predictions
    np.testing.assert_allclose(np.log2(np.exp2(pred.iloc[0])/np.exp2(pred.iloc[1])),pred.iloc[0]-pred.iloc[1],atol=1e-12)
    assert pred.shape==(45,202)
    assert model.metadata['RNA_normalization_target_sum']==10000


def test_uploaded_counts_follow_cptt_model_input_through_scalable():
    import anndata as ad
    from altanalyze3.components.cellHarmony.cellHarmony_lite import normalize_adata
    from altanalyze3.components.cellHarmony.flask.pipeline import _build_imputed_lipid_adata
    model=load_bundle()
    x=pd.read_csv(ROOT/'components/rna2lipid/artifacts/lung_CPTT_model_20261126/training_RNA_log2_CP10k1.csv',index_col=0).iloc[:8]
    relative=np.expm1(x.to_numpy()*np.log(2))
    background=10000-relative.sum(axis=1,keepdims=True)
    assert (background>0).all()
    counts=np.rint(np.column_stack([relative,background])*100).astype(float)
    columns=list(model.input_genes)+['not_a_model_input']
    cells=[f'cell{i}' for i in range(8)]
    values=ad.AnnData(counts.copy(),obs=pd.DataFrame(index=cells),var=pd.DataFrame(index=columns))
    normalize_adata(values)
    result,summary=_build_imputed_lipid_adata(values)
    expected_input=pd.DataFrame(np.log2(1+counts/counts.sum(axis=1,keepdims=True)*10000),index=cells,columns=columns)
    expected=model.predict_from_dataframe(expected_input).predictions
    np.testing.assert_allclose(result.X,expected,atol=1e-6,rtol=1e-6)
    assert summary['RNA_input_scale']=='log2(CP10k + 1)'
    assert result.shape==(8,202)


def test_nonrepresentable_linear_exports_stop_without_clipping():
    import anndata as ad
    import pytest
    from altanalyze3.components.cellHarmony.flask.pipeline import _attach_imputed_expression_metadata
    values=ad.AnnData(np.array([[200.,-200.]]))
    with np.errstate(over='ignore',under='ignore'):
        with pytest.raises(ValueError,match='overflow/underflow'):
            _attach_imputed_expression_metadata(values,values.X,expression_scale='native_relative_log2',log_base=2)
