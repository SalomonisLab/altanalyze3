"""Record exact local lung model objects, artifacts and evaluation history.

No commit, push, release upload or online activation is performed.
"""
from pathlib import Path
from datetime import datetime, timezone
import json
import shutil

from ..model_registry.snapshot import build_catalog, merge_catalog, archive_catalog
from ..model_registry.layout import apply_labels, write_layout
from ..model_registry.registry import REGISTRY_PATH, PACKAGE_ROOT, describe_model
from .release import single_cell_release_manifest, release_manifest, file_sha256
from .output_scale import cptt_metadata

HERE = Path(__file__).resolve().parent
EXTERNAL = Path('/Users/saljh8/Documents/GitHub/scalable-models')
LOCAL = PACKAGE_ROOT/'model_repository'
EVAL = HERE/'artifacts/lung_CPTT_model_20261126/IPF_evaluation'


def write(path, value):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(value,indent=2,sort_keys=True)+'\n')


def main():
    now=datetime.now(timezone.utc).isoformat()
    hold_path=HERE/'artifacts/CellRef2_v12_refresh_20261126/ACTIVATION_HOLD.json'
    hold=json.loads(hold_path.read_text()) if hold_path.exists() else None
    activation_held=hold is not None and hold.get('status')!='resolved'
    previous=json.loads(REGISTRY_PATH.read_text())
    labels=json.loads((EXTERNAL/'version_labels.json').read_text())
    for repo in [LOCAL,EXTERNAL]:
        archive_catalog(previous,repo)
    catalog=merge_catalog(previous,build_catalog('2026-11-26'))
    frozen=json.loads((HERE/'integrity/snapshots/catalog_before_CPTT_v12_20261126.json').read_text())
    unrelated={m['model_version_id']:m for m in frozen['models'] if m['component']!='rna2lipid'}
    catalog['models']=[unrelated.get(m['model_version_id'],m) for m in catalog['models']]
    catalog['defaults']=([d for d in frozen['defaults'] if d['component']!='rna2lipid']+
                         [d for d in catalog['defaults'] if d['component']=='rna2lipid'])
    single,bulk=single_cell_release_manifest(),release_manifest()
    records={r['model_version_id']:r for r in catalog['models']}
    object_models=[]
    for manifest,object_class,input_scale,use,trained_at in [
        (single,'lung_single_cell_CPTT','log2(CP10k + 1)','Default lung single-cell model in AltAnalyze3 and scALABLE','2026-11-26'),
        (bulk,'lung_bulk_CPM_evaluation','log2(CPM + 1)','Internal unmatched bulk RNA-seq evaluations only; prohibited in scALABLE single-cell inference',None)]:
        path=HERE/manifest['bundle_filename']
        identity=describe_model('rna2lipid',{'bundle':path},catalog_path=Path('/nonexistent'))
        mid=identity['model_version_id'];r=records[mid]
        version='v1.2' if manifest is single else 'v1.1'
        if mid not in labels:labels[mid]={'modality':'rna2lipid','variant':'lung','version':version}
        assert labels[mid]=={'modality':'rna2lipid','variant':'lung','version':version}
        artifact_relative=f"artifacts/sha256/{manifest['bundle_sha256']}/{path.name}"
        r.update(model_object_class=object_class,RNA_input_scale=input_scale,intended_use=use,
                 trained_at=trained_at, training_provenance_status='verified-source-and-pinned-method',
                 exact_training_roster=manifest['training_samples'],exact_input_roster=manifest['X_columns'],
                 exact_output_roster=manifest['Y_columns'],
                 target_scale=manifest['target_scale'],fold_definition=manifest['fold_definition'],
                 delivered_expression=cptt_metadata(),
                 local_default_observed_at=now if manifest is single else None,
                 online_deployment_verified=False,
                 declared_method={'estimator':'one sklearn ElasticNetCV per lipid',
                    'baseline_method':manifest['method'],'RNA_input_scale':input_scale,
                    'training_profiles':45,'RNA_inputs':1303,'lipid_outputs':202,
                    'target_scale':manifest['target_scale'],
                    'absolute_MS1_calibration_complete':False},
                 object_record=f'objects/{object_class}/model.json')
        if manifest is bulk:r['status']='internal-evaluation'
        elif activation_held:
            r.update(status='candidate-held',activation_status='held_pending_extrapolation_review',
                     quality_review='models/rna2lipid/v1.2/lung/evaluations/CellRef2/EXTRAPOLATION_REVIEW.md',
                     activation_hold=hold)
        r['artifacts']['bundle'].update(repository_path=artifact_relative,bytes=path.stat().st_size,
            url='https://raw.githubusercontent.com/SalomonisLab/scalable-models/main/'+artifact_relative)
        if manifest is single:
            r['evaluation']={'report':'models/rna2lipid/v1.2/lung/evaluations/IPF/IPF_V12_REPORT.md',
                             'verification':'models/rna2lipid/v1.2/lung/evaluations/IPF/VERIFICATION.json',
                             'scope':'Independent unmatched bulk IPF evaluation; no external-data tuning; measured log base unconfirmed'}
        for repo in [LOCAL,EXTERNAL]:
            dest=repo/artifact_relative;dest.parent.mkdir(parents=True,exist_ok=True)
            if dest.exists():assert file_sha256(dest)==manifest['bundle_sha256']
            else:shutil.copy2(path,dest)
            assert file_sha256(dest)==manifest['bundle_sha256']
        object_models.append((r,manifest,object_class))
    apply_labels(catalog,labels)
    for selection in catalog['defaults']+catalog.get('evaluation_objects',[]):
        record=records[selection['model_version_id']]
        for key in ('model_object_class','RNA_input_scale','intended_use'):
            if key in record:selection[key]=record[key]
        if record.get('activation_status'):selection['activation_status']=record['activation_status']
    for repo in [LOCAL,EXTERNAL]:
        archive_catalog(catalog,repo)
        write(repo/'catalog.json',catalog);write(repo/'version_labels.json',labels)
        write_layout(catalog,repo,components={'rna2lipid'})
        for r,manifest,object_class in object_models:
            folder=repo/Path(r['registry_path']).parent
            for field,ids in [('training_samples',manifest['training_samples']),('RNA_inputs',manifest['X_columns']),('lipid_outputs',manifest['Y_columns'])]:
                (folder/f'{field}.txt').write_text('\n'.join(ids)+'\n')
            write(repo/r['object_record'],{'object_class':object_class,'model_version':r['model_version'],
                  'model_version_id':r['model_version_id'],'model_display_id':r['model_display_id'],
                  'model_record':r['registry_path'],'artifact':r['artifacts']['bundle'],
                  'RNA_input_scale':r['RNA_input_scale'],'intended_use':r['intended_use'],
                  'delivered_expression':cptt_metadata(),
                  'standard_deployment':object_class=='lung_single_cell_CPTT' and not activation_held,
                  'activation_status':'held_pending_extrapolation_review' if object_class=='lung_single_cell_CPTT' and activation_held else 'role_assigned'})
            if manifest is single:
                write(folder/'release.json',manifest)
                evaluation=folder/'evaluations/IPF';evaluation.mkdir(parents=True,exist_ok=True)
                for name in ['IPF_V12_REPORT.md','VERIFICATION.json','all_360_threshold_results.csv',
                             'CPTT_v12_above80.csv','all_versions_all_202_lipids_original_means_and_statistics.csv',
                             'identical_lipid_comparisons_all_thresholds.csv']:
                    shutil.copy2(EVAL/name,evaluation/name)
                provenance=folder/'training';provenance.mkdir(exist_ok=True)
                for name in ['run_manifest.json','training_integrity.json','training_fit_summary.csv']:
                    shutil.copy2(EVAL.parent/name,provenance/name)
                for name in ['training.py','candidate_integrity.py','train_cptt_release.py','evaluate_cptt_v12.py',
                             'api.py','output_scale.py','release.py','ipf_utils.py']:
                    shutil.copy2(HERE/name,provenance/name)
                write(folder.parent/'manifest.json',{'model':r,'release':manifest,
                      'publication_scope':'model repository only; online application deployment is not part of this release'})
                (folder/'README.md').write_text((folder/'README.md').read_text()+
                    '\nExact artifact is stored in the repository at `'+r['artifacts']['bundle']['repository_path']+'`.\n\n'+
                    '[Independent IPF performance and methods](evaluations/IPF/IPF_V12_REPORT.md). '+
                    '[All thresholds](evaluations/IPF/all_360_threshold_results.csv).\n\n'+
                    'This release changes RNA training representation to CPTT; it preserves the complete panel and original ElasticNetCV procedure. '+
                    'The fitted lipid target remains native relative log2 z. Delivered expression is positive log2(1 + 2**z), '+
                    'stored in float64 with inverse abundance = expm1(expression * ln(2)). '+
                    'Folds are ratios of arithmetic mean abundances; subtracting delivered expression is incorrect. '+
                    'Original statistical tests use the decoded fitted target scale. '+
                    'Activation remains held while extreme out-of-domain predictions are investigated.\n')
            else:
                write(folder/'bulk_role_assignment_20261126.json',{'assigned_on':'2026-11-26',
                    'object_class':object_class,'scope':'Internal bulk evaluation only',
                    'historical_model_identity_preserved':True,'bundle_sha256':manifest['bundle_sha256'],
                    'note':'Historical v1.1 deployment records remain historical evidence; the new single-cell default is v1.2.'})
        events_path=repo/'deployment_events.json'
        events=json.loads(events_path.read_text())
        event_id='lung-CPTT-v1.2-local-default-20261126'
        if not any(e.get('id')==event_id for e in events['events']):
            events['events'].append({'id':event_id,'recorded_at':now,'scope':'local AltAnalyze3 checkout and model repositories',
                'event':'Configured and verified CPTT v1.2 as the lung single-cell default; CPM v1.1 restricted to internal bulk evaluation',
                'new_model_version_id':object_models[0][0]['model_version_id'],
                'previous_observed_model_version_id':object_models[1][0]['model_version_id'],
                'new_bundle_sha256':single['bundle_sha256'],'previous_bundle_sha256':bulk['bundle_sha256'],
                'source_approval_record':'AltAnalyze3 components/rna2lipid/integrity/decision_state.json deployment_authorization_v12',
                'online_deployment':False,'git_commit':None,'git_push':False,
                'retroactive_first_deployment_dates_inferred':False})
        events['note']='Dated events distinguish local configuration from online deployment; historical gaps remain unknown.'
        write(events_path,events)
        (repo/'models/rna2lipid/MODEL_SELECTION.md').write_text(
            '# Lung lipid model objects\n\n| Object class | Version | RNA input | Use |\n| --- | --- | --- | --- |\n'+
            '| lung_single_cell_CPTT | v1.2 | log2(CP10k + 1) | Standard AltAnalyze3 lung/scALABLE single-cell default |\n'+
            '| lung_bulk_CPM_evaluation | v1.1 | log2(CPM + 1) | Internal bulk evaluations only |\n\n'+
            'Use `load_bundle()` for CPTT and `load_bulk_evaluation_bundle()` for CPM. scALABLE rejects the bulk object. '+
            'These are separate Python classes and registry objects, with distinct fitted scalers and coefficients.\n\n'+
            'Each version card names its exact stored pickle and SHA-256, full ordered rosters, input/output scales, training source hashes, inference-code hashes and evaluation files. '+
            '`deployment_events.json` records observed changes and scope. `snapshots/` retains prior catalogs; `default_history.json` retains previously reconstructed Git intervals. '+
            'Per-run model_provenance records the actual artifact and inference identity used; old outputs are never relabeled with the current model. '+
            'Model-repository publication is authorized separately from application deployment. This release performs no online application deployment. Historical activation dates without evidence remain unknown.\n')
    write(REGISTRY_PATH,catalog)
    print(json.dumps({'new_model':object_models[0][0]['model_version_id'],
                      'bulk_model':object_models[1][0]['model_version_id'],'repositories':[str(LOCAL),str(EXTERNAL)]},indent=2))


if __name__=='__main__':
    main()
