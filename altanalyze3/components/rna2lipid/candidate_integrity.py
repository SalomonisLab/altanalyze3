"""Fail-closed guards for the user-paused LungMAP corrected-model comparison.

No scientific operation is performed by the status command. Local guards do
not authenticate a conversation or prevent someone from editing Python code.
Approval records must be grounded in an actual user response.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
import math
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
CONTRACT = HERE / 'integrity/baseline_contract.json'
STATE = HERE / 'integrity/decision_state.json'
BASELINE_CONTRACT_SHA256 = 'b2620153c969a566329d241003f54b3631e656d9acbf9677743d22bb47a0529c'
CCL3_PHASE = 'lung_CPTT_CCL3_removal_20261126'
CPM_CCL3_PHASE = 'lung_CPM_CCL3_refit_20261127'
CCL3_PHASES = (CCL3_PHASE, CPM_CCL3_PHASE)


class IntegrityError(RuntimeError):
    pass


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def read_json(path):
    try:
        value = json.loads(Path(path).read_text())
    except (OSError, ValueError) as exc:
        raise IntegrityError(f'Missing or unreadable integrity document: {path}. Ask the user; do not substitute.') from exc
    if not isinstance(value, dict):
        raise IntegrityError(f'Integrity document must be an object: {path}')
    return value


def exact_ids(expected, actual, label):
    expected, actual = list(expected), list(actual)
    expected_set, actual_set = set(expected), set(actual)
    duplicates = [key for key, count in Counter(actual).items() if count > 1]
    missing = [key for key in expected if key not in actual_set]
    extra = [key for key in actual if key not in expected_set]
    if duplicates or missing or extra:
        raise IntegrityError(f'{label} mismatch: missing={missing}, extra={extra}, duplicates={duplicates}. '
                             'STOP and ask for the source/mapping; do not intersect or discard records.')
    if actual != expected:
        raise IntegrityError(f'{label} order differs from the reviewed baseline; resolve the explicit mapping before execution.')


def require_method(expected, proposed):
    if proposed != expected:
        keys = sorted(set(expected) | set(proposed)) if isinstance(proposed, dict) else ['method']
        changed = [k for k in keys if not isinstance(proposed, dict) or expected.get(k) != proposed.get(k)]
        raise IntegrityError('Baseline method differs: ' + ', '.join(changed) +
                             '. STOP and discuss the concrete change with the user before proceeding.')


def checked_file(record, label):
    if not isinstance(record, dict) or not record.get('path') or not record.get('sha256'):
        raise IntegrityError(f'{label}: source path and SHA-256 are required; ask the user for the source.')
    path = Path(record['path'])
    # Cluster staging relocates bytes, never identities or the required digest.
    # The map is optional; every relocated file still passes the original hash.
    source_map = os.environ.get('RNA2LIPID_VERIFIED_SOURCE_MAP')
    if source_map and not path.is_file():
        relocated = read_json(source_map).get(str(path))
        if relocated:
            path = Path(relocated)
    if not path.is_file():
        raise IntegrityError(f'{label}: source is unavailable at {path}. Ask the user where it is; do not guess.')
    if sha256(path) != record['sha256']:
        raise IntegrityError(f'{label}: source hash changed after review: {path}. Reconcile and review before use.')
    return path


def validate_contract(contract):
    if contract.get('schema_version') != 1:
        raise IntegrityError('Unsupported or missing baseline contract schema.')
    for label in ('samples', 'lipids', 'genes'):
        ids = contract.get(label)
        if not isinstance(ids, list) or not ids or len(ids) != len(set(ids)):
            raise IntegrityError(f'Invalid baseline {label}; do not derive it from a candidate subset.')
    checked_file(contract.get('production_bundle'), 'Production bundle')
    for label, record in contract.get('pinned_code', {}).items():
        if label == 'api':
            # Deployment changes the runtime, not the historical baseline. A
            # preserved API must match the ORIGINAL contract hash exactly.
            snapshot = HERE / 'integrity/snapshots' / ('api_original_' + record['sha256'] + '.py')
            if snapshot.is_file():
                checked_file({'path': str(snapshot), 'sha256': record['sha256']},
                             'Immutable original API snapshot')
                continue
        checked_file(record, 'Pinned method code: ' + label)
    if set(contract.get('pinned_code', {})) != {'trainer', 'api', 'delivered_trainer'}:
        raise IntegrityError('The baseline must pin trainer, API and delivered trainer code.')


def require_review(state, manifest_digest, analysis_phase=None):
    if state.get('schema_version') != 1:
        raise IntegrityError('Missing or unsupported decision-state schema.')
    relevant = [x for x in state.get('questions', [])
                if analysis_phase is None or analysis_phase in x.get('required_for', [analysis_phase])]
    pending = [x for x in relevant if x.get('status') != 'resolved']
    phase_approved = (analysis_phase in CCL3_PHASES and
                      state.get('phase_status', {}).get(analysis_phase) == 'approved')
    if (state.get('analysis_status') != 'approved' and not phase_approved) or pending:
        question = pending[0].get('question', '') if pending else 'The user has not approved resuming this analysis.'
        raise IntegrityError('ANALYSIS BLOCKED. ' + question +
                             ' Wait for the user. Safeguard tests, silence and generic proceed instructions do not resolve it.')
    approval = state.get('phase_approvals', {}).get(analysis_phase, state.get('approval'))
    if not isinstance(approval, dict) or approval.get('manifest_sha256') != manifest_digest:
        raise IntegrityError('No user approval for this exact run manifest; do not reuse approval for a different run.')
    for field in ('user_message', 'conversation_reference'):
        if not isinstance(approval.get(field), str) or not approval[field].strip():
            raise IntegrityError('Approval requires the actual user message and conversation reference; never fabricate them.')
    if approval.get('granted_by') != 'user':
        raise IntegrityError('Only the user can authorize this paused analysis.')
    if analysis_phase is not None and approval.get('analysis_phase') != analysis_phase:
        raise IntegrityError('User approval does not cover this analysis phase.')
    for item in relevant:
        if not item.get('user_answer') or not item.get('resolution_evidence'):
            raise IntegrityError('A resolved question lacks its user answer or supporting evidence.')


def candidate_contract(contract, manifest, state):
    """Apply only the explicitly authorized D071 exclusion; never edit the baseline."""
    scope = manifest.get('approved_scope_change')
    if scope is None:
        return contract
    approved = state.get('approved_scope_change')
    if scope != approved or approved.get('granted_by') != 'user' or not approved.get('user_message'):
        raise IntegrityError('Candidate scope has no matching explicit user authorization.')
    expected = [s for s in contract['samples'] if s.startswith('D071_')]
    if (approved.get('excluded_donor') != 'D071' or
            set(approved.get('excluded_profiles', [])) != set(expected) or
            len(expected) != 5 or approved.get('required_lipid_outputs') != 202 or
            approved.get('required_RNA_inputs') != 1303):
        raise IntegrityError('Candidate scope differs from the specifically approved D071 exclusion.')
    result = dict(contract)
    result['samples'] = [s for s in contract['samples'] if s not in expected]
    if len(result['samples']) != approved.get('required_training_profiles'):
        raise IntegrityError('Approved training roster count does not match its explicit identities.')
    return result


def validate_provenance(provenance, contract):
    if provenance.get('schema_version') != 1 or provenance.get('data_role') != 'corrected_training_targets':
        raise IntegrityError('Corrected-target provenance is required; legacy reconstruction is not corrected evidence.')
    if provenance.get('unresolved') != []:
        raise IntegrityError('Corrected-target provenance contains unresolved dependencies. Ask the user and wait.')
    for kind, expected in [('sample_sources', contract['samples']), ('feature_sources', contract['lipids'])]:
        records = provenance.get(kind)
        if not isinstance(records, list):
            raise IntegrityError(f'Missing {kind}; every required identity needs provenance.')
        exact_ids(expected, [r.get('id') for r in records], kind)
        for record in records:
            if record.get('status') != 'verified' or not record.get('evidence') or not record.get('source_identifier'):
                raise IntegrityError(f'{kind}/{record.get("id")}: unresolved source or mapping. Ask the user before reconstruction.')
            checked_file(record.get('source'), f'{kind}/{record["id"]}')
    if not provenance.get('transformation_description'):
        raise IntegrityError('The corrected target transformation must be documented and reviewed.')
    if 'imputed_entries' not in provenance or not isinstance(provenance['imputed_entries'], list):
        raise IntegrityError('Explicitly enumerate target imputation, even when the list is empty.')
    if provenance['imputed_entries'] and not provenance.get('imputation_user_decision'):
        raise IntegrityError('Target imputation requires its specifically discussed user decision.')


def validate_tables(x, y, contract):
    exact_ids(contract['samples'], x.index, 'RNA training samples')
    exact_ids(contract['samples'], y.index, 'Lipid training samples')
    exact_ids(contract['genes'], x.columns, 'RNA input features')
    exact_ids(contract['lipids'], y.columns, 'Lipid output features')
    for name, frame in [('RNA', x), ('lipid targets', y)]:
        for row in frame.itertuples(index=False, name=None):
            try:
                valid = all(math.isfinite(float(v)) for v in row)
            except (TypeError, ValueError):
                valid = False
            if not valid:
                raise IntegrityError(f'Nonfinite or nonnumeric {name}. Ask about the missing source; do not fill or drop it automatically.')


def validate_run_manifest(manifest_path):
    """Validate authorization, exact intended method, files and provenance.

    Expected contract and decision-state paths are fixed. No force/skip flag.
    """
    contract, state = read_json(CONTRACT), read_json(STATE)
    if sha256(CONTRACT) != BASELINE_CONTRACT_SHA256:
        raise IntegrityError('Baseline contract changed; discuss and review it instead of narrowing it to fit a candidate.')
    manifest = read_json(manifest_path)
    require_review(state, sha256(manifest_path), manifest.get('analysis_phase'))
    validate_contract(contract)
    if manifest.get('schema_version') != 1 or manifest.get('baseline_contract_sha256') != sha256(CONTRACT):
        raise IntegrityError('Run manifest does not reference the reviewed baseline contract.')
    require_method(contract['method'], manifest.get('method'))
    validate_RNA_scale_change(manifest, state)
    for label, source in manifest.get('evaluation_sources', {}).items():
        checked_file(source, 'Evaluation source: ' + label)
    inputs = manifest.get('inputs', {})
    if set(inputs) != {'RNA', 'corrected_targets', 'provenance'}:
        raise IntegrityError('Run inputs must include RNA, corrected targets and complete provenance.')
    if inputs['RNA'] != contract['RNA_source']:
        raise IntegrityError('Training RNA source differs from the pinned production source.')
    paths = {key: checked_file(value, key) for key, value in inputs.items()}
    if inputs['corrected_targets'].get('data_role') != 'corrected_training_targets':
        raise IntegrityError('Legacy targets cannot stand in for corrected targets.')
    effective = candidate_contract(contract, manifest, state)
    effective = ccl3_contract(effective, manifest, state)
    provenance = read_json(paths['provenance'])
    if provenance.get('target_sha256') != inputs['corrected_targets']['sha256']:
        raise IntegrityError('Provenance is not bound to this target table.')
    validate_provenance(provenance, effective)
    return effective, paths


def ccl3_contract(contract, manifest, state):
    """Only Nathan's explicit CCL3 removal; retain every other identity."""
    change = manifest.get('approved_feature_exclusion')
    if change is None:
        if manifest.get('analysis_phase') in CCL3_PHASES:
            raise IntegrityError('CCL3 phase requires the explicit CCL3-only exclusion.')
        return contract
    approved = state.get('approved_CCL3_removal')
    if (manifest.get('analysis_phase') not in CCL3_PHASES or change != approved
            or not isinstance(approved, dict) or approved.get('granted_by') != 'user'
            or not approved.get('user_message') or not approved.get('conversation_reference')
            or approved.get('excluded_genes') != ['CCL3']):
        raise IntegrityError('Only the explicitly authorized CCL3 exclusion is permitted.')
    if 'CCL3' not in contract['genes']:
        raise IntegrityError('CCL3 is absent from the independently pinned baseline.')
    result = dict(contract)
    result['genes'] = [g for g in contract['genes'] if g != 'CCL3']
    plan = manifest.get('validation_plan', {})
    donors = sorted({s.split('_')[0] for s in result['samples']})
    if (plan.get('mode') != 'leave_one_donor_out_then_full_refit'
            or plan.get('held_out_donors') != donors
            or plan.get('final_training_samples') != result['samples']):
        raise IntegrityError('Validation must cover every donor and refit all approved profiles.')
    return result


def validate_RNA_scale_change(manifest, state):
    """Permit only the user's explicit CPM-to-CPTT training representation change."""
    change = manifest.get('approved_RNA_scale_change')
    if manifest.get('analysis_phase') == CPM_CCL3_PHASE:
        approval = state.get('approved_CPM_CCL3_refit')
        if (not isinstance(approval, dict)
                or manifest.get('approved_CPM_CCL3_refit') != approval
                or approval.get('granted_by') != 'user'
                or not approval.get('user_message')
                or not approval.get('conversation_reference')
                or approval.get('RNA_scale') != 'log2(CPM + 1)'
                or manifest.get('RNA_input_scale') != 'log2(CPM + 1)'
                or manifest.get('lipid_target_scale') != 'native_relative_log2'
                or manifest.get('lipid_output_scale') != 'log2(1 + lipid CPTT)'
                or approval.get('target_scale') != 'native_relative_log2'
                or approval.get('output_scale') != 'log2(1 + lipid CPTT)'
                or change is not None):
            raise IntegrityError('CPM refit requires explicit CPM+1 approval and unchanged lipid scales.')
        evidence = state.get('approved_RNA_scale_change', {}).get('verified_source_normalization', {})
        resolved = [q for q in state.get('questions', [])
                    if q.get('id') == 'lung_RNA_training_matrix_preprocessing_20261007']
        if (len(resolved) != 1 or resolved[0].get('status') != 'resolved'
                or resolved[0].get('provided_preprocessing_script') != evidence
                or resolved[0].get('verified_script_normalization') !=
                'log2(1 + df / column_sum(df) * 1000000)'):
            raise IntegrityError('CPM source units lack verified preprocessing provenance.')
        source_record = dict(evidence)
        if source_record.get('path') and not Path(source_record['path']).is_absolute():
            source_record['path'] = str(HERE.parents[1] / source_record['path'])
        checked_file(source_record, 'Verified original CPM normalization script')
        return
    if change is None:
        return
    approved = state.get('approved_RNA_scale_change')
    if (change != approved or not isinstance(approved, dict)
            or approved.get('granted_by') != 'user'
            or not approved.get('user_message')
            or not approved.get('conversation_reference')):
        raise IntegrityError('RNA scale change lacks matching explicit user authorization.')
    if (manifest.get('analysis_phase') not in ('lung_CPTT_model_20261008', CCL3_PHASE)
            or approved.get('source_scale') != 'log2(CPM + 1)'
            or approved.get('destination_scale') != 'log2(CP10k + 1)'
            or approved.get('formula') != 'log2(1 + (2**X - 1) / 100)'):
        raise IntegrityError('RNA transformation differs from the specifically approved CPTT model.')
    evidence = approved.get('verified_source_normalization', {})
    source_record = dict(evidence)
    if source_record.get('path') and not Path(source_record['path']).is_absolute():
        source_record['path'] = str(HERE.parents[1] / source_record['path'])
    checked_file(source_record, 'Verified RNA normalization script')
    resolved = [q for q in state.get('questions', [])
                if q.get('id') == 'lung_RNA_training_matrix_preprocessing_20261007']
    if (len(resolved) != 1 or resolved[0].get('status') != 'resolved'
            or resolved[0].get('provided_preprocessing_script') != evidence
            or resolved[0].get('verified_script_normalization') !=
            'log2(1 + df / column_sum(df) * 1000000)'):
        raise IntegrityError('Original RNA scale has not been resolved from the verified source.')


def training_RNA_for_manifest(x, manifest, state):
    validate_RNA_scale_change(manifest, state)
    if manifest.get('approved_RNA_scale_change') is None:
        return x
    import numpy as np
    values = x.to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values < 0).any():
        raise IntegrityError('CPM training values must be finite nonnegative log2(CPM + 1).')
    transformed = np.log1p(np.expm1(values * np.log(2)) / 100) / np.log(2)
    if not np.isfinite(transformed).all():
        raise IntegrityError('CPTT conversion produced nonfinite RNA; stop without filling or filtering.')
    import pandas as pd
    return pd.DataFrame(transformed, index=x.index, columns=x.columns)


def fit_verified_candidate(manifest_path, *, held_out_donor=None):
    """The candidate fitting gateway: all checks precede estimator fitting.

    Returns the normal trainer result without writing/deploying a bundle.
    Only an explicitly reviewed future full-panel run can reach this call.
    """
    contract, paths = validate_run_manifest(manifest_path)
    import pandas as pd
    import sklearn
    if sklearn.__version__ != contract['method']['sklearn_version']:
        raise IntegrityError('scikit-learn version differs from the deployed baseline.')
    x = pd.read_csv(paths['RNA'], index_col=0).T
    # These are the production source preprocessing operations, not a
    # candidate intersection. Missing required keys raise before fitting.
    x = x.T.groupby(level=0).mean().T
    x.index = x.index.str.strip()
    x.columns = x.columns.str.strip()
    try:
        x = x.loc[contract['samples'], contract['genes']].apply(pd.to_numeric, errors='raise')
    except (KeyError, ValueError) as exc:
        raise IntegrityError('Pinned RNA source no longer resolves every baseline identity. Ask the user.') from exc
    # Explicit baseline feature-median policy only; target filling is not done.
    x = x.fillna(x.median())
    y = pd.read_csv(paths['corrected_targets'], index_col=0)
    validate_tables(x, y, contract)
    x = training_RNA_for_manifest(x, read_json(manifest_path), read_json(STATE))
    validate_tables(x, y, contract)
    x_test = x
    if held_out_donor is not None:
        manifest = read_json(manifest_path)
        if (manifest.get('analysis_phase') not in CCL3_PHASES or
                held_out_donor not in manifest['validation_plan']['held_out_donors']):
            raise IntegrityError('This donor holdout is not covered by the authorized validation plan.')
        held = [s for s in contract['samples'] if s.split('_')[0] == held_out_donor]
        training = [s for s in contract['samples'] if s not in held]
        native = pd.read_csv(checked_file(manifest['evaluation_sources']['native_targets_before_NA_fill'],
                                         'Observed targets before authorized median filling'), index_col=0)
        exact_ids(contract['samples'], native.index, 'Observed target samples')
        exact_ids(contract['lipids'], native.columns, 'Observed target lipids')
        # The same approved per-lipid median policy, learned from this fit's
        # training donors only. Held-out measurements never enter fitted medians.
        y = native.loc[training].copy()
        y = y.fillna(y.median())
        x_test = x.loc[held].copy()
        x = x.loc[training].copy()
        validate_tables(x, y, dict(contract, samples=training))
    try:
        from .training import fit_sparse_lipidwise_elasticnet
    except ImportError:
        import sys
        sys.path.insert(0, str(HERE.parents[2]))
        from altanalyze3.components.rna2lipid.training import fit_sparse_lipidwise_elasticnet
    import inspect
    if sha256(inspect.getsourcefile(fit_sparse_lipidwise_elasticnet)) != contract['pinned_code']['trainer']['sha256']:
        raise IntegrityError('Loaded trainer is not the pinned baseline implementation.')
    # Recheck source hashes immediately before fitting.
    validate_run_manifest(manifest_path)
    return fit_sparse_lipidwise_elasticnet(x, y, x_test, **contract['method']['fit_settings'])


def reject_retired_workflow(name):
    """Old narrowed/alternative candidate drivers are not a permitted fallback."""
    raise IntegrityError(f'RETIRED WORKFLOW BLOCKED: {name}. This driver does not satisfy the requested '
        '202-lipid / 50-profile / 1303-gene production ElasticNetCV comparison. '
        'Do not bypass this guard or drop records. Resolve pending questions with the user; '
        'a future reviewed run must use fit_verified_candidate and its complete provenance manifest.')


def require_diagnostic_authorization(stage):
    """A pending source question also stops further reconstruction diagnostics."""
    state = read_json(STATE)
    for authorization in state.get('diagnostic_authorizations', []):
        if (authorization.get('stage') == stage and authorization.get('granted_by') == 'user'
                and authorization.get('user_message') and authorization.get('conversation_reference')):
            return
    raise IntegrityError(f'DIAGNOSTIC BLOCKED: {stage}. A source question is pending. '
        'Ask the user and wait before further searching or reconstruction; '
        'safeguard implementation is not authorization to resume scientific diagnostics.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--status', action='store_true', required=True)
    parser.parse_args()
    try:
        if sha256(CONTRACT) != BASELINE_CONTRACT_SHA256:
            raise IntegrityError('Baseline contract changed; explicit review is required.')
        validate_contract(read_json(CONTRACT))
        require_review(read_json(STATE), '')
    except IntegrityError as exc:
        print(json.dumps({'execution_allowed': False, 'reason': str(exc)}, indent=2))
        return 2
    print(json.dumps({'execution_allowed': False, 'reason': 'A specific reviewed run manifest is still required.'}))
    return 2


if __name__ == '__main__':
    raise SystemExit(main())
