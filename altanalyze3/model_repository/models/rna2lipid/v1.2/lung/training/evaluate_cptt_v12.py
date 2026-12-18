"""Independent IPF evaluation of CPTT v1.2 against frozen previous evaluations.

No outcome-directed model calibration, new exclusions, matching or statistical test.
Preserves the full source roster, targets, previous outputs and scale assumptions.
"""
from pathlib import Path
import json
import pickle
import warnings

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests
from threadpoolctl import threadpool_limits

from .api import load_bundle
from .candidate_integrity import sha256, exact_ids
from .compare_bulk_ipf_models import signed_fold, GENES_TO_FILL
from .ipf_utils import donor_means, fold_table
from .scan_independent_bulk_lipid_thresholds import approved_bases, experimental_magnitude

HERE = Path(__file__).resolve().parent
OLD = HERE / 'artifacts/bulk_IPF_three_version_comparison_20261008'
RAW = OLD / 'full_panel_rerun'
OUT = HERE / 'artifacts/lung_CPTT_model_20261126/IPF_evaluation'
BUNDLE = HERE / 'rna2lipid_hs_lung_CPTT_v1_2_20261126_bundle.pkl'


def markdown(frame):
    return frame.to_markdown(index=False, floatfmt='.3g')


def scan(details, measured, bases):
    rows = []
    for version, d in details.groupby('version', sort=False):
        for base, status in bases:
            mag = experimental_magnitude(measured['log(IPF/Ctrl)'], base)
            matched_mag = experimental_magnitude(d.supplied_log_effect, base)
            for stat, p in [('BH', .1), ('BH', .05), ('raw_p', .05)]:
                source = 'IPF_vs_Ctrl_Ttest_p' if stat == 'raw_p' else 'IPF_vs_Ctrl_Ttest_padj'
                sp = d.supplied_raw_p if stat == 'raw_p' else d.supplied_adjusted_p
                pp = d.predicted_raw_p if stat == 'raw_p' else d.predicted_BH
                for mf in [1.2, 1.5, 2.]:
                    measured_all = measured[source].lt(p) & (mag > mf)
                    matched = d.status.eq('matched') & sp.lt(p) & (matched_mag > mf)
                    for pf in [1., 1.1, 1.2, 1.5, 2.]:
                        predicted = pp.lt(p) & d.predicted_signed_fold.abs().gt(pf)
                        overlap = matched & predicted
                        direction = d.supplied_log_effect * d.predicted_signed_fold
                        concordant, discordant = overlap & direction.gt(0), overlap & direction.lt(0)
                        assert int(concordant.sum()+discordant.sum()) == int(overlap.sum())
                        rows.append(dict(version=version, experimental_log_base=base, source_scale_status=status,
                            statistic=stat, p_cutoff=p, minimum_measured_bulk_fold=mf, minimum_imputed_fold=pf,
                            measured_regulated_full_544=int(measured_all.sum()),
                            measured_regulated_matchable_134=int(matched.sum()),
                            imputed_regulated_full_202=int(predicted.sum()),
                            concordant_up=int((concordant & d.supplied_log_effect.gt(0)).sum()),
                            concordant_down=int((concordant & d.supplied_log_effect.lt(0)).sum()),
                            concordant_total=int(concordant.sum()), discordant_total=int(discordant.sum()),
                            overlap=int(overlap.sum()), concordance_percent=100*concordant.sum()/overlap.sum() if overlap.sum() else np.nan,
                            concordant_lipids='; '.join(d.loc[concordant,'measured_feature']),
                            discordant_lipids='; '.join(d.loc[discordant,'measured_feature'])))
    return pd.DataFrame(rows)


def main():
    state = json.loads((HERE/'integrity/decision_state.json').read_text())
    assert state['deployment_authorization_v12']['granted_by'] == 'user'
    release = json.loads((HERE/'native_log2_release.json').read_text())
    fit = json.loads((OUT.parent/'training_integrity.json').read_text())
    assert sha256(BUNDLE) == fit['CPTT_bundle_sha256']
    prior_audit = json.loads((RAW/'comparison_audit.json').read_text())
    for path, expected in prior_audit['source_sha256'].items():
        if sha256(path) != expected:
            raise ValueError('Previously reviewed source changed: '+path)
    workbook = json.loads((HERE/'artifacts/Geremy_original_lipid_statistics_20261008/workbook_audit.json').read_text())['sources']['IPF']
    assert sha256(workbook['path']) == workbook['sha256']
    measured = pd.read_excel(workbook['path'])
    assert len(measured) == 544 and measured.iloc[:,0].is_unique
    metadata = pd.read_csv(RAW/'all_139_RNA_sample_metadata.csv', index_col=0)
    cpm = pd.read_csv(RAW/'log2_CPM_identical_RNA_inputs.csv', index_col=0)
    old_cptt = pd.read_csv(RAW/'log2_CP10k_identical_RNA_inputs.csv', index_col=0)
    exact_ids(release['X_columns'], cpm.columns, 'Independent RNA genes')
    exact_ids(metadata.index, cpm.index, 'All independent RNA profiles')
    cptt = np.log1p(np.expm1(cpm*np.log(2))/100)/np.log(2)
    training = pd.read_csv(OUT.parent/'training_RNA_log2_CP10k1.csv',index_col=0)
    exact_ids(release['training_samples'], training.index, 'Training median roster')
    # Same approved per-gene training-median policy, now on the CPTT model scale.
    mapping = pd.read_csv(RAW/'RNA_mapping_and_median_filling.csv')
    filled = mapping.loc[mapping.filled, 'gene'].tolist()
    assert set(filled) == set(GENES_TO_FILL)
    for gene in filled:
        cptt[gene] = training[gene].median()
    prior_detail = pd.read_csv(OLD/'independent_measured_and_imputed_fold_thresholds/all_202_original_means_and_statistics.csv',float_precision='round_trip')
    template = prior_detail[prior_detail.version.eq('New corrected model / CPM')].copy()
    exact_ids(release['Y_columns'], template.model_lipid, 'All independent model lipids')
    assert int(template.status.eq('matched').sum()) == 134
    source = measured.set_index(measured.columns[0])
    for row in template[template.status.eq('matched')].itertuples():
        for col,val in [('log(IPF/Ctrl)',row.supplied_log_effect),('IPF_vs_Ctrl_Ttest_p',row.supplied_raw_p),('IPF_vs_Ctrl_Ttest_padj',row.supplied_adjusted_p)]:
            np.testing.assert_allclose(source.loc[row.measured_feature,col],val,atol=1e-14,rtol=1e-12)
    cases = [('CPM v1.1 bulk evaluation',HERE/release['bundle_filename'],cpm),
             ('Previous v1.1 CP10k sensitivity',HERE/release['bundle_filename'],old_cptt),
             ('v1.1 on identical CPTT inputs',HERE/release['bundle_filename'],cptt),
             ('CPTT v1.2 single-cell',BUNDLE,cptt)]
    OUT.mkdir(exist_ok=True)
    details, checks = [], []
    diagnosis = metadata.groupby('donorid').diseasegroup.first()
    for version,path,x in cases:
        model = load_bundle(path)
        prediction = model.predict_from_dataframe(x, output_space='model').predictions
        assert prediction.shape == (139,202) and np.isfinite(prediction).all().all()
        # Independently execute every stored estimator, not the packed API path.
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            b = pickle.loads(path.read_bytes())
        z = pd.DataFrame(b['scaler_x'].transform(x), index=x.index, columns=x.columns)
        direct = b['scaler_y'].inverse_transform(np.column_stack([
            b['models'][lipid]['model'].predict(z[b['models'][lipid]['genes']]) for lipid in b['Y_columns']]))
        np.testing.assert_allclose(prediction,direct,atol=1e-11,rtol=1e-11)
        linear = np.exp2(prediction)
        donors, logs = donor_means(linear,metadata), donor_means(prediction,metadata)
        groups = diagnosis.loc[donors.index]
        assert groups.eq('IPF').sum()==20 and groups.eq('NDC').sum()==14
        stats = fold_table(donors,logs,groups,np.random.default_rng(20261007),2000)
        stats['signed_fold'] = signed_fold(stats.log2FC)
        raw = ttest_ind(logs.loc[groups.eq('IPF')],logs.loc[groups.eq('NDC')],equal_var=False,axis=0).pvalue
        np.testing.assert_allclose(stats.pvalue,raw,atol=1e-12,rtol=1e-10)
        np.testing.assert_allclose(stats.FDR,multipletests(raw,method='fdr_bh')[1],atol=1e-12,rtol=1e-10)
        if version in [cases[0][0],cases[1][0]]:
            rep='log2_CPM' if version==cases[0][0] else 'log2_CP10k'
            saved=pd.read_csv(RAW/f'candidate_{rep}_donor_balanced_all_202_differentials.csv',index_col=0)
            for col in ['IPF_mean','control_mean','log2FC','pvalue','FDR']:
                np.testing.assert_allclose(stats[col],saved[col],atol=1e-10,rtol=1e-10)
        tag=version.replace(' ','_').replace('.','p')
        prediction.to_csv(OUT/f'{tag}_all_139_predictions_log2.csv')
        donors.to_csv(OUT/f'{tag}_donor_predictions_linear.csv')
        stats.to_csv(OUT/f'{tag}_all_202_differentials.csv')
        d=template.copy();d['version']=version
        for dst,src in [('predicted_log2FC','log2FC'),('predicted_signed_fold','signed_fold'),('predicted_geometric_log2FC','geometric_log2FC'),('predicted_raw_p','pvalue'),('predicted_BH','FDR'),('predicted_IPF_mean_linear','IPF_mean'),('predicted_control_mean_linear','control_mean')]:
            d[dst]=stats.reindex(d.model_lipid)[src].to_numpy()
        details.append(d)
        checks.append({'version':version,'bundle':str(path),'bundle_sha256':sha256(path),'RNA_input_array_sha256':__import__('hashlib').sha256(np.ascontiguousarray(x).tobytes()).hexdigest(),'RNA_input_scale':'log2(CPM + 1)' if version==cases[0][0] else 'log2(CP10k + 1)','direct_estimator_max_error':float(np.max(abs(prediction.to_numpy()-direct)))})
    details=pd.concat(details,ignore_index=True)
    question=next(q for q in state['questions'] if q['id']=='bulk_IPF_experimental_log_effect_base_20261008')
    results=scan(details,measured,approved_bases(question))
    common_rows=[]
    new=details[details.version.eq(cases[-1][0])].set_index('model_lipid')
    for comparator in [cases[0][0],cases[1][0],cases[2][0]]:
        old=details[details.version.eq(comparator)].set_index('model_lipid')
        for row in results[results.version.eq(cases[-1][0])].itertuples():
            sp='supplied_raw_p' if row.statistic=='raw_p' else 'supplied_adjusted_p'
            pp='predicted_raw_p' if row.statistic=='raw_p' else 'predicted_BH'
            eligible=(new.status.eq('matched') & new[sp].lt(row.p_cutoff)
                & (experimental_magnitude(new.supplied_log_effect,row.experimental_log_base)>row.minimum_measured_bulk_fold)
                & new[pp].lt(row.p_cutoff) & old[pp].lt(row.p_cutoff)
                & new.predicted_signed_fold.abs().gt(row.minimum_imputed_fold)
                & old.predicted_signed_fold.abs().gt(row.minimum_imputed_fold))
            ca=eligible & (new.supplied_log_effect*new.predicted_signed_fold).gt(0)
            cb=eligible & (old.supplied_log_effect*old.predicted_signed_fold).gt(0)
            common_rows.append(dict(comparator=comparator,experimental_log_base=row.experimental_log_base,
                statistic=row.statistic,p_cutoff=row.p_cutoff,minimum_measured_bulk_fold=row.minimum_measured_bulk_fold,
                minimum_imputed_fold=row.minimum_imputed_fold,identical_lipid_overlap=int(eligible.sum()),
                CPTT_v12_concordant=int(ca.sum()),comparator_concordant=int(cb.sum()),
                identical_lipids='; '.join(new.index[eligible])))
    common=pd.DataFrame(common_rows)
    common.to_csv(OUT/'identical_lipid_comparisons_all_thresholds.csv',index=False)
    details.to_csv(OUT/'all_versions_all_202_lipids_original_means_and_statistics.csv',index=False)
    results.to_csv(OUT/'all_360_threshold_results.csv',index=False)
    selected=results[results.version.eq(cases[-1][0]) & results.concordance_percent.gt(80)]
    selected.to_csv(OUT/'CPTT_v12_above80.csv',index=False)
    columns=['version','statistic','p_cutoff','minimum_measured_bulk_fold','minimum_imputed_fold','measured_regulated_full_544','imputed_regulated_full_202','concordant_up','concordant_down','concordant_total','overlap','discordant_total','concordance_percent']
    fixed=results[results.experimental_log_base.eq(2) & results.minimum_measured_bulk_fold.isin([1.5,2]) & results.minimum_imputed_fold.eq(1.2)]
    lines=['# CPTT v1.2 independent IPF validation','',
        'Executed 2026-11-26. Single-cell deployment model evaluated using independent unmatched bulk IPF RNA and lung-tissue lipidomics. This is external directional validation, not matched patient-level abundance validation. No model tuning used these results.','',
        '## Fixed thresholds from the last evaluation','',markdown(fixed[columns]),'',
        '## Identical-lipid comparison at the same fixed thresholds','',
        'Both versions must pass their own significance and fold cutoffs on the same lipid. This controls the differing overlap denominators without changing the primary full-panel results.','',
        markdown(common[common.experimental_log_base.eq(2) & common.minimum_measured_bulk_fold.isin([1.5,2]) & common.minimum_imputed_fold.eq(1.2)].drop(columns='identical_lipids')),'',
        '## All CPTT v1.2 settings above 80 percent','',markdown(selected[ ['experimental_log_base']+columns]) if len(selected) else 'None.','',
        '## Methods and exact differences','',
        'Training retains all 202 lipids, 1,303 RNA inputs and 45 approved non-D071 profiles. Only RNA changes from log2(CPM+1) to log2(CP10k+1). The pinned lipid-wise ElasticNetCV trainer, correlation ranking, top-N grid, alpha/l1 grids, 3-fold CV, seeds, StandardScalers and native relative-log2 targets are unchanged. No MS1 offsets are invented for uncalibrated lipids.','',
        'Evaluation uses the same GSE213001 RNA roster (139 profiles predicted; 101 known apex/base IPF/control profiles in the primary contrast; 20 IPF and 14 control donors), full-precision Clair tissue workbook (544 features), and frozen 134-match mapping. All 202 predictions remain in the BH family and exports. Left/right region profiles are averaged, then apex/base receive equal donor weight. Welch tests operate on donor log predictions; folds are ratios of arithmetic means of positive 2**predictions. No added fold pseudocount or lipid-panel normalization.','',
        'The approved eight missing RNA genes retain the per-gene median policy. For v1.2 those medians use its CPTT training scale. The previous CP10k sensitivity had reused CPM medians for these eight genes; it is preserved and reproduced as originally evaluated. A separate v1.1 row on the identical corrected CPTT inputs isolates the effect of retraining.','',
        'Measured log base is still unconfirmed: provisional log2 is primary; separately labeled log10 sensitivity is retained. Measured folds >1.2, >1.5 and >2 are crossed with predicted folds >1 (no added cutoff), >1.1, >1.2, >1.5 and >2, and raw p<0.05, BH<0.05, BH<0.1 in both assays. Threshold scans are descriptive; all 360 settings are exported. Small overlaps remain explicitly visible.','',
        'Independent checks directly executed all 202 stored estimators; independently recalculated Welch/BH values; and reproduced the prior CPM and CP10k differential tables. New performance is reported separately from the historical CPM results.','',
        '## Every lipid and its original means, p-values and predictions','']
    for version,d in details.groupby('version',sort=False):
        lines += ['### '+version,'',markdown(d[['model_lipid','measured_feature','status','measured_control_mean','measured_IPF_mean','supplied_log_effect','supplied_raw_p','supplied_adjusted_p','predicted_control_mean_linear','predicted_IPF_mean_linear','predicted_signed_fold','predicted_raw_p','predicted_BH']]),'']
    lines += ['## Concordant and discordant lipid lists at every CPTT threshold','']
    for r in results[results.version.eq(cases[-1][0])].itertuples():
        lines += [f'**Measured base {r.experimental_log_base:g}; {r.statistic} <{r.p_cutoff:g}; measured fold >{r.minimum_measured_bulk_fold:g}; predicted fold >{r.minimum_imputed_fold:g}**','',f'Concordant ({r.concordant_total}): {r.concordant_lipids or "None"}.','',f'Discordant ({r.discordant_total}): {r.discordant_lipids or "None"}.','']
    (OUT/'IPF_V12_REPORT.md').write_text('\n'.join(lines)+'\n')
    audit={'model_checks':checks,'source_sha256':prior_audit['source_sha256'],'measured_workbook':workbook,'RNA_profiles':139,'IPF_donors':20,'control_donors':14,'all_outputs':202,'matched_features':134,'threshold_rows':len(results),'source_scale_confirmed':False,'all_numerical_checks_passed':True,'historical_CPM_and_CP10k_results_reproduced':True,'eight_missing_gene_medians_use_model_scale':True,'eight_missing_gene_training_medians':training[filled].median().to_dict(),'training_RNA_CPTT_sha256':sha256(OUT.parent/'training_RNA_log2_CP10k1.csv'),'script_sha256':sha256(__file__),'fitted_on_external_IPF':False}
    (OUT/'VERIFICATION.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(fixed[columns].to_string(index=False),flush=True)


if __name__=='__main__':
    with threadpool_limits(limits=1):
        main()
