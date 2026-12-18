"""Read-only diagnostic: actual pre-refresh DB versus candidate Natri AT2-prolif.

Run through LSF. No fitting, exclusions, database writes or activation. The
positive output round-trip is tested against the same fitted native predictions;
it is not claimed to correct a defective underlying abundance model.
"""
from pathlib import Path
import importlib.util
import json
import sys

import anndata as ad
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from statsmodels.stats.multitest import multipletests
from threadpoolctl import threadpool_limits

from run_refresh import WORK, SHA, digest, dump
from output_scale import native_to_expression, expression_to_native, expression_to_abundance


CONTRASTS = ['Natri2024__IPF_vs_Healthy',
             'Natri2024__IPF_MoreFibrotic_vs_Healthy',
             'Natri2024__IPF_LessFibrotic_vs_Healthy']


def signed_fold(log2fc):
    return np.where(log2fc >= 0, np.exp2(log2fc), -np.exp2(-log2fc))


def main():
    out = WORK / 'validation/positive_output_Natri_AT2_20261126'
    out.mkdir(parents=True, exist_ok=True)
    source = WORK / 'validation/IPF_states/all_models_all_202_original_means_and_tests.csv.gz'
    full = pd.read_csv(source, float_precision='round_trip')
    full = full[full.contrast.isin(CONTRASTS) & full.population.eq('AT2-prolif')].copy()
    for _, g in full.groupby(['contrast', 'unit', 'model']):
        assert len(g) == 202 and g.gene.nunique() == 202
    assert len(full) == 3 * 2 * 3 * 202
    legacy_path = WORK / 'validation/positive_output_Natri_AT2_20261126/legacy_database_exact_rows.csv'
    legacy = pd.read_csv(legacy_path, float_precision='round_trip')
    assert not legacy.duplicated(['contrast', 'unit', 'gene']).any()
    legacy['model'] = 'Actual LungMAP database before 2026-11-26'
    legacy['population'] = 'AT2-prolif'
    legacy['signed_fold'] = signed_fold(legacy.log2fc.to_numpy())
    full.to_csv(out / 'all_202_lipids_by_model.csv', index=False)

    summaries = []
    for (contrast, unit, model), g in pd.concat([full, legacy], ignore_index=True).groupby(['contrast', 'unit', 'model']):
        for stat, cutoff in [('all_available', None), ('raw_p', .05), ('BH', .05), ('BH', .1)]:
            q = g if cutoff is None else g[g['pval' if stat == 'raw_p' else 'fdr'] < cutoff]
            folds = np.exp2(q.log2fc.abs().to_numpy())
            row = dict(contrast=contrast, unit=unit, model=model, statistic=stat,
                       p_cutoff=cutoff, features_in_source=len(g), features_at_threshold=len(q),
                       source_complete_202=len(g) == 202,
                       n_case=int(g.n_case.iloc[0]), n_control=int(g.n_control.iloc[0]))
            for quantile, label in [(.25, 'q25'), (.5, 'median'), (.75, 'q75'), (.9, 'q90'), (1, 'max')]:
                row[label + '_absolute_fold'] = float(np.quantile(folds, quantile)) if len(q) else None
            for f in [1.1, 1.2, 1.5, 2, 10, 100]:
                row['n_fold_gt_' + str(f)] = int((folds > f).sum())
            summaries.append(row)
    pd.DataFrame(summaries).to_csv(out / 'fold_magnitude_summary.csv', index=False)

    # Retain actual stored p/BH and means without relabelling their scale or
    # interpreting an absent legacy row as zero effect or nonsignificance.
    paired = full[full.model.eq('CPTT v1.2')].merge(
        legacy.drop(columns=['model', 'population', 'signed_fold']),
        on=['contrast', 'unit', 'gene'], how='left', validate='one_to_one',
        suffixes=('_candidate', '_legacy'))
    assert len(paired) == 3 * 2 * 202
    paired['candidate_signed_fold'] = signed_fold(paired.log2fc_candidate.to_numpy())
    paired['legacy_signed_fold'] = signed_fold(paired.log2fc_legacy.to_numpy())
    paired['present_in_legacy_database'] = paired.log2fc_legacy.notna()
    paired.to_csv(out / 'candidate_vs_actual_legacy_every_lipid.csv', index=False)

    comparisons = []
    for (contrast, unit, model), g in full.groupby(['contrast', 'unit', 'model']):
        for base in [2, 10]:
            mult = 1 if base == 2 else np.log2(10)
            for stat, cutoff in [('raw_p', .05), ('BH', .05), ('BH', .1)]:
                realp = g.supplied_raw_p if stat == 'raw_p' else g.supplied_adjusted_p
                predp = g.pval if stat == 'raw_p' else g.fdr
                for measured_fold in [1.2, 1.5, 2]:
                    real = g.status.eq('matched') & (realp < cutoff) & (g.supplied_log_effect.abs() * mult > np.log2(measured_fold))
                    for predicted_fold in [1, 1.1, 1.2, 1.5, 2]:
                        predicted = (predp < cutoff) & (g.log2fc.abs() > np.log2(predicted_fold))
                        both = real & predicted
                        concordant = both & (g.supplied_log_effect * g.log2fc > 0)
                        discordant = both & (g.supplied_log_effect * g.log2fc < 0)
                        nc, nd = int(concordant.sum()), int(discordant.sum())
                        comparisons.append(dict(contrast=contrast, unit=unit, model=model,
                            measured_log_base=base, statistic=stat, p_cutoff=cutoff,
                            measured_fold_cutoff=measured_fold, imputed_fold_cutoff=predicted_fold,
                            measured_regulated_matchable_134=int(real.sum()),
                            imputed_regulated_full_202=int(predicted.sum()), concordant=nc,
                            discordant=nd, overlap=nc+nd,
                            agreement_percent=100*nc/(nc+nd) if nc+nd else None))
    pd.DataFrame(comparisons).to_csv(out / 'measured_IPF_agreement_all_thresholds.csv', index=False)

    engine_path = WORK / 'frozen/cellHarmony_differential.py'
    assert digest(engine_path) == '30f5bb9ab18dc57290b400da5cfb5a755e230872b7015cf5f4287674b99339f4'
    spec = importlib.util.spec_from_file_location('verified_frozen_engine', engine_path)
    engine = importlib.util.module_from_spec(spec); spec.loader.exec_module(engine)
    engine._independent_filter_mask = lambda x: np.ones(x.shape[1], dtype=bool)
    if not hasattr(pd.Series, 'nonzero'):
        pd.Series.nonzero = lambda self: np.asarray(self).nonzero()
    import selection_v8 as select
    checks, details = [], []
    with threadpool_limits(limits=2):
        for unit in ['MC', 'PB']:
            source_pred = WORK / f'predictions/real_{unit}_v12.h5ad'
            obj = ad.read_h5ad(source_pred)
            assert obj.uns['profile_role'] == 'real_unmixed_differential_input'
            assert obj.uns['model_sha256'] == SHA and obj.n_vars == 202
            pop = 'short_name' if unit == 'MC' else 'cell_state'
            obs = obj.obs.copy(); obs['_row'] = np.arange(obj.n_obs)
            assert obs.replicate_id.astype(str).is_unique
            obs.index = obs.replicate_id.astype(str)
            for contrast in CONTRASTS:
                selection = pd.read_csv(WORK / 'differentials' / contrast / unit / 'selected_real_replicates.tsv.gz', sep='\t')
                selection = selection[selection[pop].eq('AT2-prolif')]
                ca = selection[selection.Condition.eq('CASE')]
                co = selection[selection.Condition.eq('CONTROL')]
                ids = list(ca.replicate_id.astype(str)) + list(co.replicate_id.astype(str))
                selected = obs.loc[ids]
                assert selected[pop].map(select.canon).eq('AT2-prolif').all()
                z = np.asarray(obj.X[selected._row.to_numpy()], dtype=np.float64)
                x = native_to_expression(z); decoded = expression_to_native(x)
                np.testing.assert_allclose(decoded, z, atol=2e-12, rtol=2e-14)
                a = expression_to_abundance(x)
                nc = len(ca)
                case_log = logsumexp(z[:nc]*np.log(2), axis=0)/np.log(2)-np.log2(nc)
                ctrl_log = logsumexp(z[nc:]*np.log(2), axis=0)/np.log(2)-np.log2(len(co))
                exact = case_log - ctrl_log
                inverse_fold = np.log2(a[:nc].mean(axis=0)/a[nc:].mean(axis=0))
                wrong_fold = np.log2(1+a[:nc].mean(axis=0))-np.log2(1+a[nc:].mean(axis=0))
                np.testing.assert_allclose(inverse_fold, exact, atol=3e-12, rtol=3e-13)
                pvalues = []
                for values in [z, decoded]:
                    block = ad.AnnData(values, obs=pd.DataFrame({'Condition':pd.Categorical(['CASE']*nc+['CONTROL']*len(co))}), var=pd.DataFrame(index=obj.var_names), uns={'log1p':{'base':2.}})
                    if unit == 'PB':
                        frame, _ = engine._moderated_t_test(block,'Condition','CASE','CONTROL','AT2-prolif')
                        p = frame.set_index('gene').reindex(obj.var_names).pval.to_numpy()
                    else:
                        _, _, _, p = engine._rank_genes_scanpy(block,'Condition','CASE','CONTROL','wilcoxon')
                        p = p.reindex(obj.var_names).to_numpy()
                    pvalues.append(p)
                np.testing.assert_allclose(pvalues[0],pvalues[1],atol=2e-12,rtol=2e-10)
                saved = full[full.contrast.eq(contrast)&full.unit.eq(unit)&full.model.eq('CPTT v1.2')].set_index('gene').reindex(obj.var_names)
                np.testing.assert_allclose(pvalues[0],saved.pval,atol=1e-14,rtol=1e-10)
                np.testing.assert_allclose(exact,saved.log2fc,atol=2e-12,rtol=1e-12)
                fdr = multipletests(pvalues[1],method='fdr_bh')[1]
                np.testing.assert_allclose(fdr,saved.fdr,atol=2e-12,rtol=2e-10)
                checks.append(dict(contrast=contrast,unit=unit,lipids=202,n_case=nc,n_control=len(co),
                    native_min=float(z.min()),native_max=float(z.max()),
                    public_min=float(x.min()),public_max=float(x.max()),
                    negative_public_values=int((x<0).sum()),zero_public_values=int((x==0).sum()),
                    max_log2_fold_error=float(abs(inverse_fold-exact).max()),
                    max_raw_p_error=float(abs(pvalues[1]-pvalues[0]).max()),
                    max_BH_error=float(abs(fdr-saved.fdr.to_numpy()).max()),
                    all_p_and_BH_match_native_tests=True))
                detail=pd.DataFrame(dict(gene=obj.var_names,contrast=contrast,unit=unit,
                    case_mean_abundance=a[:nc].mean(axis=0),control_mean_abundance=a[nc:].mean(axis=0),
                    case_mean_public_expression=np.logaddexp2(0.,case_log),
                    control_mean_public_expression=np.logaddexp2(0.,ctrl_log),
                    correct_signed_fold=signed_fold(exact),
                    wrong_subtraction_signed_fold=signed_fold(wrong_fold),pval=pvalues[1],fdr=fdr))
                details.append(detail)
            del obj
    pd.concat(details,ignore_index=True).to_csv(out/'positive_output_fold_calculations_every_lipid.csv',index=False)
    dump(out/'VALIDATION.json',dict(model_sha256=SHA,
        no_fitting_or_model_change=True,no_feature_or_sample_exclusion=True,
        no_database_or_served_store_updated=True,
        old_database_source=json.loads((out/'legacy_database_source.json').read_text()),
        statistics_source_sha256=digest(source),frozen_engine_sha256=digest(engine_path),
        output_scale_helper_sha256=digest(Path(__file__).with_name('output_scale.py')),
        comparison='Actual pre-2026-11-26 database, saved full-panel comparators and CPTT v1.2',
        caveat='Positive encoding cannot correct out-of-domain fitted predictions; activation hold remains.',
        checks=checks))
    print(pd.DataFrame(summaries).query("contrast == 'Natri2024__IPF_vs_Healthy' and statistic == 'BH' and p_cutoff == .1").to_string(index=False),flush=True)
    print('ALL SIX ROUND-TRIP FOLD AND ORIGINAL-TEST CHECKS PASSED',flush=True)


if __name__ == '__main__':
    main()
