"""Prespecified IPF threshold grid for the new and saved previous full-panel tests."""
from pathlib import Path
import json
import numpy as np
import pandas as pd

from run_refresh import WORK, SHA, dump, digest


def main():
    out=WORK/'validation/IPF_states';out.mkdir(parents=True,exist_ok=True)
    source=WORK/'frozen/all_versions_all_202_lipids_original_means_and_statistics.csv'
    mapping=pd.read_csv(source,float_precision='round_trip');mapping=mapping[mapping.version.eq('CPTT v1.2 single-cell')]
    assert len(mapping)==202 and mapping.model_lipid.is_unique and mapping.status.eq('matched').sum()==134
    measured_path=WORK/'frozen/10_results_with_statistics.xlsx';measured=pd.read_excel(measured_path)
    assert len(measured)==544 and measured.iloc[:,0].is_unique
    reference=measured.set_index(measured.columns[0])
    for r in mapping[mapping.status.eq('matched')].itertuples():
        np.testing.assert_allclose(reference.loc[r.measured_feature,['log(IPF/Ctrl)','IPF_vs_Ctrl_Ttest_p','IPF_vs_Ctrl_Ttest_padj']].to_numpy(float),[r.supplied_log_effect,r.supplied_raw_p,r.supplied_adjusted_p],atol=1e-13,rtol=1e-12)
    expected=(WORK/'frozen/expected_contrasts.txt').read_text().splitlines()
    ipf=[s for s in expected if '__IPF' in s and '_vs_Healthy' in s];assert len(ipf)==7
    frames=[]
    for contrast in ipf:
        m=json.loads((WORK/'differentials'/contrast/'COMPLETE.json').read_text());assert m['model_sha256']==SHA
        for r in m['records']:
            if r['status']!='ok':continue
            d=pd.read_csv(WORK/'differentials'/contrast/r['unit']/'all_202_tests.tsv.gz',sep='\t');d['contrast']=contrast;d['unit']=r['unit'];d['model']='CPTT v1.2';frames.append(d)
    old=pd.read_csv(WORK/'frozen/previous_IPF_all_202_tests.csv',float_precision='round_trip')
    assert set(old.model)=={'candidate_native_log2_202','current_explicit_log2'}
    old['model']=old.model.map({'candidate_native_log2_202':'Previous corrected CPM v1.1 on CPTT inputs','current_explicit_log2':'Original supported production'})
    full=pd.concat(frames+[old],ignore_index=True)
    assert set(full.contrast)==set(ipf)
    keep=['gene','population','contrast','unit','model','log2fc','pval','fdr','n_case','n_control','case_mean_expr','control_mean_expr']
    full=full[keep]
    joined=full.merge(mapping[['model_lipid','measured_feature','status','supplied_log_effect','supplied_raw_p','supplied_adjusted_p','measured_control_mean','measured_IPF_mean']],left_on='gene',right_on='model_lipid',how='left',validate='many_to_one')
    assert len(joined)==len(full) and joined.status.notna().all()
    joined['signed_fold']=np.where(joined.log2fc>=0,np.exp2(joined.log2fc),-np.exp2(-joined.log2fc))
    joined['comparison_kind']=np.where(joined.population.str.contains('__vs__'),'adjacent_state','same_state')
    joined.to_csv(out/'all_models_all_202_original_means_and_tests.csv.gz',index=False)
    results=[];unions={};union_info={}
    for (contrast,unit,model,state),g in joined.groupby(['contrast','unit','model','population'],sort=False):
        assert len(g)==202 and g.gene.nunique()==202
        match=g.status.eq('matched').to_numpy();effect=g.supplied_log_effect.to_numpy();pred=g.log2fc.to_numpy()
        for base in [2,10]:
            multiplier=1 if base==2 else np.log2(10)
            for stat,p in [('BH',.1),('BH',.05),('raw_p',.05)]:
                real_p=g.supplied_raw_p.to_numpy() if stat=='raw_p' else g.supplied_adjusted_p.to_numpy()
                model_p=g.pval.to_numpy() if stat=='raw_p' else g.fdr.to_numpy()
                measured_p=measured['IPF_vs_Ctrl_Ttest_p' if stat=='raw_p' else 'IPF_vs_Ctrl_Ttest_padj'].to_numpy()
                for mf in [1.2,1.5,2.]:
                    measured_gate=match&(real_p<p)&(np.abs(effect)*multiplier>np.log2(mf))
                    measured_count=int(((measured_p<p)&(measured['log(IPF/Ctrl)'].abs()*multiplier>np.log2(mf))).sum())
                    for pf in [1.,1.1,1.2,1.5,2.]:
                        predicted=(model_p<p)&(abs(pred)>np.log2(pf));overlap=measured_gate&predicted
                        concordant=overlap&(effect*pred>0);discordant=overlap&(effect*pred<0)
                        nc=int(concordant.sum());no=int(discordant.sum());assert nc+no==int(overlap.sum())
                        lipids=g.loc[concordant,'measured_feature'].tolist();opposite=g.loc[discordant,'measured_feature'].tolist()
                        up=g.loc[concordant&(effect>0),'measured_feature'].tolist();down=g.loc[concordant&(effect<0),'measured_feature'].tolist()
                        row=dict(contrast=contrast,unit=unit,model=model,population=state,comparison_kind='adjacent_state' if '__vs__' in state else 'same_state',experimental_log_base=base,statistic=stat,p_cutoff=p,minimum_measured_fold=mf,minimum_imputed_fold=pf,n_case=int(g.n_case.iloc[0]),n_control=int(g.n_control.iloc[0]),measured_regulated_full_544=measured_count,measured_regulated_matchable_134=int(measured_gate.sum()),imputed_regulated_full_202=int(predicted.sum()),concordant_up=len(up),concordant_down=len(down),concordant=nc,discordant=no,overlap=nc+no,agreement_percent=100*nc/(nc+no) if nc+no else np.nan,concordant_lipids='; '.join(lipids),discordant_lipids='; '.join(opposite))
                        results.append(row)
                        if '__vs__' not in state:
                            key=(contrast,unit,model,base,stat,p,mf,pf)
                            union_info[key]={'measured_regulated_full_544':measured_count,'measured_regulated_matchable_134':int(measured_gate.sum())}
                            u=unions.setdefault(key,{'up':{},'down':{},'opposite':{}})
                            for tag,names in [('up',up),('down',down),('opposite',opposite)]:
                                for name in names:u[tag].setdefault(name,[]).append(state)
    summary=pd.DataFrame(results);summary.to_csv(out/'all_state_thresholds.csv.gz',index=False)
    good=summary[summary.model.eq('CPTT v1.2')&summary.agreement_percent.gt(80)&summary.overlap.gt(0)].sort_values(['concordant','agreement_percent'],ascending=False)
    good.to_csv(out/'CPTT_v12_above80_all_thresholds.csv.gz',index=False)
    union_rows=[];lipid_rows=[]
    keys=['contrast','unit','model','experimental_log_base','statistic','p_cutoff','minimum_measured_fold','minimum_imputed_fold']
    for key,u in unions.items():
        row=dict(zip(keys,key));c=set(u['up'])|set(u['down']);opposite=set(u['opposite']);union_rows.append({**row,**union_info[key],'concordant_up':len(u['up']),'concordant_down':len(u['down']),'concordant_union':len(c),'discordant_any_state':len(opposite),'concordant_and_discordant_in_different_states':len(c&opposite),'concordant_lipids':'; '.join(sorted(c))})
        if key[2]=='CPTT v1.2':
            for name in sorted(c|opposite):lipid_rows.append({**row,'lipid':name,'concordant_cell_states':'; '.join(u['up'].get(name,[])+u['down'].get(name,[])),'discordant_cell_states':'; '.join(u['opposite'].get(name,[]))})
    pd.DataFrame(union_rows).to_csv(out/'cohort_concordant_unions.csv.gz',index=False)
    pd.DataFrame(lipid_rows).to_csv(out/'CPTT_v12_all_lipid_state_assignments.csv.gz',index=False)
    primary=summary[summary.experimental_log_base.eq(2)&summary.minimum_measured_fold.eq(1.5)&summary.minimum_imputed_fold.eq(1.2)&summary.statistic.eq('BH')&summary.p_cutoff.eq(.1)&summary.comparison_kind.eq('same_state')]
    best=primary.sort_values(['concordant','agreement_percent'],ascending=False).groupby(['contrast','unit','model'],sort=False).head(1)
    best.to_csv(out/'best_states_fixed_BH010_measured15_imputed12.csv',index=False)
    paired=[]
    groupkeys=['contrast','unit','population','experimental_log_base','statistic','p_cutoff','minimum_measured_fold','minimum_imputed_fold']
    new=summary[summary.model.eq('CPTT v1.2')].set_index(groupkeys)
    for label in ['Previous corrected CPM v1.1 on CPTT inputs','Original supported production']:
        prior=summary[summary.model.eq(label)].set_index(groupkeys);common=new.index.intersection(prior.index)
        a=new.loc[common];b=prior.loc[common]
        for k,ra,rb in zip(common,a.to_dict('records'),b.to_dict('records')):
            paired.append({**dict(zip(groupkeys,k)),'comparator':label,'same_case_control_replicate_counts':ra['n_case']==rb['n_case'] and ra['n_control']==rb['n_control'],'v12_concordant':ra['concordant'],'prior_concordant':rb['concordant'],'v12_overlap':ra['overlap'],'prior_overlap':rb['overlap'],'v12_agreement_percent':ra['agreement_percent'],'prior_agreement_percent':rb['agreement_percent']})
    pd.DataFrame(paired).to_csv(out/'same_state_threshold_comparisons.csv.gz',index=False)
    intersections=[]
    for unit in ['PB','MC']:
        for base in [2,10]:
            for stat,p in [('BH',.1),('BH',.05),('raw_p',.05)]:
                for mf in [1.2,1.5,2.]:
                    for pf in [1.,1.1,1.2,1.5,2.]:
                        names=[]
                        for cohort in ['Adams2020__IPF_vs_Healthy','Natri2024__IPF_vs_Healthy']:
                            u=unions.get((cohort,unit,'CPTT v1.2',base,stat,p,mf,pf),{'up':{},'down':{}});names.append(set(u['up'])|set(u['down']))
                        common=names[0]&names[1];intersections.append(dict(unit=unit,experimental_log_base=base,statistic=stat,p_cutoff=p,minimum_measured_fold=mf,minimum_imputed_fold=pf,Adams=len(names[0]),Natri=len(names[1]),intersection=len(common),lipids='; '.join(sorted(common))))
    pd.DataFrame(intersections).to_csv(out/'Adams_Natri_intersection.csv',index=False)
    dump(out/'VERIFICATION.json',{'model_sha256':SHA,'source_sha256':{str(p):digest(p) for p in [source,measured_path,WORK/'frozen/previous_IPF_all_202_tests.csv']},'independent_IPF_contrasts':ipf,'model_outputs':202,'matchable_measured_lipids':134,'measured_panel':544,'all_state_threshold_rows':len(summary),'measured_log_base':'provisional log2, separately labelled log10 sensitivity','threshold_selection':'descriptive sensitivity analysis, not confirmatory independent optimization','adjacent_state_results':'retained but excluded from primary same-state rankings/unions','private_donor_identifiers_in_outputs':False})
    print(best[['contrast','unit','model','population','concordant','overlap','agreement_percent']].to_string(index=False),flush=True)


if __name__=='__main__':main()
