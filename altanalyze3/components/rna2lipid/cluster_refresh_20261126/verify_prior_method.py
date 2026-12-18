"""Verify previous IPF arm identities and unchanged statistical function ASTs."""
import ast
import hashlib
import os
import pandas as pd
import anndata as ad
from run_refresh import WORK, ROOT, dump
os.environ['CELLREF2_CROSSWALK']=str(WORK/'frozen/crosswalk.tsv')
import selection_v8 as select


def main():
    expected={'_rank_genes_scanpy':'6427e0128e2341655e613d5f0e7536fccbe60097f70e0cfa2c16f724abc6a440','_moderated_t_test':'47d3e995787285695077e38449ce5f8fe8091768f7c794fa9ca5a5381c598ebb'}
    source=WORK/'frozen/cellHarmony_differential.py'
    # Python versions serialize optional AST fields differently. Verify the
    # independently archived prior engine's complete bytes instead (stronger).
    expected_file_sha='30f5bb9ab18dc57290b400da5cfb5a755e230872b7015cf5f4287674b99339f4'
    assert hashlib.sha256(source.read_bytes()).hexdigest()==expected_file_sha
    tree=ast.parse(source.read_text())
    actual={n.name:hashlib.sha256(ast.dump(n,include_attributes=False).encode()).hexdigest() for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in expected}
    historical=pd.read_csv(WORK/'frozen/historical_IPF_registry.tsv',sep='\t').fillna('')
    current=pd.read_csv(WORK/'frozen/previous_IPF_all_202_tests.csv',usecols=['contrast','unit','population','n_case','n_control']).drop_duplicates()
    records=[]
    for unit,name,pop in [('MC','mc_persample','short_name'),('PB','pbsample_ALL','cell_state')]:
        obj=ad.read_h5ad(ROOT/f'inputs/cellref2_v8_{name}_log2cp10k.h5ad',backed='r');obs=obj.obs.copy();obs[pop]=obs[pop].map(select.canon)
        uid=obs.Study_internal.astype(str)+'|'+obs.Sample.astype(str)
        for row in historical.itertuples():
            folder=WORK/'differentials'/row.contrast_id/unit
            if not (folder/'selected_real_replicates.tsv.gz').exists():continue
            chosen=pd.read_csv(folder/'selected_real_replicates.tsv.gz',sep='\t',index_col=0)
            def keys(s):return {'|'.join(k.split('|')[-2:]) for k in str(s).split(';') if k and k!='nan'}
            ca=uid.isin(keys(row.case_keys));co=uid.isin(keys(row.control_keys));assert not (ca&co).any()
            count=0
            states=current[current.contrast.eq(row.contrast_id)&current.unit.eq(unit)]
            for r in states.itertuples():
                case_state,control_state=r.population.split('__vs__') if '__vs__' in r.population else (r.population,r.population)
                for condition,mask,state,n in [('CASE',ca,case_state,int(r.n_case)),('CONTROL',co,control_state,int(r.n_control))]:
                    old_ids=set(obs.loc[mask&obs[pop].eq(state),'replicate_id'].astype(str))
                    new_ids=set(chosen.index[chosen.Condition.eq(condition)&chosen[pop].eq(state)])
                    assert old_ids==new_ids and len(new_ids)==n,(row.contrast_id,unit,r.population,condition)
                count+=1
            records.append({'contrast':row.contrast_id,'unit':unit,'identical_case_control_ID_sets_verified_populations':count})
        obj.file.close()
    assert sum(r['identical_case_control_ID_sets_verified_populations'] for r in records)==578
    dump(WORK/'validation/prior_method_and_replicate_ID_parity.json',{'entire_statistical_engine_byte_identical_to_last_evaluation':expected_file_sha,'raw_statistical_function_AST_hashes_cluster_Python':actual,'retained_PB_test':'moderated t, shrinkage 0.2, minimum 3 per arm','retained_MC_test':'Scanpy Wilcoxon, tie_correct=False, minimum 5 per arm','metacell_cap':None,'identical_case_control_ID_sets':True,'population_unit_contexts':578,'records':records,'private_replicate_IDs_exported':False})
    print('All 578 prior IPF state/unit replicate-ID contexts matched exactly',flush=True)


if __name__=='__main__':main()
