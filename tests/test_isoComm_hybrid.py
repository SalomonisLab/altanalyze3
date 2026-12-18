"""Regression checks for modality routing and exact-test availability."""
import unittest
import numpy as np
import pandas as pd
from pathlib import Path
import tempfile
from unittest.mock import patch
from altanalyze3.components.fastComm import isoComm_hybrid as h

class Hybrid(unittest.TestCase):
    def test_assay_stage_retains_full_score_universe_and_original_mixed_tests(self):
        case=np.array([True]*3+[False]*3)
        values=np.random.default_rng(15).random((2,2,6))
        active=np.array([True,False]);freq=np.ones((2,6))
        flags=pd.DataFrame({'mode':['GE','ISO']})
        data=(pd.DataFrame({'interaction':[0,1]}),['GE_state','ISO_state'],
              [str(i) for i in range(6)],case,None,None,None,None,flags)
        with tempfile.TemporaryDirectory() as temp:
            with patch.object(h,'build',return_value=((values,values+.1),freq,active)):
                pair_full,full=h.contrast(data,'full',Path(temp))
                pair_stage,stage=h.contrast(data,'stage',Path(temp),test_assays=['GE-ISO','ISO-GE'])
        for field in ['pair','interaction','n_case','n_reference','mean_case','mean_reference','delta']:
            np.testing.assert_array_equal(full[field],stage[field])
        types=pair_stage.assay.to_numpy()[stage['pair']]
        np.testing.assert_array_equal(full['p'][types!='GE-GE'],stage['p'][types!='GE-GE'])
        self.assertTrue(np.isnan(stage['p'][types=='GE-GE']).all())
        self.assertEqual(len(full['p']),len(stage['p']))

    def test_stromal_coverage_routes_same_source_for_both_conditions(self):
        flags = pd.DataFrame({'case':[4,2,0,3,0], 'healthy':[2,3,2,3,0]},
                             index=['Osteoblast','MSC','Vascular','HSC','unmeasured'])
        np.testing.assert_array_equal(h.state_modes(flags,'case','healthy','presence'),
                                      ['ISO','ISO','one_arm_ISO','ISO','GE'])
        np.testing.assert_array_equal(h.state_modes(flags,'case','healthy','coverage'),
                                      ['GE','GE','GE','ISO','GE'])
        self.assertEqual(list(flags.index),['Osteoblast','MSC','Vascular','HSC','unmeasured'])

    def test_supported_exact_rows_equal_approved_test(self):
        rng=np.random.default_rng(12)
        case=np.array([True]*4+[False]*5)
        x=rng.random((9,9));x[1,0]=np.nan;x[2,-1]=np.nan
        pd.testing.assert_frame_equal(h.exact_rows((x,case)),h._EXACT_TESTS(x,case))

    def test_large_design_keeps_scores_withholds_p_and_preserves_gate(self):
        case=np.array([True]*20+[False]*14)
        x=np.linspace(.1,.9,34)[None,:]
        with self.assertRaisesRegex(ValueError,'Exact enumeration exceeds design limit'):
            h._EXACT_TESTS(x,case)
        row=h.exact_rows((x,case)).iloc[0]
        self.assertTrue(np.isnan(row.p))
        self.assertEqual(row.n_case,20)
        self.assertEqual(row.n_reference,14)
        self.assertAlmostEqual(row.delta,x[0,:20].mean()-x[0,20:].mean())

    def test_mixed_capacity_rows_do_not_remove_any_donor(self):
        case=np.array([True]*20+[False]*14)
        x=np.vstack([np.arange(34,dtype=float),np.arange(34,dtype=float)])
        x[1,3:20]=np.nan;x[1,23:]=np.nan
        got=h.exact_rows((x,case))
        self.assertEqual(len(got),2)
        self.assertTrue(np.isnan(got.p.iloc[0]))
        self.assertAlmostEqual(got.p.iloc[1],h._EXACT_TESTS(x[1:],case).p.iloc[0])
        self.assertEqual(tuple(got[['n_case','n_reference']].iloc[0]),(20,14))
        self.assertEqual(tuple(got[['n_case','n_reference']].iloc[1]),(3,3))

if __name__=='__main__':unittest.main()
