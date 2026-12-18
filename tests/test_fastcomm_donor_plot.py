"""Regression checks for shared fastComm/isoComm donor plots."""
import tempfile
import unittest
from pathlib import Path

from matplotlib.figure import Figure
import numpy as np
import pandas as pd
from altanalyze3.components.fastComm.donor_plot import draw_comparison, read_comparisons
from altanalyze3.components.fastComm import isoComm_publication


class TestDonors(unittest.TestCase):
    def test_score_positions_and_raw_p(self):
        data = [[0, 0, .12, .12], [.102, .08, .08]]
        for p, mark in [(.000018035, "*"), (.01158,"*"), (.05,"ns"), (np.nan, None)]:
            ax = Figure().subplots()
            draw_comparison(ax, data, ["Young","Aged"], p, ylabel="Score")
            labels = [t.get_text() for t in ax.texts]
            if mark:
                self.assertIn(mark, labels)
                self.assertEqual(len(ax.lines[-1].get_xdata()), 4)
            else:
                self.assertEqual(labels, ["p unavailable"])
            self.assertEqual(len(ax.patches), 2)
            for v, dots, box in zip(data, ax.collections, ax.patches):
                np.testing.assert_array_equal(dots.get_offsets()[:,1], v)
                self.assertEqual(len(set(map(tuple, dots.get_offsets()))), len(v))
                self.assertLess(box.get_facecolor()[3], .2)
                np.testing.assert_allclose(dots.get_facecolors()[0,:3], box.get_facecolor()[:3])
        with self.assertRaises(ValueError):
            draw_comparison(Figure().subplots(),data,["a","b"],.02,ylabel="Score",ymax=.09)

    def test_shared_axis(self):
        self.assertIs(isoComm_publication.draw_comparison, draw_comparison)

    def test_no_selection_on_p_and_identity_checks(self):
        with tempfile.TemporaryDirectory() as temp:
            a,b=Path(temp)/"stats.tsv",Path(temp)/"donors.tsv"
            stats = pd.DataFrame(dict(sender=["S","S"],receiver=["A","B"],ligand="L",receptor="R",
                                      young_n=1,aged_n=1,young_mean=.2,aged_mean=.4,raw_p=[.8,.001]))
            stats.to_csv(a,sep="\t",index=False)
            records=stats.iloc[:,:4].merge(pd.DataFrame(dict(donor=["01","02"], group=["young","aged"],
                                                            score=[.2,.4])),how="cross")
            records.to_csv(b,sep="\t",index=False)
            rows=read_comparisons(a,b,["young","aged"])
            self.assertEqual([r[2] for r in rows],[.8,.001])
            for bad in [records.iloc[1:], pd.concat([records,records]),records.assign(receiver="C")]:
                bad.to_csv(b,sep="\t",index=False)
                with self.assertRaises(ValueError):
                    read_comparisons(a,b,["young","aged"])


if __name__ == "__main__":
    unittest.main()
