import unittest
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

try:
    import isoComm_functional as mod
except ImportError:
    from altanalyze3.components.fastComm import isoComm_functional as mod


class Functional(unittest.TestCase):
    def setUp(self):
        self.case = np.array([True] * 3 + [False] * 3)
        self.cat = pd.DataFrame(
            {
                "gene": ["a", "a", "b", "b"],
                "proxy": ["retained", "NMD risk", "retained", "reference differs"],
                "uniprot": "P",
            }
        )
        self.x = np.array([[4, 1, 1, 1]] * 3 + [[1, 4, 1, 1]] * 3)

    def score(self, v):
        g, idx, total, frac, known = mod.partition(csr_matrix(v), self.cat)
        x = np.where(known, frac[:, :, 0], np.nan)
        return mod.combine(x[:, 0][None, :], x[:, 1][None, :], self.case).iloc[0]

    def test_abundance_invariant(self):
        scaling = np.random.default_rng(12).integers(1, 200, (6, 2)).repeat(2, axis=1)
        base = self.score(self.x)
        pd.testing.assert_series_equal(base, self.score(self.x * scaling))
        self.assertAlmostEqual(base.delta, 0.3)
        self.assertAlmostEqual(base.ligand_term, 0.3)
        self.assertAlmostEqual(base.receptor_term, 0)
        self.assertAlmostEqual(base.p, 0.1)

    def test_usage_swap(self):
        a = self.score(self.x)
        b = self.score(self.x[:, [1, 0, 2, 3]])
        self.assertAlmostEqual(a.delta, -b.delta)
        self.assertAlmostEqual(a.p, b.p)

    def test_null(self):
        a = self.score(np.ones((6, 4)))
        self.assertEqual(a.delta, 0)
        self.assertEqual(a.p, 1)
        self.assertFalse(a.stable)

    def test_missing_and_zero(self):
        v = np.array([[1, 0.25], [1, np.nan], [1, 0.0]])
        np.testing.assert_allclose(mod.side(v, [0, 1]), [0.5, np.nan, 0])
        with self.assertRaises(ValueError):
            mod.side(v, [])

    def test_unknown(self):
        self.cat.loc[1, "proxy"] = "unknown"
        with self.assertRaises(ValueError):
            self.score(self.x)

    def test_receptor_only(self):
        a = self.score(self.x[:, [2, 3, 0, 1]])
        self.assertAlmostEqual(a.receptor_term, 0.3)
        self.assertAlmostEqual(a.ligand_term, 0)

    def test_architecture(self):
        r = (
            "P",
            "MABCDEFGHIJKLMNOP",
            [("Transmembrane", "helix", 2, 5), ("Domain", "binding", 10, 15)],
        )
        self.assertEqual(mod.architecture("MABCDEFGH", r, mod.FEATURES)[0], False)
        self.assertEqual(mod.architecture(r[1], r, mod.FEATURES)[0], True)
        self.assertIsNone(mod.architecture("MABC", None, mod.FEATURES)[0])

    def test_bh(self):
        np.testing.assert_allclose(
            mod.adjust([0.02, 0.001, 1, 0.04]), [0.04, 0.004, 1, 0.04 * 4 / 3]
        )


if __name__ == "__main__":
    unittest.main()
