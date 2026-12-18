"""Regression and negative controls for native and isoform evidence gates."""

import unittest
import tempfile
from pathlib import Path
import numpy as np
import pandas as pd

if __package__ and __package__.startswith("altanalyze3"):
    from . import isoComm as cli, isoComm_evidence as ev
else:
    try:
        from isoComm import roster
        import isoComm as cli, isoComm_evidence as ev
    except ModuleNotFoundError:
        from altanalyze3.components.fastComm import (
            isoComm as cli,
            isoComm_evidence as ev,
        )


class IsoCommTests(unittest.TestCase):
    def test_identity(self):
        for obs, var in [
            (["a"], ["x", "y"]),
            (["b", "a"], ["x", "y"]),
            (["a", "b"], ["y", "x"]),
            (["a", "b"], ["x", "x"]),
        ]:
            with self.assertRaises(ValueError):
                cli.roster(obs, var, dict(obs=["a", "b"], var=["x", "y"]))

    def test_native(self):
        ref = pd.DataFrame(
            [["a", "s", "r", "A", "B", 0.5], ["b", "s", "r", "A", "B", 0.9]],
            columns=["split", *cli.KEY, cli.SCORE],
        )
        self.assertEqual(cli.compare_scores(ref, ref.iloc[::-1]), 0)
        for bad in [
            ref.iloc[:1],
            pd.concat([ref, ref]),
            ref.assign(split=["b", "a"]),
            ref.assign(lr_expression_score=[0.5, np.nan]),
            ref.assign(ligand="C"),
        ]:
            with self.assertRaises(ValueError):
                cli.compare_scores(ref, bad)

    def test_integrity(self):
        with tempfile.TemporaryDirectory() as d:
            out = Path(d)
            (out / "evidence").write_text("a")
            cli.save(out / "manifest.json", {"evidence": cli.sha(out / "evidence")})
            ev.validate_files(out, "manifest.json")
            (out / "evidence").write_text("b")
            with self.assertRaises(ValueError):
                ev.validate_files(out, "manifest.json")

    def test_anchor_does_not_rescue_domain(self):
        ref = (
            "P",
            "MABCDXEFGH",
            [("Transmembrane", "anchor", 2, 5), ("Domain", "binding", 7, 10)],
        )
        types = ["Transmembrane", "Domain"]
        self.assertTrue(ev.architecture("MABCDXXXXEFGH", ref, types)[0])
        a, b, c = ev.architecture("MABCDXX", ref, types)
        self.assertFalse(a)
        self.assertIn("anchor", b)
        self.assertIn("binding", c)
        self.assertFalse(ev.architecture("MEFGHABCD", ref, types)[0])
        self.assertIsNone(ev.architecture("", ref, types)[0])
        self.assertIsNone(ev.architecture("MABC", None, types)[0])
        self.assertIsNone(
            ev.architecture("MABC", ("P", "MABCDE", [("Domain", "x", 1, None)]), types)[
                0
            ]
        )
        self.assertFalse(ev.architecture("MABC", ("P", "MABCDE", []), types)[0])

    def test_missing_and_zero(self):
        z = pd.DataFrame(
            {
                "state": ["s", "s"],
                "gene": ["a", "b"],
                "rankable": [True, False],
                "n_state_aged": 3,
                "n_state_young": 3,
                "n_detected_aged": [3, 0],
                "n_detected_young": 3,
            }
        )
        a = ev.associate(
            pd.DataFrame(
                {"state": ["s", "s", "s", "t"], "component": ["a", "b", "c", "a"]}
            ),
            z,
        )
        self.assertEqual(a.rankable.tolist(), [True, False, False, False])
        self.assertEqual(a.coverage.nunique(), 4)

    def test_exact_null_and_separation(self):
        d = pd.DataFrame(
            [
                (g, "s", str(i), "young" if i < 3 else "aged", int(i >= 3 and g == "A"))
                for g in ["A", "B"]
                for i in range(6)
            ],
            columns=["gene", "state", "donor", "cohort", "retained_fraction"],
        )
        z = pd.DataFrame(
            dict(
                state=["s", "s"],
                gene=["A", "B"],
                rankable=True,
                rank_magnitude=[100, 0],
                n_detected_young=3,
                n_detected_aged=3,
                reads_young=5,
                reads_aged=5,
                lodo_direction=[True, False],
                retained_fraction_lodo_min=[1, 0],
                retained_fraction_lodo_max=[1, 0],
            )
        )
        ev.exact_tests(z, d)
        np.testing.assert_allclose(z.fraction_exact_p, [0.1, 1])
        np.testing.assert_allclose(z.fraction_global_BH, [0.2, 1])

    def test_no_control_boost(self):
        d = pd.DataFrame(
            {
                "component": ["PLSCR1", "LTB", "X", "Y"],
                "rankable": [True, True, True, False],
                "rank_magnitude": [1, 2, 3, 100],
                "native_magnitude": 1,
                "sender_state": "s",
                "receiver_state": "r",
                "role": "sender",
                "ligand": "L",
                "receptor": "R",
            }
        )
        self.assertEqual(ev.distinct_pairs(d).component.tolist(), ["X"])


if __name__ == "__main__":
    unittest.main()
