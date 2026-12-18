"""Exercise the per-receiver path, including a raw-only hit and a missing test."""
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile
from xml.etree import ElementTree as ET

import pandas as pd

from altanalyze3.components.fastComm.differential_report import write_store


class ReportTest(unittest.TestCase):
    def test_native_export(self):
        frame = pd.DataFrame({
            "gene": ["=S|L->A+B", "S|N->C", "S|Q->D", "S|M->R"],
            "pval": [0.01, 0.03, 0.05, None], "fdr": [0.04, 1., 0.2, None],
            "log2fc": [0., -2., 1., 0.],
        }).set_index("gene")
        store = {"per_population_deg": {"R1": frame, "R2": frame},
                 "detailed_deg": pd.DataFrame()}
        with TemporaryDirectory() as temp:
            path = Path(temp) / "predictions.xlsx"
            for raw, alpha, count in [(True, .05, 4), (False, .05, 2), (False, .04, 0)]:
                summary = write_store(path, store, use_rawp=raw, alpha=alpha)
                self.assertEqual(summary.iloc[0]["Passing"], count)
                with ZipFile(path) as z:
                    sheet = ET.fromstring(z.read("xl/worksheets/sheet2.xml"))
                    self.assertEqual(len(sheet.findall(".//{*}row")), count + 1)
                    self.assertFalse(sheet.findall(".//{*}f"))
                    if count:
                        self.assertIn("A+B", list(sheet.itertext()))
                        self.assertIn("R2", list(sheet.itertext()))
            with self.assertRaises(ValueError):
                write_store(path, store, use_rawp=True, alpha=1.1)


if __name__ == "__main__":
    unittest.main()
