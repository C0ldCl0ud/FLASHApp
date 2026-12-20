import unittest
from pathlib import Path
from src.targeted_acquisition.sample_design import normalize_rows, instrument_runs

class PlannedSampleTests(unittest.TestCase):
    def test_legacy_and_table_equivalent(self):
        text = "AA_MS1,AA,acetate,1\nGA_MS1,GA,glucose,1"
        table = normalize_rows(text)
        self.assertEqual(instrument_runs(text, Path("/raw")), instrument_runs(table, Path("/raw")))
        runs, names = instrument_runs(table, Path("/raw"))
        self.assertEqual(names, ["AA_MS1", "GA_MS1"])
        self.assertEqual([r["biological_replicate"] for r in runs], [1,2])
        self.assertEqual([r["sample_id"] for r in runs], ["AA","GA"])

    def test_optional_sample_id_and_extension(self):
        runs, names = instrument_runs([dict(file="AA.raw", condition="A", replicate=1)], "/raw")
        self.assertEqual(names, ["AA"])
        self.assertEqual(runs[0]["sample_id"], "AA")

    def test_duplicate_assignment(self):
        with self.assertRaises(ValueError):
            instrument_runs([dict(file="AA",condition="A",replicate=1),
                             dict(file="AB",condition="A",replicate=1)], "/raw")
