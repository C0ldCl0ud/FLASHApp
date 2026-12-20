import unittest
from pathlib import Path
from src.targeted_acquisition.sample_design import normalize_rows, instrument_runs, simulation_runs, align_recorded_rows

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

    def test_same_design_for_both_modes(self):
        rows = [dict(file="AA.raw", condition="A", replicate=1, sample_id="AA"),
                dict(file="GA.raw", condition="G", replicate=1, sample_id="GA")]
        paths = [Path("/raw/AA.raw"), Path("/raw/GA.raw")]
        self.assertEqual(simulation_runs(rows, paths), instrument_runs(rows, "/raw")[0])

    def test_recorded_selection_preserves_assignments(self):
        saved = [dict(file="AA.raw", condition="A", replicate=2, sample_id="custom")]
        rows = align_recorded_rows(saved, ["/raw/BB.raw", "/raw/AA.raw"])
        self.assertEqual(rows[1], saved[0])
        self.assertEqual(rows[0]["condition"], "")
        self.assertEqual(rows[0]["file"], "BB.raw")

    def test_stale_selection_rejected(self):
        with self.assertRaisesRegex(ValueError, "selection changed"):
            simulation_runs([dict(file="AA.raw", condition="A", replicate=1)], ["/raw/BB.raw"])

    def test_simulation_duplicate_assignment_rejected(self):
        rows = [dict(file="AA.raw", condition="A", replicate=1),
                dict(file="AB.raw", condition="A", replicate=1)]
        with self.assertRaisesRegex(ValueError, "Technical replicates"):
            simulation_runs(rows, ["/raw/AA.raw", "/raw/AB.raw"])
