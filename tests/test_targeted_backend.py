import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src" / "targeted_backend"))

class TargetedBackendTest(unittest.TestCase):
    def test_native_defaults(self):
        from tdp_ms1_workflow import effective_settings
        settings = effective_settings({})
        self.assertEqual(settings["consensus-executable"], "FLASHQuantConsensus")
        self.assertEqual(settings["rt-alignment"], "native")

    def test_no_contrasts(self):
        from tdp_ms1_workflow import validate_contrasts
        validate_contrasts([], [])

    def test_invalid_quality(self):
        from tdp_ms1_workflow import effective_settings
        with self.assertRaises(ValueError):
            effective_settings({"min-qscore": 2})
