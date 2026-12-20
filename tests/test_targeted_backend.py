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

    def test_stage_forwards_native_settings_and_records_completion(self):
        import importlib.util
        import json
        import tempfile
        from unittest.mock import patch
        script = Path(__file__).resolve().parents[1] / "src/python-tools/targeted_stage.py"
        spec = importlib.util.spec_from_file_location("targeted_stage", script)
        stage = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(stage)
        from tdp_ms1_workflow import effective_settings, fingerprint
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "AA.mzML"
            source.write_text("test")
            plan = {"runs": [{"file_path": str(source), "sample_id": "AA", "condition": "A", "biological_replicate": 1}], "contrasts": []}
            settings = {"mbr-fdr": -1, "min-run-fraction": .5, "consensus-threads": 2}
            job = root / "job.json"
            job.write_text(json.dumps({"experiment_id": "test", "plan": plan, "settings": settings, "cache_dir": str(root/"cache")}))
            (root/"input-fingerprints.json").write_text(json.dumps({str(source): fingerprint(source)}))
            manifest = {"state": "running", "settings": effective_settings(settings), "plan": plan,
                        "stages": [{"stage": name, "state": "complete"} for name in ("prepare", "deconvolve")]}
            (root/"analysis-manifest.json").write_text(json.dumps(manifest))
            with patch("tdp_feature_alignment.workflow.align_experiment", return_value={"cv_groups": {}}) as align:
                stage.main({"job": str(job), "out": str(root), "stage": "consensus"})
            self.assertEqual(align.call_args.kwargs["mbr_fdr"], -1)
            self.assertEqual(align.call_args.kwargs["min_run_fraction"], .5)
            self.assertEqual(align.call_args.kwargs["threads"], 2)
            result = json.loads((root/"analysis-manifest.json").read_text())
            self.assertEqual(result["stages"][-1]["state"], "complete")
            with patch("tdp_inclusion_list.selection.generate", return_value={"total_targets": 1}):
                stage.main({"job": str(job), "out": str(root), "stage": "inclusion"})
            result = json.loads((root/"analysis-manifest.json").read_text())
            self.assertEqual(result["state"], "complete")
            self.assertEqual(result["inclusion_summary"]["total_targets"], 1)
