"""Explicit per-acquisition MS1 design and contrast tests."""
from pathlib import Path
import os
from unittest.mock import patch
import json

import pytest

from src.targeted_acquisition import experiment as d
from src.targeted_acquisition import simulation as sim


def _file(tmp_path, name):
    f = tmp_path / name
    f.write_text("placeholder MS1 source")
    return str(f)


def _row(path, sample, condition, replicate, cv="-40"):
    return dict(file_path=path, sample_id=sample, condition=condition,
                biological_replicate=replicate, faims_cv=cv)


def test_precollected_files_get_explicit_design_rows_and_are_not_inferred(tmp_path):
    aa = _file(tmp_path, "20260315_MS1_AA.raw")
    ga = _file(tmp_path, "20260315_MS1_GA.raw")
    rows = d.add_sources([], [aa, ga, aa])
    assert len(rows) == 2
    assert rows[0]["sample_id"] == ""
    with pytest.raises(ValueError, match="sample ID"):
        d.validated_plan({"runs": rows, "contrasts": []})
    annotated = d.apply_ecoli_preset(rows)
    assert [(r["sample_id"], r["condition"], r["biological_replicate"])
            for r in annotated] == [("AA", "acetate", "1"), ("GA", "glucose", "5")]
    assert len(d.validated_plan({"runs": annotated, "contrasts": []})["runs"]) == 2


def test_plan_persists_file_assignments_and_contrasts(tmp_path):
    rows = [_row(_file(tmp_path, "AA.raw"), "culture_1", "control", "1")]
    plan = {"runs": rows, "contrasts": []}
    d.save_plan(tmp_path / "workspace", plan)
    assert d.load_plan(tmp_path / "workspace") == plan
    plan["runs"][0]["condition"] = "treated"
    d.save_plan(tmp_path / "workspace", plan)
    assert d.load_plan(tmp_path / "workspace")["runs"][0]["condition"] == "treated"


def test_arbitrary_condition_labels_and_multiple_files_per_sample(tmp_path):
    plan = {"runs": [
        _row(_file(tmp_path, "run_AA.raw"), "AA", "acetate", "1"),
        _row(_file(tmp_path, "technical_MS1_AA.mzML"), "AA", "acetate", "1"),
        _row(_file(tmp_path, "run_GA.raw"), "GA", "glucose", "5"),
        _row(_file(tmp_path, "run_GB.raw"), "GB", "glucose", "6"),
    ], "contrasts": [{"contrast_id": "glucose_vs_acetate",
                      "condition_a": "glucose", "condition_b": "acetate"}]}
    with pytest.raises(ValueError, match="at least two biological"):
        d.validated_plan(plan)
    plan["contrasts"] = []
    assert len(d.validated_plan(plan)["runs"]) == 4


def test_contrast_requires_two_replicates_and_known_condition(tmp_path):
    rows = [_row(_file(tmp_path, name + ".raw"), name, condition, number)
            for name, condition, number in [
                ("AA", "acetate", "1"), ("AB", "acetate", "2"),
                ("GA", "glucose", "5"), ("GB", "glucose", "6")]]
    contrast = {"contrast_id": "glucose_vs_acetate",
                "condition_a": "glucose", "condition_b": "acetate"}
    plan = {"runs": rows, "contrasts": [contrast]}
    assert len(d.validated_plan(plan)["contrasts"]) == 1
    plan["contrasts"] = [dict(contrast, condition_a="missing")]
    with pytest.raises(ValueError, match="represented"):
        d.validated_plan(plan)
    plan["contrasts"] = [dict(contrast, contrast_id="bad identifier")]
    with pytest.raises(ValueError, match="unique ID"):
        d.validated_plan(plan)
    plan["contrasts"] = [contrast]
    plan["runs"][1]["biological_replicate"] = "1"
    with pytest.raises(ValueError, match="belongs to both"):
        d.validated_plan(plan)


def test_instrument_design_accepts_future_raw_files_and_preserves_annotations(tmp_path):
    queue = [{"name": "AA", "method_file": "baseline.json"},
             {"name": "GA", "method_file": "other.json"}]
    plan = d.instrument_plan({"runs": [], "contrasts": []}, queue, str(tmp_path))
    assert [Path(row["file_path"]).name for row in plan["runs"]] == ["AA.raw", "GA.raw"]
    assert all(not Path(row["file_path"]).exists() for row in plan["runs"])
    assert all(not row["sample_id"] for row in plan["runs"])
    plan["runs"] = d.apply_ecoli_preset(plan["runs"])
    assert len(d.validated_plan(plan, check_files=False)["runs"]) == 2
    with pytest.raises(ValueError, match="does not exist"):
        d.validated_plan(plan)
    d.save_plan(tmp_path, plan, filename=d.INSTRUMENT_PLAN_FILE)
    assert d.load_plan(tmp_path, filename=d.INSTRUMENT_PLAN_FILE) == plan
    assert d.load_plan(tmp_path) == {"runs": [], "contrasts": []}
    d.save_plan(tmp_path, {"runs": [], "contrasts": []})
    assert d.load_plan(tmp_path, filename=d.INSTRUMENT_PLAN_FILE) == plan

    changed_queue = [{"name": "ga", "method_file": "new.json"},
                     {"name": "AB", "method_file": "baseline.json"}]
    changed = d.instrument_plan(plan, changed_queue, str(tmp_path / "next"))
    assert [Path(row["file_path"]).name for row in changed["runs"]] == ["ga.raw", "AB.raw"]
    assert changed["runs"][0]["sample_id"] == "GA"
    assert changed["runs"][0]["condition"] == "glucose"
    assert changed["runs"][1]["sample_id"] == ""
    assert Path(changed["runs"][0]["file_path"]).parent == tmp_path / "next"
    assert plan["runs"][0]["sample_id"] == "AA"


@pytest.mark.parametrize("names", [["AA", "aa"], ["../AA"], [""], ["AA.raw"]])
def test_instrument_design_rejects_invalid_queue(tmp_path, names):
    queue = [{"name": name, "method_file": "baseline.json"} for name in names]
    with pytest.raises(ValueError):
        d.instrument_plan({"runs": [], "contrasts": []}, queue, str(tmp_path))


def test_instrument_design_preserves_explicit_contrasts(tmp_path):
    queue = [{"name": name, "method_file": "baseline.json"}
             for name in ("AA", "AB", "GA", "GB")]
    plan = d.instrument_plan({"runs": [], "contrasts": []}, queue, str(tmp_path))
    plan["runs"] = d.apply_ecoli_preset(plan["runs"])
    plan["contrasts"] = [{"contrast_id": "glucose_vs_acetate",
                         "condition_a": "glucose", "condition_b": "acetate"}]
    reordered = d.instrument_plan(plan, list(reversed(queue)), str(tmp_path))
    assert d.validated_plan(reordered, check_files=False)["contrasts"] == plan["contrasts"]
    reduced = d.instrument_plan(plan, queue[:2], str(tmp_path))
    with pytest.raises(ValueError, match="represented"):
        d.validated_plan(reduced, check_files=False)
