"""Explicit per-acquisition MS1 design and contrast tests."""
from pathlib import Path

import pytest

from src.targeted_acquisition import experiment as d


def _file(tmp_path, name):
    f = tmp_path / name
    f.write_text("placeholder MS1 source")
    return str(f)


def _row(path, sample, condition, replicate, cv="-40"):
    return dict(file_path=path, sample_id=sample, condition=condition,
                biological_replicate=replicate, faims_cv=cv)


def test_precollected_files_require_explicit_design(tmp_path):
    path = _file(tmp_path, "MS1_AA.raw")
    row = _row(path, "", "", "")
    with pytest.raises(ValueError, match="sample ID"):
        d.validated_plan({"runs": [row], "contrasts": []})
    row.update(sample_id="sample", condition="control", biological_replicate="1")
    assert d.validated_plan({"runs": [row], "contrasts": []})["runs"][0]["condition"] == "control"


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


def test_future_instrument_file_requires_no_existing_raw(tmp_path):
    row = _row(str(tmp_path/"future.raw"), "sample", "control", "1")
    plan = {"runs": [row], "contrasts": []}
    assert d.validated_plan(plan, check_files=False)["runs"] == [row]
    with pytest.raises(ValueError, match="does not exist"):
        d.validated_plan(plan)
