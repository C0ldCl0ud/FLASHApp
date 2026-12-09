"""Controller contracts independent of Streamlit and real hardware."""
import json
from pathlib import Path

import pytest

from src.flashida_controller import (
    ExperimentController, STATE_FILE, analysis_stages, read_progress, ready_for_analysis,
)
from src.flashida_acquisition import AcquisitionSession


def plan(contrasts=False):
    return {"runs": [{"file_path": "/data/AA.raw", "sample_id": "AA"},
                     {"file_path": "/data/GA.raw", "sample_id": "GA"}],
            "contrasts": [{"contrast_id": "G_vs_A"}] if contrasts else []}


def successful_backend(progress):
    for row in progress.record["plan"]["runs"]:
        path = row["file_path"]
        progress.update_run(path, "running")
        progress.update_run(path, "complete", directory="output")
    return True


@pytest.mark.parametrize("source", ["simulation", "instrument"])
def test_same_lifecycle_and_analysis_handoff(tmp_path, source):
    original = plan(True)
    controller = ExperimentController(tmp_path, source, original)
    original["runs"].clear()
    assert controller.execute(successful_backend)
    record = read_progress(tmp_path, running=False)
    assert record["state"] == "ms1_complete"
    assert record["source"] == source
    assert len(record["plan"]["runs"]) == 2
    assert record["analysis_stages"] == [
        "deconvolution", "alignment", "quantification", "differential_abundance", "inclusion_list"]
    assert ready_for_analysis(record)
    assert not ready_for_analysis(record, running=True)


def test_no_contrasts_and_single_acquisition():
    value = plan()
    assert "differential_abundance" not in analysis_stages(value)
    value["runs"].pop()
    assert analysis_stages(value) == ["deconvolution", "inclusion_list"]


@pytest.mark.parametrize("managed,full_replay", [(False, True), (True, False)])
def test_legacy_and_limited_runs_cannot_trigger_analysis(tmp_path, managed, full_replay):
    c = ExperimentController(tmp_path, "simulation", plan(), managed=managed, full_replay=full_replay)
    assert c.execute(successful_backend)
    assert not ready_for_analysis(read_progress(tmp_path, running=False))


def test_partial_success_does_not_finish(tmp_path):
    c = ExperimentController(tmp_path, "instrument", plan())
    c.update_run("AA.raw", "running")
    c.update_run("AA.raw", "complete")
    assert not c.finish(True)
    record = read_progress(tmp_path, running=False)
    assert record["state"] == "failed"
    assert record["runs"]["ga"]["state"] == "waiting"
    assert not ready_for_analysis(record)


def test_skipped_or_failed_run_is_not_complete(tmp_path):
    c = ExperimentController(tmp_path, "instrument", plan())
    c.update_run("AA.raw", "skipped")
    c.update_run("GA.raw", "running")
    c.update_run("GA.raw", "failed")
    assert c.all_terminal
    assert not c.finish(True)
    with pytest.raises(ValueError):
        c.update_run("GA.raw", "complete")


def test_exception_is_persisted(tmp_path):
    c = ExperimentController(tmp_path, "simulation", plan())
    def fail(progress):
        progress.update_run("AA.raw", "running")
        raise RuntimeError("consumer error")
    with pytest.raises(RuntimeError, match="consumer error"):
        c.execute(fail)
    record = read_progress(tmp_path, running=False)
    assert record["state"] == "failed"
    assert record["runs"]["aa"]["state"] == "failed"
    assert record["error"] == "consumer error"


@pytest.mark.parametrize("cancelled,expected", [(True, "cancelled"), (False, "interrupted")])
def test_dead_worker_not_mistaken_for_success(tmp_path, cancelled, expected):
    c = ExperimentController(tmp_path, "simulation", plan())
    c.update_run("AA.raw", "running")
    record = read_progress(tmp_path, running=False, cancelled=cancelled)
    assert record["state"] == expected
    assert record["runs"]["aa"]["state"] == expected
    assert not ready_for_analysis(record)
    assert json.loads((tmp_path / STATE_FILE).read_text())["state"] == "acquiring_ms1"


def test_duplicate_ids_rejected(tmp_path):
    value = plan()
    value["runs"][1]["file_path"] = "/other/aa.mzML"
    with pytest.raises(ValueError, match="unique"):
        ExperimentController(tmp_path, "simulation", value)


class Backend:
    def __init__(self, path):
        self.workflow_dir = path
        self.running = False
        path.mkdir()
    def get_workflow_status(self):
        return {"running": self.running}
    def start_workflow(self):
        self.running = True
    def stop_workflow(self):
        self.running = False
        return True


def test_session_serializes_two_backends_and_archives_state(tmp_path):
    instrument, simulation = Backend(tmp_path / "ida"), Backend(tmp_path / "sim")
    session = AcquisitionSession(instrument, simulation)
    session.start("instrument")
    with pytest.raises(ValueError, match="already running"):
        session.start("simulation")
    assert session.stop("instrument")
    (instrument.workflow_dir / STATE_FILE).write_text("{}")
    session.start("instrument")
    assert not (instrument.workflow_dir / STATE_FILE).exists()
    assert len(list((instrument.workflow_dir / "experiment-history").glob("*.json"))) == 1
