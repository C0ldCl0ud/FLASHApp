"""Run a reviewed MS2 queue as a linked FLASHApp template run."""
from pathlib import Path
from . import ms2
from .instrument import InstrumentAcquisition
from .simulation import write_json
from src.workflow.RunManager import RunManager


def reviewed_request(workflow_dir, request):
    runs = RunManager(workflow_dir)
    parent = request["parent_run_id"]
    if (runs.get(parent) or {}).get("status") != "finished":
        raise ValueError("Select a finished parent MS1 run")
    root = runs.results_dir(parent).resolve()
    folder = Path(request["folder"]).resolve()
    if folder.parent.name != "targeted_ms2" or folder.parent.parent.parent != root:
        raise ValueError("MS2 queue is not in the selected parent run")
    if not (folder.parent.parent / "complete").is_file():
        raise ValueError("Parent MS1 experiment is incomplete")
    manifest = ms2.verify_launch(request)
    from .controller import STATE_FILE
    record = ms2.read_json(folder.parent.parent / STATE_FILE)
    if manifest["experiment_id"] != record["experiment_id"] or manifest["source"] != record["source"]:
        raise ValueError("MS2 queue does not belong to this experiment")
    if manifest["source"] != "instrument":
        raise ValueError("Simulation queues are export-only")
    return manifest


def execute_phase2(workflow, request):
    reviewed_request(workflow.workflow_dir, request)
    watcher = InstrumentAcquisition()
    watcher.workflow_dir = Path(workflow.results_dir).resolve()
    watcher.logger, watcher.executor = workflow.logger, workflow.executor
    folder = Path(request["folder"])
    try:
        return ms2.execute_targeted(watcher, request)
    finally:
        report = folder / "acquisition-result.json"
        if report.is_file():
            write_json(watcher.workflow_dir / "ms2-result.json", ms2.read_json(report))
