"""Shared FLASHIda -> thesis MS1 analysis adapter.

Scientific processing runs in the configured WSL thesis environment, not the
Streamlit process. Every attempt has its own output directory and snapshot.
"""
from __future__ import annotations

from copy import deepcopy
import json
import os
from pathlib import Path
import shlex
import time
from uuid import uuid4

from src.flashida_controller import ready_for_analysis, STATE_FILE, acquisition_id
from src.flashida_simulation import is_wsl, to_wsl_path, wsl_python, write_json

SETTINGS_FILE = "tdp-analysis-settings.json"
SNAPSHOT_FILE = "tdp-settings-snapshot.json"
REQUEST_FILE = "analysis-request.json"
DEFAULT_SETTINGS = {
    "execution-mode": "acquisition-and-analysis",
    "wsl-project": "/mnt/c/Users/langm/PycharmProjects/TDP_master_thesis" if is_wsl() else "",
    "wsl-environment": "openms-experiments",
    "faims-mode": "auto", "min-mass-da": 0.0, "min-charge": 0,
    "flashdeconv-threads": 1,
    "rt-filter-enabled": False, "rt-min-minutes": 5.0, "rt-max-minutes": 30.0,
    "rt-alignment": "pose", "coverage-mode": "partial",
    "q-threshold": 0.05, "abs-log2fc-threshold": 0.58,
    "min-qscore": 0.8, "top-fraction": 0.5, "rt-margin-seconds": 30.0,
    "priority-quality": 2, "priority-diff-abundance": 2, "priority-conditional": 2,
    "fileconverter-executable": "FileConverter", "filefilter-executable": "FileFilter",
    "ionmobilitybinning-executable": "IonMobilityBinning",
    "peakpicker-executable": "PeakPickerHiRes", "flashdeconv-executable": "FLASHDeconv",
    "consensus-executable": "ConsensusFeatureGroupDetector",
}


def read_json(path):
    try:
        value = json.loads(Path(path).read_text(encoding="utf-8"))
        return value if isinstance(value, dict) else {}
    except (OSError, ValueError):
        return {}


def load_settings(workspace, simulation_params=None):
    defaults = dict(DEFAULT_SETTINGS)
    for k in ("wsl-project", "wsl-environment"):
        if (simulation_params or {}).get(k):
            defaults[k] = simulation_params[k]
    return dict(defaults, **read_json(Path(workspace) / SETTINGS_FILE))


def save_settings(workspace, settings):
    root = Path(workspace)
    root.mkdir(parents=True, exist_ok=True)
    write_json(root / SETTINGS_FILE, settings)


def freeze_settings(workflow_dir, simulation_params=None):
    root = Path(workflow_dir)
    root.mkdir(parents=True, exist_ok=True)
    settings = load_settings(root.parent, simulation_params)
    write_json(root / SNAPSHOT_FILE, settings)
    return settings


def worker_settings(workflow_dir):
    return read_json(Path(workflow_dir) / SNAPSHOT_FILE)


def linux_path(path):
    value = str(path)
    if value.startswith("/"):
        return value
    return to_wsl_path(value)


def command_for_analysis(settings, job_path, output):
    project = linux_path(settings["wsl-project"])
    if is_wsl() and not (Path(project) / "tdp_ms1_workflow.py").is_file():
        raise ValueError(f"Update the thesis checkout to feature/flexible_ms1_workflow: {project}")
    script = wsl_python(project, str(settings["wsl-environment"]))
    # These are host-local paths constructed by FLASHApp, unlike the user-
    # configured thesis path which must already be absolute. Resolve them
    # before the shell changes directory to the thesis repository.
    script += " -m tdp_ms1_workflow --job " + shlex.quote(linux_path(Path(job_path).resolve()))
    script += " --out " + shlex.quote(linux_path(Path(output).resolve()))
    return ["bash", "-lc", script] if is_wsl() else ["wsl.exe", "--exec", "/bin/bash", "-lc", script]


def eligible_records(root):
    root = Path(root)
    records = [read_json(root / STATE_FILE)]
    records.extend(read_json(p) for p in (root / "experiment-history").glob("*.json"))
    return [r for r in records if ready_for_analysis(r)]


def analysis_dirs(root, experiment_id):
    # The worker publishes an absolute active-analysis pointer. Return the
    # same canonical paths even when the Streamlit workspace is relative.
    root = Path(root).resolve() / "analysis" / experiment_id
    return sorted((p.resolve() for p in root.iterdir() if p.is_dir()),
                  key=lambda p: p.stat().st_mtime_ns, reverse=True) if root.is_dir() else []


def analysis_status(folder, *, running=False):
    data = read_json(Path(folder) / "analysis-manifest.json")
    launch = read_json(Path(folder) / "launch.json")
    if not data:
        data = launch
    if not running and launch.get("state") == "failed":
        data.update(state="failed", error=data.get("error") or launch.get("error"))
    if launch.get("state") == "starting" and data.get("state") == "complete":
        data["state"] = "running" if running else "interrupted"
    if not running and data.get("state") != "complete":
        if (Path(folder) / "cancel-requested").exists():
            data["state"] = "cancelled"
        elif launch.get("state") == "failed":
            data.update(state="failed", error=data.get("error") or launch.get("error"))
        elif data.get("state") in ("starting", "running"):
            data["state"] = "interrupted"
    return data


def request_cancel(root):
    # Only a job belonging to this workflow may be cancelled.
    pointer = read_json(Path(root) / "active-analysis.json")
    if not pointer:
        return
    folder = Path(pointer["folder"])
    data = read_json(folder / "analysis-manifest.json")
    if data.get("state") not in ("complete", "failed", "cancelled"):
        (folder / "cancel-requested").touch()


def run_analysis(workflow, record, settings, *, owner_root=None):
    if not ready_for_analysis(record):
        raise ValueError("A successful, full managed MS1 acquisition is required")
    root = Path(owner_root or workflow.workflow_dir).resolve()
    folder = root / "analysis" / record["experiment_id"] / (time.strftime("%Y%m%d-%H%M%S") + "-" + uuid4().hex[:8])
    folder.mkdir(parents=True)
    launch = {"state": "starting", "experiment_id": record["experiment_id"], "settings": settings}
    write_json(folder / "launch.json", launch)
    pointer = Path(workflow.workflow_dir).resolve() / "active-analysis.json"
    write_json(pointer, {"folder": str(folder), "experiment_id": record["experiment_id"]})
    try:
        plan = deepcopy(record["plan"])
        for row in plan["runs"]:
            key = acquisition_id(row["file_path"])
            actual = record["runs"][key].get("raw_path") or row["file_path"]
            expected = record["runs"][key].get("source_fingerprint")
            if expected and source_fingerprint(actual) != expected:
                raise ValueError(f"Acquired source has changed since MS1 completion: {actual}")
            row["file_path"] = linux_path(actual)
        project = linux_path(settings["wsl-project"])
        scientific = {k: v for k, v in settings.items() if k not in ("execution-mode", "wsl-project", "wsl-environment")}
        job = {"experiment_id": record["experiment_id"], "source": record["source"],
               "plan": plan, "settings": scientific, "cache_dir": project.rstrip("/") + "/.cache/data"}
        write_json(folder / "analysis-job.json", job)
        command = command_for_analysis(settings, folder / "analysis-job.json", folder)
        workflow.logger.log(f"TDP analysis: {folder}")
        ok = workflow.executor.run_command(command)
        manifest = read_json(folder / "analysis-manifest.json")
        if not ok or manifest.get("state") != "complete" or not (folder / "inclusion_list" / "inclusion_list.tsv").is_file():
            raise RuntimeError("TDP analysis failed or did not publish its expected result. See the analysis manifest and logs.")
        launch["state"] = "complete"
        write_json(folder / "launch.json", launch)
        # M2 is an evaluation artifact, not a prerequisite for successful M1.
        try:
            from src.flashida_comparison_experiment import compare_experiment
            comparison, summary = compare_experiment(record, folder)
            workflow.logger.log(f"IDA target comparison {summary['state']}: {comparison}")
        except (OSError, ValueError, KeyError, TypeError) as exc:
            workflow.logger.log(f"WARNING: IDA target comparison unavailable: {exc}")
        return True
    except Exception as exc:
        launch.update(state="failed", error=str(exc))
        write_json(folder / "launch.json", launch)
        workflow.logger.log(f"ERROR: {exc}")
        return False
    finally:
        pointer.unlink(missing_ok=True)


def source_fingerprint(path):
    stat = Path(path).stat()
    return {"size": stat.st_size, "mtime_ns": stat.st_mtime_ns}


def maybe_analyze(workflow, acquired, settings):
    if not acquired:
        return False
    record = read_json(Path(workflow.workflow_dir) / STATE_FILE)
    if ready_for_analysis(record):
        # Save immutable acquisition identity separately from analysis settings.
        if record["source"] == "instrument":
            paths = [record["runs"][acquisition_id(row["file_path"])].get("raw_path") or row["file_path"]
                     for row in record["plan"]["runs"]]
            workflow.logger.log("Waiting for planned RAW files to stop changing before fingerprinting.")
            previous = [source_fingerprint(p) for p in paths]
            quiet = 0
            deadline = time.monotonic() + 120
            while quiet < 3 and time.monotonic() < deadline:
                time.sleep(2)
                current = [source_fingerprint(p) for p in paths]
                quiet = quiet + 1 if current == previous else 0
                previous = current
            if quiet < 3:
                workflow.logger.log("ERROR: RAW files did not settle. Retry analysis after the instrument closes them.")
                return False
        for row in record["plan"]["runs"]:
            run = record["runs"][acquisition_id(row["file_path"])]
            run["source_fingerprint"] = source_fingerprint(run.get("raw_path") or row["file_path"])
        write_json(Path(workflow.workflow_dir) / STATE_FILE, record)
        if settings.get("execution-mode") == "acquisition-and-analysis":
            return run_analysis(workflow, record, settings)
    return True


def execute_request(workflow):
    request = read_json(Path(workflow.workflow_dir) / REQUEST_FILE)
    if not request:
        raise ValueError("No saved analysis request")
    source = request["record"]["source"]
    root = Path(workflow.workflow_dir).parent / ("flashida" if source == "instrument" else "flashida-ms1-simulation")
    return run_analysis(workflow, request["record"], request["settings"], owner_root=root)
