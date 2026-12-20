"""Shared, Streamlit-free lifecycle for FLASHIda acquisition experiments.

The worker owns the state file. The UI reads it, never advances acquisition
state. Successful acquisition is not equivalent to completed TDP analysis.
"""
from __future__ import annotations

from copy import deepcopy
from datetime import datetime, timezone
import json
from pathlib import Path
from uuid import uuid4

from src.targeted_acquisition.simulation import write_json

STATE_FILE = "experiment-state.json"
TERMINAL_RUNS = {"complete", "failed", "skipped", "cancelled", "interrupted"}
TERMINAL_EXPERIMENTS = {"ms1_complete", "failed", "cancelled", "interrupted", "ida_complete"}


def _now():
    return datetime.now(timezone.utc).isoformat()


def acquisition_id(path):
    return Path(path).stem.casefold()


def analysis_stages(plan):
    """Intent only; execution belongs to M1. No contrasts means no DA."""
    stages = ["deconvolution"]
    if len(plan["runs"]) > 1:
        stages.extend(["alignment", "quantification"])
    if plan["contrasts"]:
        stages.append("differential_abundance")
    stages.append("inclusion_list")
    return stages


class ExperimentController:
    def __init__(self, root, source, plan, *, managed=True, full_replay=True):
        if source not in ("simulation", "instrument"):
            raise ValueError("Unknown acquisition source.")
        self.root = Path(root)
        self.root.mkdir(parents=True, exist_ok=True)
        snapshot = deepcopy(plan)
        ids = [acquisition_id(row["file_path"]) for row in snapshot["runs"]]
        if not ids or len(ids) != len(set(ids)) or not all(ids):
            raise ValueError("An experiment requires unique acquisition IDs.")
        self.record = {
            "schema_version": 1, "experiment_id": uuid4().hex,
            "source": source, "managed": managed, "full_replay": full_replay,
            "state": "acquiring_ms1" if managed else "acquiring_ida",
            "started": _now(), "updated": _now(), "plan": snapshot,
            "analysis_stages": analysis_stages(snapshot) if managed else [],
            "runs": {key: {"state": "waiting", "file_path": row["file_path"]}
                     for key, row in zip(ids, snapshot["runs"])},
        }
        self._save()

    def _save(self):
        self.record["updated"] = _now()
        write_json(self.root / STATE_FILE, self.record)

    def update_run(self, path, state, **details):
        if self.record["state"] in TERMINAL_EXPERIMENTS:
            raise ValueError("Experiment already ended.")
        run = self.record["runs"][acquisition_id(path)]
        allowed = {"waiting": {"running", "skipped", "failed"},
                   "running": {"complete", "failed"}}
        if state not in allowed.get(run["state"], set()):
            raise ValueError(f"Invalid acquisition transition {run['state']} -> {state}")
        if state == "running":
            run["started"] = _now()
        if state in TERMINAL_RUNS:
            run["ended"] = _now()
        run.update(details, state=state)
        self._save()

    @property
    def all_terminal(self):
        return all(run["state"] in TERMINAL_RUNS for run in self.record["runs"].values())

    def finish(self, success, *, error=""):
        if self.record["state"] in TERMINAL_EXPERIMENTS:
            return self.record["state"] in {"ms1_complete", "ida_complete"}
        complete = all(run["state"] == "complete" for run in self.record["runs"].values())
        success = bool(success and complete)
        self.record["state"] = ("ms1_complete" if self.record["managed"] else "ida_complete") if success else "failed"
        if not success:
            self.record["error"] = error or "Not every planned acquisition completed successfully."
            for run in self.record["runs"].values():
                if run["state"] == "running":
                    run.update(state="failed", ended=_now())
        self.record["ended"] = _now()
        self._save()
        return success

    def execute(self, acquire):
        """One lifecycle for both existing backend implementations."""
        try:
            return self.finish(acquire(self))
        except BaseException as exc:
            self.finish(False, error=str(exc) or type(exc).__name__)
            raise


def read_progress(root, *, running, cancelled=False):
    """Read the latest snapshot; reconcile a killed worker without rewriting it.

    A cancelled or interrupted worker cannot publish its own final state.
    Never promote an incomplete experiment based solely on process exit.
    """
    try:
        record = json.loads((Path(root) / STATE_FILE).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    if not isinstance(record, dict) or not isinstance(record.get("runs"), dict):
        return {}
    if not running and record.get("state") not in TERMINAL_EXPERIMENTS:
        state = "cancelled" if cancelled else "interrupted"
        record["state"] = state
        for run in record["runs"].values():
            if run["state"] == "running":
                run["state"] = state
    return record


def ready_for_analysis(record, *, running=False):
    """Strict handoff predicate, not a claim that mzML conversion is complete."""
    runs = record.get("runs", {})
    return (not running and record.get("state") == "ms1_complete"
            and record.get("managed") is True and record.get("full_replay") is True
            and bool(runs) and all(run["state"] == "complete" for run in runs.values()))
