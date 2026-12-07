"""Shared desktop launch/stop coordination for the two acquisition backends."""
from pathlib import Path

from src.flashida_controller import STATE_FILE, read_progress
from src.workflow.file_lock import file_lock


class AcquisitionSession:
    def __init__(self, instrument, simulation, analysis=None):
        self.backends = {"instrument": instrument, "simulation": simulation}
        self.analysis = analysis
        self.lock = Path(instrument.workflow_dir).parent / ".locks" / "flashida-acquisition.lock"

    def _ensure_idle(self):
        workflows = list(self.backends.values()) + ([self.analysis] if self.analysis is not None else [])
        if any(wf.get_workflow_status()["running"] for wf in workflows):
            raise ValueError("An acquisition or analysis is already running in this workspace.")

    def start(self, source):
        with file_lock(self.lock, blocking=False):
            self._ensure_idle()
            wf = self.backends[source]
            from src.flashida_tdp import freeze_settings
            sim_pm = getattr(self.backends["simulation"], "parameter_manager", None)
            freeze_settings(wf.workflow_dir, sim_pm.get_parameters_from_json() if sim_pm else None)
            # Archive the previous snapshot rather than displaying it as the new
            # experiment while the worker is starting. The worker writes a new one.
            old = Path(wf.workflow_dir) / STATE_FILE
            if old.exists():
                import uuid
                archive = old.parent / "experiment-history"
                archive.mkdir(exist_ok=True)
                old.replace(archive / (uuid.uuid4().hex + ".json"))
            wf.start_workflow()

    def start_analysis(self, source, experiment_id):
        from src.flashida_tdp import eligible_records, load_settings, REQUEST_FILE, write_json
        if self.analysis is None:
            raise ValueError("Analysis backend is unavailable")
        with file_lock(self.lock, blocking=False):
            self._ensure_idle()
            owner = self.backends[source]
            records = [r for r in eligible_records(owner.workflow_dir) if r["experiment_id"] == experiment_id]
            if len(records) != 1:
                raise ValueError("Selected completed experiment is unavailable")
            settings = load_settings(owner.workflow_dir.parent, self.backends["simulation"].parameter_manager.get_parameters_from_json())
            write_json(Path(self.analysis.workflow_dir) / REQUEST_FILE, {"record": records[0], "settings": settings})
            self.analysis.start_workflow()

    def stop_analysis(self):
        from src.flashida_tdp import request_cancel
        with file_lock(self.lock, blocking=False):
            if self.analysis is None or not self.analysis.get_workflow_status()["running"]:
                return False
            request_cancel(self.analysis.workflow_dir)
            return self.analysis.stop_workflow()

    def stop(self, source):
        with file_lock(self.lock, blocking=False):
            wf = self.backends[source]
            if not wf.get_workflow_status()["running"]:
                return False
            from src.flashida_tdp import request_cancel
            request_cancel(wf.workflow_dir)
            if source == "simulation":
                from src import flashida_simulation as replay
                params = wf.parameter_manager.get_parameters_from_json()
                record = read_progress(wf.workflow_dir, running=True)
                experiment_id = record.get("experiment_id")
                # A shared replay output directory may contain other workspaces.
                # Never stop children solely because a folder says "running".
                if experiment_id:
                    active = [p for p in replay.list_runs(wf.workflow_dir, params)
                              if replay.read_run(p).get("experiment_id") == experiment_id
                              and replay.read_run(p).get("state") in ("preparing", "running")]
                else:
                    active = []
                stopped = wf.stop_workflow()
                if stopped:
                    for folder in active:
                        replay.stop_children(folder)
                        metadata = replay.read_run(folder)
                        if metadata.get("state") in ("preparing", "running"):
                            metadata.update(state="cancelled", error="Stopped by user")
                            replay.write_json(folder / "simulation.json", metadata)
                return stopped
            return wf.stop_workflow()
