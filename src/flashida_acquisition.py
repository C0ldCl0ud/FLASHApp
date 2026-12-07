"""Shared desktop launch/stop coordination for the two acquisition backends."""
from pathlib import Path

from src.flashida_controller import STATE_FILE, read_progress
from src.workflow.file_lock import file_lock


class AcquisitionSession:
    def __init__(self, instrument, simulation):
        self.backends = {"instrument": instrument, "simulation": simulation}
        self.lock = Path(instrument.workflow_dir).parent / ".locks" / "flashida-acquisition.lock"

    def start(self, source):
        with file_lock(self.lock, blocking=False):
            if any(wf.get_workflow_status()["running"] for wf in self.backends.values()):
                raise ValueError("An acquisition is already running in this workspace.")
            wf = self.backends[source]
            # Archive the previous snapshot rather than displaying it as the new
            # experiment while the worker is starting. The worker writes a new one.
            old = Path(wf.workflow_dir) / STATE_FILE
            if old.exists():
                import uuid
                archive = old.parent / "experiment-history"
                archive.mkdir(exist_ok=True)
                old.replace(archive / (uuid.uuid4().hex + ".json"))
            wf.start_workflow()

    def stop(self, source):
        with file_lock(self.lock, blocking=False):
            wf = self.backends[source]
            if not wf.get_workflow_status()["running"]:
                return False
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
