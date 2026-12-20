"""Acquisition-specific stop using the template's verified process markers."""
from src.workflow.process_state import pid_markers, prune_exited_marker, stop_owned_process_tree
import signal


def stop_acquisition_workflow(workflow):
    pid_dir = workflow.executor.pid_dir
    try:
        markers = pid_markers(pid_dir)
    except OSError as exc:
        workflow.logger.log(f"Cannot inspect acquisition processes: {exc}")
        return False
    stopped = False
    # Snapshot all marked trees, including native children if the parent died.
    for marker in markers:
        try:
            stopped = stop_owned_process_tree(marker, signal.SIGTERM) or stopped
            prune_exited_marker(marker)
        except (OSError, PermissionError) as exc:
            workflow.logger.log(f"Cannot stop acquisition process {marker.name}: {exc}")
    if stopped:
        workflow.logger.log("WORKFLOW CANCELLED")
    return stopped
