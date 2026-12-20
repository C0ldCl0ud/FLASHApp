"""Exclusive local FLASHIda instrument ownership across workflows and workspaces.

The OS releases the lock on worker exit. A surviving Flash.exe is a separate
guard against an abruptly terminated worker. This does not control Xcalibur
or arbitrate acquisition software outside FLASHApp.
"""
from contextlib import contextmanager
import os
from pathlib import Path
import psutil
from src.workflow.file_lock import file_lock


def lock_path():
    root = os.environ.get("LOCALAPPDATA")
    if os.name == "nt" and not root:
        raise RuntimeError("LOCALAPPDATA is required for the instrument ownership lock")
    return Path(root or Path.home()/".local/state")/"FLASHApp"/"locks"/"instrument.lock"


def check_no_native_controller():
    for process in psutil.process_iter(["name"]):
        try:
            if (process.info["name"] or "").casefold() == "flash.exe" and process.is_running():
                raise RuntimeError("Flash.exe is already running. Confirm the previous acquisition has stopped.")
        except psutil.NoSuchProcess:
            continue


@contextmanager
def instrument_ownership():
    # One instrument per local desktop user, deliberately independent of RAW
    # directory, executable location and workspace.
    acquired = False
    try:
        with file_lock(lock_path(), blocking=False):
            acquired = True
            check_no_native_controller()
            yield
    except BlockingIOError as exc:
        if acquired:
            raise
        raise RuntimeError("Another FLASHApp acquisition owns the instrument. Stop it before arming another.") from exc
