"""Cross-process ownership and failure handling without an instrument."""
import json
import subprocess
import sys
import time
from pathlib import Path
from unittest.mock import patch
import psutil
import pytest
from src import instrument_ownership as ownership
from src.workflow.process_state import register_process_marker, stop_owned_process_tree, prune_exited_marker


def test_instrument_lock_shared_across_processes(tmp_path):
    lock = tmp_path/"instrument.lock"
    with patch.object(ownership,"lock_path",return_value=lock), patch.object(ownership,"check_no_native_controller"):
        with ownership.instrument_ownership():
            code = ("from src import instrument_ownership as o; from pathlib import Path; "
                    "o.lock_path=lambda:Path(" + repr(str(lock)) + "); "
                    "o.check_no_native_controller=lambda:None; "
                    "exec('with o.instrument_ownership(): pass')")
            result = subprocess.run([sys.executable,"-c",code],capture_output=True,text=True,timeout=10)
            assert result.returncode != 0
            assert "owns the instrument" in result.stderr
        with ownership.instrument_ownership():
            pass


def test_native_controller_guard_releases_lock_after_error(tmp_path):
    lock = tmp_path/"instrument.lock"
    with patch.object(ownership,"lock_path",return_value=lock):
        with patch.object(ownership,"check_no_native_controller",side_effect=RuntimeError("busy")):
            with pytest.raises(RuntimeError,match="busy"):
                with ownership.instrument_ownership():
                    pytest.fail("busy instrument acquired")
        with patch.object(ownership,"check_no_native_controller"):
            with ownership.instrument_ownership():
                pass


def test_stop_owned_tree_tracks_and_terminates_native_descendant(tmp_path):
    script = ("import subprocess,sys,time; "
              "p=subprocess.Popen([sys.executable,'-c','import time;time.sleep(60)']); "
              "print(p.pid,flush=True);time.sleep(60)")
    parent = subprocess.Popen([sys.executable,"-c",script],stdout=subprocess.PIPE,text=True)
    child = None
    try:
        child = psutil.Process(int(parent.stdout.readline()))
        marker = tmp_path/str(parent.pid)
        register_process_marker(marker,parent.pid)
        assert stop_owned_process_tree(marker,15)
        parent.wait(timeout=10)
        try:
            child.wait(timeout=10)
        except psutil.TimeoutExpired:
            assert child.status() == psutil.STATUS_ZOMBIE
        assert not prune_exited_marker(marker)
        assert not prune_exited_marker(tmp_path/str(child.pid))
    finally:
        if parent.poll() is None:
            parent.kill()
            parent.wait()
        if child is not None:
            try:
                child.kill()
            except psutil.NoSuchProcess:
                pass
        parent.stdout.close()


def test_stale_tree_marker_does_not_authorize_stop(tmp_path):
    marker = tmp_path/str(__import__("os").getpid())
    register_process_marker(marker,int(marker.name))
    record=json.loads(marker.read_text())
    record["create_time"]-=100
    marker.write_text(json.dumps(record))
    assert not stop_owned_process_tree(marker,15)
