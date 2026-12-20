"""Shared watcher retains legacy behaviour and managed safety checks."""
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch
import pytest
from src.targeted_acquisition.instrument import InstrumentAcquisition


def setup(tmp_path):
    exe=tmp_path/"Flash.exe"
    exe.touch()
    raw=tmp_path/"raw"
    raw.mkdir()
    watcher=InstrumentAcquisition()
    watcher.workflow_dir=tmp_path
    watcher.logger=Mock()
    watcher.executor=Mock()
    params={"executable":str(exe),"raw-files":str(raw)}
    runs=[{"name":"sample","method":{}}]
    return watcher, params, runs


def test_managed_refuses_preexisting_raw(tmp_path):
    watcher,params,runs=setup(tmp_path)
    (Path(params["raw-files"])/"sample.raw").touch()
    progress=Mock()
    with patch("src.flashida_method.check",return_value=[]), patch("src.flashida_method.unknown_keys",return_value=[]):
        assert not watcher._acquire(params,runs,progress,True)
    progress.update_run.assert_called_once_with("sample.raw","skipped",reason="RAW file existed before start")
    watcher.executor.run_command.assert_not_called()


def test_original_watcher_keeps_waiting_after_existing_raw(tmp_path):
    watcher,params,runs=setup(tmp_path)
    (Path(params["raw-files"])/"sample.raw").touch()
    with patch("src.flashida_method.check",return_value=[]), patch("src.flashida_method.unknown_keys",return_value=[]), \
         patch("src.targeted_acquisition.instrument.time.sleep",side_effect=InterruptedError("stop test")):
        with pytest.raises(InterruptedError):
            watcher._acquire(params,runs)
    watcher.executor.run_command.assert_not_called()
