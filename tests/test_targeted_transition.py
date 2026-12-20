"""Mocked boundary tests; no instrument, native engine or real RAW conversion."""
import json
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch, Mock
import pytest
from src.targeted_acquisition import orchestrator, simulation, phase2
from src.targeted_acquisition.controller import STATE_FILE
from src.workflow.RunManager import RunManager
from src.workflow.process_state import prune_exited_marker


def workflow(tmp_path):
    source = tmp_path / "AA.mzML"
    source.write_text("test data")
    root = tmp_path / "workspace"
    root.mkdir()
    out = root / "results"
    out.mkdir()
    pid_dir = root / "pids"
    executor = SimpleNamespace(pid_dir=pid_dir, run_python=Mock(return_value=True))
    return SimpleNamespace(workflow_dir=root, results_dir=out, logger=Mock(),
        executor=executor, file_manager=SimpleNamespace(get_files=lambda _: [source]),
        params={"acquisition-mode":"simulation","mzML-files":[str(source)],
            "simulation-samples":[dict(file=source.name,condition="A",replicate=1,sample_id="AA")]})


def run_experiment(wf, completed=True):
    def replay(params, root, logger, plan, progress):
        assert params["_targeted_cache"] == str(wf.workflow_dir/"tdp-cache")
        assert params["fileconverter-executable"] == "FileConverter"
        for row in plan["runs"]:
            progress.update_run(row["file_path"], "running")
            progress.update_run(row["file_path"], "complete" if completed else "failed")
        return completed
    with patch.object(simulation, "_execute_batch", side_effect=replay), \
         patch("shutil.which", side_effect=lambda name: name), \
         patch("src.targeted_acquisition.runtime.check_runtime",return_value=[]), \
         patch.object(orchestrator, "compare_experiment", return_value=None):
        return orchestrator.execute_experiment(wf)


def test_full_handoff_skips_statistics_without_contrasts(tmp_path):
    wf = workflow(tmp_path)
    assert run_experiment(wf)
    calls = wf.executor.run_python.call_args_list
    assert [c.args[1]["stage"] for c in calls] == ["prepare","deconvolve","consensus","inclusion"]
    root = next(wf.results_dir.glob("targeted-*"))
    assert (root/"complete").exists()
    job = json.loads((root/"job.json").read_text())
    assert job["cache_dir"] == str(wf.workflow_dir/"tdp-cache")
    assert job["settings"]["consensus-executable"] == "FLASHQuantConsensus"


def test_failed_replay_never_starts_science(tmp_path):
    wf = workflow(tmp_path)
    assert not run_experiment(wf, completed=False)
    wf.executor.run_python.assert_not_called()


def test_failed_scientific_stage_blocks_inclusion(tmp_path):
    wf = workflow(tmp_path)
    wf.executor.run_python.side_effect = [True, False]
    assert not run_experiment(wf)
    root = next(wf.results_dir.glob("targeted-*"))
    assert not (root/"complete").exists()
    assert json.loads((root/"launch.json").read_text())["stage"] == "deconvolve"


def parent_queue(tmp_path, source="instrument"):
    runs = RunManager(tmp_path)
    parent = runs.new_run("MS1")
    runs.finish(parent,"finished")
    root = runs.results_dir(parent)/"targeted-example"
    folder = root/"targeted_ms2"/"bundle"
    folder.mkdir(parents=True)
    (root/"complete").touch()
    (root/STATE_FILE).write_text(json.dumps({"experiment_id":"E","source":source}))
    return {"parent_run_id":parent,"folder":str(folder)}, folder


def test_ms2_parent_and_source_verified(tmp_path):
    request, folder = parent_queue(tmp_path)
    with patch.object(phase2.ms2,"verify_launch",return_value={"experiment_id":"E","source":"instrument"}):
        assert phase2.reviewed_request(tmp_path,request)["experiment_id"] == "E"
    with patch.object(phase2.ms2,"verify_launch",return_value={"experiment_id":"different","source":"instrument"}):
        with pytest.raises(ValueError,match="does not belong"):
            phase2.reviewed_request(tmp_path,request)
    request["folder"] = str(tmp_path/"outside")
    with pytest.raises(ValueError,match="not in the selected"):
        phase2.reviewed_request(tmp_path,request)


def test_simulation_queue_export_only(tmp_path):
    request, _ = parent_queue(tmp_path, "simulation")
    with patch.object(phase2.ms2,"verify_launch",return_value={"experiment_id":"E","source":"simulation"}):
        with pytest.raises(ValueError,match="export-only"):
            phase2.reviewed_request(tmp_path,request)


def test_phase2_uses_new_results_and_preserves_parent_report(tmp_path):
    request, folder = parent_queue(tmp_path)
    out = tmp_path/"phase2-results"
    out.mkdir()
    wf = SimpleNamespace(workflow_dir=tmp_path,results_dir=out,logger=Mock(),executor=Mock())
    def execute(watcher, actual):
        assert watcher.workflow_dir == out
        assert actual == request
        (folder/"acquisition-result.json").write_text('{"state":"complete"}')
        return True
    with patch.object(phase2.ms2,"verify_launch",return_value={"experiment_id":"E","source":"instrument"}), \
         patch.object(phase2.ms2,"execute_targeted",side_effect=execute):
        assert phase2.execute_phase2(wf,request)
    assert json.loads((out/"ms2-result.json").read_text())["state"] == "complete"


def test_native_producer_uses_bundled_package_and_shared_tools(tmp_path):
    cmd = simulation.native_producer_command(tmp_path/"AA.raw",tmp_path/"replay",
        tmp_path/"cache",{"fileconverter":"custom converter.exe"},"recorded-cv")
    assert cmd[cmd.index("--fileconverter")+1] == "custom converter.exe"
    assert cmd[cmd.index("--cache-dir")+1] == str(tmp_path/"cache")
    assert "run_module" in cmd[3]


def test_simulator_child_uses_template_identity_marker(tmp_path):
    import sys
    proc = simulation.tracked_spawn([sys.executable,"-c","import time;time.sleep(30)"],tmp_path)
    marker = tmp_path/str(proc.pid)
    try:
        assert json.loads(marker.read_text())["pid"] == proc.pid
    finally:
        proc.terminate()
        proc.wait(timeout=10)
        assert not prune_exited_marker(marker)


def test_scientific_exception_marks_launch_failed(tmp_path):
    wf=workflow(tmp_path)
    wf.executor.run_python.side_effect=RuntimeError("native failure")
    with pytest.raises(RuntimeError,match="native failure"):
        run_experiment(wf)
    root=next(wf.results_dir.glob("targeted-*"))
    assert not (root/"complete").exists()
    assert json.loads((root/"launch.json").read_text())["state"]=="failed"
