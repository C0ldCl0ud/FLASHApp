"""TDP integration contracts without Streamlit, WSL or hardware."""
import json
from pathlib import Path
from unittest.mock import patch

from src import flashida_tdp as tdp
from src.flashida_controller import ExperimentController, STATE_FILE


class Logger:
    def log(self, *args):
        pass


class Workflow:
    def __init__(self, path):
        self.workflow_dir = path
        path.mkdir()
        self.logger = Logger()
        self.executor = self


def completed(wf, tmp_path, *, full=True, managed=True):
    source = tmp_path / "AA.raw"
    source.write_text("test data")
    plan = {"runs": [{"file_path": str(source), "sample_id": "AA",
                       "condition": "acetate", "biological_replicate": "1", "faims_cv": "-40"}],
            "contrasts": []}
    c = ExperimentController(wf.workflow_dir, "simulation", plan, managed=managed, full_replay=full)
    c.update_run(source, "running")
    c.update_run(source, "complete")
    assert c.finish(True)
    return c.record


def test_defaults_and_settings_snapshot(tmp_path):
    root = tmp_path / "sim"
    root.mkdir()
    settings = tdp.freeze_settings(root)
    assert settings["execution-mode"] == "acquisition-and-analysis"
    assert settings["faims-mode"] == "auto"
    assert settings["min-mass-da"] == settings["min-charge"] == 0
    assert settings["rt-filter-enabled"] is False
    assert settings["rt-alignment"] == "pose"
    assert settings["coverage-mode"] == "partial"
    assert settings["q-threshold"] == .05
    assert settings["abs-log2fc-threshold"] == .58
    assert settings["min-qscore"] == .8
    assert settings["top-fraction"] == .5
    assert settings["rt-margin-seconds"] == 30
    assert [settings[k] for k in ("priority-quality", "priority-diff-abundance", "priority-conditional")] == [2, 2, 2]
    tdp.save_settings(tmp_path, dict(settings, **{"min-charge": 4}))
    assert tdp.worker_settings(root)["min-charge"] == 0
    assert tdp.load_settings(tmp_path)["min-charge"] == 4


def test_automatic_only_on_full_success(tmp_path):
    wf = Workflow(tmp_path / "sim")
    completed(wf, tmp_path)
    with patch.object(tdp, "run_analysis", return_value=True) as execute:
        assert not tdp.maybe_analyze(wf, False, tdp.DEFAULT_SETTINGS)
        assert tdp.maybe_analyze(wf, True, {"execution-mode": "acquisition-only"})
        execute.assert_not_called()
        assert tdp.maybe_analyze(wf, True, tdp.DEFAULT_SETTINGS)
        execute.assert_called_once()
        assert "source_fingerprint" in tdp.read_json(wf.workflow_dir / STATE_FILE)["runs"]["aa"]
    completed(wf, tmp_path, full=False)
    with patch.object(tdp, "run_analysis") as execute:
        assert tdp.maybe_analyze(wf, True, tdp.DEFAULT_SETTINGS)
        execute.assert_not_called()


def test_repeat_analysis_creates_independent_outputs(tmp_path):
    wf = Workflow(tmp_path / "sim")
    record = completed(wf, tmp_path)
    settings = dict(tdp.DEFAULT_SETTINGS, **{"wsl-project": str(tmp_path)})
    calls = []
    def command(settings, job, out):
        calls.append((json.loads(job.read_text()), out))
        return ["mock"]
    def execute(_):
        _, out = calls[-1]
        (out / "inclusion_list").mkdir()
        (out / "inclusion_list" / "inclusion_list.tsv").write_text("mass\n")
        tdp.write_json(out / "analysis-manifest.json", {"state": "complete"})
        return True
    wf.run_command = execute
    with patch.object(tdp, "command_for_analysis", side_effect=command):
        assert tdp.run_analysis(wf, record, settings)
        assert tdp.run_analysis(wf, record, dict(settings, **{"min-charge": 4}))
    assert calls[0][1] != calls[1][1]
    assert calls[0][0]["settings"]["min-charge"] == 0
    assert calls[1][0]["settings"]["min-charge"] == 4
    assert calls[0][0]["cache_dir"] == calls[1][0]["cache_dir"]
    assert len(tdp.analysis_dirs(wf.workflow_dir, record["experiment_id"])) == 2


def test_failed_analysis_does_not_destroy_successful_acquisition(tmp_path):
    wf = Workflow(tmp_path / "sim")
    record = completed(wf, tmp_path)
    wf.run_command = lambda _: False
    with patch.object(tdp, "command_for_analysis", return_value=["mock"]):
        assert not tdp.run_analysis(wf, record, dict(tdp.DEFAULT_SETTINGS, **{"wsl-project": str(tmp_path)}))
    assert tdp.eligible_records(wf.workflow_dir)[0]["experiment_id"] == record["experiment_id"]
    attempt = tdp.analysis_dirs(wf.workflow_dir, record["experiment_id"])[0]
    assert tdp.analysis_status(attempt)["state"] == "failed"


def test_cancel_status_and_marker(tmp_path):
    folder = tmp_path / "attempt"
    folder.mkdir()
    tdp.write_json(folder / "analysis-manifest.json", {"state": "running"})
    tdp.write_json(tmp_path / "active-analysis.json", {"folder": str(folder)})
    assert tdp.analysis_status(folder)["state"] == "interrupted"
    tdp.request_cancel(tmp_path)
    assert tdp.analysis_status(folder)["state"] == "cancelled"
    tdp.write_json(folder / "analysis-manifest.json", {"state": "complete"})
    assert tdp.analysis_status(folder)["state"] == "complete"


def test_wsl_analysis_command_resolves_relative_workspace_before_cd(tmp_path, monkeypatch):
    import shlex
    app = tmp_path / "FLASHApp"
    app.mkdir()
    monkeypatch.chdir(app)
    thesis = tmp_path / "Thesis project"
    thesis.mkdir()
    (thesis / "tdp_ms1_workflow.py").touch()
    workspace = Path("../workspaces-FLASHApp/Test workspace/analysis/attempt")
    workspace.mkdir(parents=True)
    job = workspace / "analysis-job.json"
    job.touch()
    settings = dict(tdp.DEFAULT_SETTINGS, **{"wsl-project": str(thesis)})
    with patch.object(tdp, "is_wsl", return_value=True):
        cmd = tdp.command_for_analysis(settings, job, workspace)
    assert cmd[:2] == ["bash", "-lc"]
    assert "cd " + shlex.quote(str(thesis)) in cmd[-1]
    assert "--job " + shlex.quote(str(job.resolve())) in cmd[-1]
    assert "--out " + shlex.quote(str(workspace.resolve())) in cmd[-1]


def test_wsl_analysis_runs_from_relative_workspace_with_real_command_builder(tmp_path, monkeypatch):
    app = tmp_path / "FLASHApp"
    app.mkdir()
    monkeypatch.chdir(app)
    wf = Workflow(Path("simulation"))
    record = completed(wf, tmp_path)
    thesis = tmp_path / "Thesis project"
    thesis.mkdir()
    (thesis / "tdp_ms1_workflow.py").touch()
    settings = dict(tdp.DEFAULT_SETTINGS, **{"wsl-project": str(thesis)})

    def execute(command):
        import shlex
        argv = shlex.split(command[-1])
        out = Path(argv[argv.index("--out") + 1])
        job = Path(argv[argv.index("--job") + 1])
        assert out.is_absolute() and job.is_absolute()
        assert job.is_file()
        assert out == job.parent
        pointer = tdp.read_json(wf.workflow_dir / "active-analysis.json")
        assert Path(pointer["folder"]) == out
        (out / "inclusion_list").mkdir()
        (out / "inclusion_list" / "inclusion_list.tsv").write_text("mass\\n")
        tdp.write_json(out / "analysis-manifest.json", {"state": "complete"})
        return True

    wf.run_command = execute
    with patch.object(tdp, "is_wsl", return_value=True):
        assert tdp.run_analysis(wf, record, settings)
    assert tdp.eligible_records(wf.workflow_dir)[0]["experiment_id"] == record["experiment_id"]
    assert len(tdp.analysis_dirs(wf.workflow_dir, record["experiment_id"])) == 1


def test_relative_workspace_matches_absolute_active_attempt(tmp_path, monkeypatch):
    app = tmp_path / "FLASHApp"
    app.mkdir()
    monkeypatch.chdir(app)
    root = Path("../workspace/flashida-ms1-simulation")
    folder = root / "analysis" / "experiment" / "attempt"
    folder.mkdir(parents=True)
    tdp.write_json(folder / "launch.json", {"state": "starting"})
    tdp.write_json(folder / "analysis-manifest.json", {"state": "running"})
    tdp.write_json(root / "active-analysis.json", {"folder": str(folder.resolve())})
    pointer = tdp.read_json(root / "active-analysis.json")
    active = Path(pointer["folder"]).resolve()
    attempts = tdp.analysis_dirs(root, "experiment")
    assert attempts == [active]
    assert tdp.analysis_status(attempts[0], running=active in attempts)["state"] == "running"
    assert tdp.analysis_status(attempts[0], running=False)["state"] == "interrupted"
