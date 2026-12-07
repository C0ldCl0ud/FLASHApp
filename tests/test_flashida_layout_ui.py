"""UI-only lifecycle layout contracts. No instrument or workflow workers."""
from pathlib import Path
from types import SimpleNamespace
import json

import pytest

pytest.importorskip("streamlit")
from streamlit.testing.v1 import AppTest
from src.render.flashida_layout import PROPOSAL, launch_problems
from src.render.flashida_pages import experiment_records, current_analysis
from src.flashida_controller import STATE_FILE
from src import flashida_tdp as tdp


@pytest.mark.parametrize("source", ["simulation", "instrument"])
def test_proposal_controls_cannot_launch_or_write_backend(tmp_path, source):
    script = f"""
import streamlit as st
from src.render.flashida_layout import PROPOSAL, render_two_phase_proposal, launch_problems
render_two_phase_proposal({source!r})
st.button("Existing workflow start", disabled=bool(launch_problems(PROPOSAL, "acquisition-and-analysis")))
"""
    at = AppTest.from_string(script).run()
    assert not at.exception
    assert all(button.disabled for button in at.button)
    assert any("DESIGN PROPOSAL" in w.value for w in at.warning)
    at.multiselect[0].set_value(["Conditional"]).run()
    assert not at.exception
    assert all(button.disabled for button in at.button)
    assert not list(tmp_path.iterdir())


def test_launch_guard_preserves_existing_supported_modes():
    for mode in ("acquisition-only", "acquisition-and-analysis"):
        assert not launch_problems(mode, mode)
        assert launch_problems(mode, mode, busy=True)
    assert launch_problems("acquisition-only", "acquisition-and-analysis")
    assert launch_problems(PROPOSAL, "acquisition-and-analysis")


def test_cross_source_history_and_active_analysis(tmp_path):
    backends = {}
    for source in ("simulation", "instrument"):
        root = tmp_path / source
        root.mkdir()
        (root / "experiment-history").mkdir()
        backends[source] = SimpleNamespace(workflow_dir=root)
        record = {"source": source, "experiment_id": source + "-current", "started": "2026-12-07",
                  "runs": {}, "plan": {}}
        tdp.write_json(root / STATE_FILE, record)
        tdp.write_json(root / "experiment-history" / "old.json",
                       dict(record, experiment_id=source + "-old", started="2026-12-06"))
    records = experiment_records(backends)
    assert len(records) == 4
    assert {r["source"] for r in records} == {"simulation", "instrument"}
    assert records[0]["experiment_id"].endswith("-current")
    record = next(r for r in records if r["experiment_id"] == "simulation-current")
    root = backends["simulation"].workflow_dir
    folder = root / "analysis" / record["experiment_id"] / "attempt"
    folder.mkdir(parents=True)
    tdp.write_json(folder / "analysis-manifest.json", {"state": "running"})
    tdp.write_json(root / "active-analysis.json", {"folder": str(folder), "experiment_id": record["experiment_id"]})
    session = SimpleNamespace(backends=backends, analysis=None)
    selected, report = current_analysis(session, "simulation", record,
                                        {"simulation": True, "analysis": False})
    assert selected == folder.resolve()
    assert report["state"] == "running"


def test_proposal_does_not_change_saved_workflow_when_settings_are_saved(tmp_path):
    saved = dict(tdp.DEFAULT_SETTINGS, **{"wsl-project": "/tmp/thesis", "execution-mode": "acquisition-only"})
    tdp.save_settings(tmp_path, saved)
    script = f"""
from src.render.flashida_layout import PROPOSAL, render_setup_tail
render_setup_tail({str(tmp_path)!r}, {{}}, "simulation", PROPOSAL)
"""
    at = AppTest.from_string(script).run()
    assert not at.exception
    next(b for b in at.button if b.label == "Save TDP settings").click().run()
    assert not at.exception
    assert tdp.load_settings(tmp_path)["execution-mode"] == "acquisition-only"
    assert next(b for b in at.button if b.label.startswith("Start complete")).disabled
