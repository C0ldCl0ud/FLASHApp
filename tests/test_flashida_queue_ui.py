"""Exercise the actual Streamlit source-queue submission and shared editor."""
from pathlib import Path
import json

import pytest

pytest.importorskip("streamlit")
from streamlit.testing.v1 import AppTest

from src import flashida_experiment as design
from src.render.flashida_queue import append_sources


def app(root, folder):
    script = f"""
from src.render.flashida_queue import render_source_queue
render_source_queue({str(root)!r}, False, {str(folder)!r})
"""
    return AppTest.from_string(script, default_timeout=15).run()


def button(at, label):
    return next(b for b in at.button if b.label == label)


def assert_rows(at, names):
    assert not at.exception
    # The first dataframe is the actual shared acquisition editor; the other
    # is the contrasts editor. This checks rendering, not only disk writes.
    rows = at.dataframe[0].value
    assert [Path(p).name for p in rows["file_path"]] == names


def test_add_selection_displays_persisted_rows_without_second_click(tmp_path):
    root, folder = tmp_path / "workspace", tmp_path / "data"
    folder.mkdir()
    aa, ga = folder / "test_AA.raw", folder / "test_GA.raw"
    aa.touch()
    ga.touch()
    at = app(root, folder)
    assert not at.exception
    at.multiselect[0].set_value([str(aa), str(ga)])
    button(at, "Add selected MS1 files").click().run()
    assert_rows(at, [aa.name, ga.name])
    assert len(design.load_plan(root)["runs"]) == 2
    at.run()
    assert_rows(at, [aa.name, ga.name])
    assert_rows(app(root, folder), [aa.name, ga.name])


def test_manual_path_and_existing_annotations_survive_add(tmp_path):
    root, folder = tmp_path / "workspace", tmp_path / "data"
    folder.mkdir()
    aa, ga = folder / "test_AA.raw", folder / "test_GA.raw"
    aa.touch()
    ga.touch()
    plan, _ = append_sources(root, [str(aa)])
    plan["runs"] = design.apply_ecoli_preset(plan["runs"])
    design.save_plan(root, plan)
    at = app(root, folder)
    next(t for t in at.text_input if t.label == "Or add file path").set_value(str(ga))
    button(at, "Add this file").click().run()
    assert_rows(at, [aa.name, ga.name])
    assert design.load_plan(root)["runs"][0]["sample_id"] == "AA"
    assert append_sources(root, [str(aa)])[1] == 0
    assert len(design.load_plan(root)["runs"]) == 2


def test_source_selection_survives_changed_configuration_default(tmp_path):
    root, folder = tmp_path / "workspace", tmp_path / "data"
    folder.mkdir()
    raw = folder / "AA.raw"
    raw.touch()
    at = app(root, folder)
    folder_key = next(t.key for t in at.text_input if t.label.startswith("Look for"))
    # Simulate the session surviving a changed project configuration.
    at.session_state[folder_key]  # widget must hold the chosen folder
    at.multiselect[0].set_value([str(raw)])
    button(at, "Add selected MS1 files").click().run()
    assert_rows(at, [raw.name])


def test_raw_folder_survives_running_view_and_new_session(tmp_path):
    root, default, chosen = tmp_path / "workspace", tmp_path / "data", tmp_path / "custom"
    default.mkdir()
    chosen.mkdir()
    (chosen / "AA.raw").touch()
    script = f"""
import streamlit as st
from src.render.flashida_queue import render_source_queue
running = st.checkbox("Running")
render_source_queue({str(root)!r}, running, {str(default)!r})
"""
    at = AppTest.from_string(script).run()
    at.text_input[0].set_value(str(chosen)).run()
    assert not at.exception
    assert at.multiselect[0].options == ["AA.raw"]
    at.checkbox[0].check().run()
    assert not at.exception
    at.checkbox[0].uncheck().run()
    assert not at.exception
    assert at.text_input[0].value == str(chosen)
    fresh = AppTest.from_string(script).run()
    assert fresh.text_input[0].value == str(chosen)


def test_saved_simulator_configuration_survives_run_and_restart(tmp_path):
    # Exercise the actual renderer with the same strict read/merge/write
    # interface used by ParameterManager, without native pyOpenMS in UI CI.
    root = tmp_path / "simulation"
    root.mkdir()
    params = root / "params.json"
    initial = {"unrelated": "preserve", "simulator-executable": "old.exe",
               "scan-limit": "100", "wsl-environment": "old-env"}
    params.write_text(json.dumps(initial))
    script = f"""
import json
from pathlib import Path
import streamlit as st
from src.render.flashida_simulator_settings import render_simulator_settings
class PM:
    param_prefix = "simulation-param-"
    def read_parameters_strict(self):
        return json.loads(Path({str(params)!r}).read_text())
    def write_parameters(self, values):
        Path({str(params)!r}).write_text(json.dumps(values))
running = st.checkbox("Running")
show = st.checkbox("Show configuration", value=True)
if show:
    render_simulator_settings({str(root)!r}, PM(), running)
"""
    at = AppTest.from_string(script).run()
    assert not at.exception
    next(t for t in at.text_input if t.label.startswith("Flash.Simulator.exe")).set_value("new.exe")
    next(t for t in at.text_input if t.label.startswith("Maximum MS1")).set_value("")
    next(t for t in at.text_input if t.label == "WSL conda environment").set_value("openms-experiments")
    button(at, "Save simulator configuration").click().run()
    assert not at.exception
    saved = json.loads(params.read_text())
    assert saved["simulator-executable"] == "new.exe"
    assert saved["scan-limit"] == ""
    assert saved["wsl-environment"] == "openms-experiments"
    assert saved["unrelated"] == "preserve"
    at.checkbox[0].check().run()
    assert all(t.disabled for t in at.text_input)
    at.checkbox[1].uncheck().run()
    at.checkbox[0].uncheck().run()
    at.checkbox[1].check().run()
    assert not at.exception
    assert json.loads(params.read_text()) == saved
    fresh = AppTest.from_string(script).run()
    assert not fresh.exception
    assert next(t.value for t in fresh.text_input if t.label.startswith("Flash.Simulator.exe")) == "new.exe"
    assert next(t.value for t in fresh.text_input if t.label.startswith("Maximum MS1")) == ""
    assert next(t.value for t in fresh.text_input if t.label == "WSL conda environment") == "openms-experiments"
