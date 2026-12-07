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
