"""Simulation source selection; persisted plan is the only queue authority."""
from pathlib import Path
import hashlib

import streamlit as st

from src import flashida_experiment as design
from src.render.flashida_design import render_design_editor
from src.workflow.file_lock import file_lock


def append_sources(root, paths):
    """Read/append/write the current persisted draft, preserving annotations."""
    root = Path(root)
    with file_lock(root / ".locks" / "simulation-plan.lock"):
        plan = design.load_plan(root)
        before = len(plan["runs"])
        plan["runs"] = design.add_sources(plan["runs"], paths)
        design.save_plan(root, plan)
    return plan, len(plan["runs"]) - before


def render_source_queue(root, running, suggested, *, browse=None):
    root = Path(root)
    plan = design.load_plan(root)
    token = hashlib.sha256(str(root.resolve()).encode()).hexdigest()[:10]
    st.subheader("MS1 acquisition queue")
    st.caption("Choose the spectra to replay, then annotate each acquisition. "
               "Save any pending design edits before adding more files.")
    if not running:
        folder_key = f"flashida-sim-folder-{token}"
        # On older Streamlit versions a changing value= alters widget identity,
        # even with a key. Seed once, rather than passing a changing default
        # derived from the simulator configuration below this editor.
        if folder_key not in st.session_state:
            st.session_state[folder_key] = str(suggested)
        folder = st.text_input("Look for RAW/mzML files in a local folder", key=folder_key)
        available = []
        if Path(folder).is_dir():
            try:
                available = sorted(str(p.resolve()) for p in Path(folder).iterdir()
                                   if p.is_file() and p.suffix.lower() in (".raw", ".mzml"))
            except OSError as exc:
                st.error(f"Cannot read source folder: {exc}")
        elif folder:
            st.caption("Folder not found. Enter another folder or an absolute file path.")
        existing = {str(r["file_path"]).casefold() for r in plan["runs"]}
        available = [p for p in available if p.casefold() not in existing]
        # Reset selection when the available file set changes, never because a
        # simulator setting elsewhere on the page has changed.
        version = hashlib.sha256(repr(available).encode()).hexdigest()[:12]
        with st.form(f"flashida-sim-pick-{token}-{version}", clear_on_submit=False):
            picked = st.multiselect("Select precollected MS1 files", available,
                                    format_func=lambda p: Path(p).name,
                                    key=f"flashida-sim-selected-{token}-{version}",
                                    help="Files are referenced directly, not uploaded or copied.")
            # A form's values reach the server together with submission.
            # Do NOT disable this button based on the last server-side selection:
            # form inputs are not sent until the button is clicked.
            add = st.form_submit_button("Add selected MS1 files", disabled=not available)
        with st.form(f"flashida-sim-manual-form-{token}", clear_on_submit=False):
            manual = st.text_input("Or add file path", key=f"flashida-sim-manual-{token}",
                                   placeholder="/mnt/c/.../sample.raw")
            add_manual = st.form_submit_button("Add this file")
        paths = None
        if add:
            paths = picked
        elif add_manual:
            paths = [manual.strip()] if manual.strip() else []
        if browse is not None and st.button("Browse MS1 files", key=f"flashida-sim-browse-{token}"):
            paths = browse()
        if paths is not None:
            if not paths:
                st.info("Select at least one MS1 file first.")
            else:
                try:
                    plan, added = append_sources(root, list(paths))
                except (ValueError, OSError) as exc:
                    st.error(f"Could not add MS1 files: {exc}")
                else:
                    # No explicit rerun here. Render the newly persisted plan
                    # immediately in this same script run. The shared editor
                    # already versions its widget identity by plan content.
                    st.success(f"Added {added} MS1 file(s). Queue now contains {len(plan['runs'])} acquisition(s)."
                               if added else "The selected files are already in the acquisition queue.")
    st.caption(f"{len(plan['runs'])} acquisition(s) in the saved queue.")
    return render_design_editor(root, plan, running)
