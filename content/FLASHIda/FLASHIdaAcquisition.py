"""Shared top-to-bottom acquisition setup; execution remains in existing backends."""
from pathlib import Path
import streamlit as st

from src import flashida, flashida_experiment as design, flashida_method
from src.common.common import local_workspaces_dir, page_setup, save_params
from src import flashida_tdp as tdp

params = page_setup()
if not flashida.available():
    st.info("FLASHIda is a developer feature of the desktop app.")
    st.stop()

from src.render import ida_runs
from src.render.flashida_design import render_design_editor
from src.render.flashida_layout import workflow_choice, render_setup_tail
from src.render.flashida_pages import page_session, activity, active_source, render_current
from content.FLASHIda.FLASHIdaSimulation import render_simulation_setup, render_simulation_start

acquisition = page_session()
wf, sim_wf = acquisition.backends["instrument"], acquisition.backends["simulation"]
states = activity(acquisition)
busy = any(states.values())
workspace = Path(wf.workflow_dir).parent
sim_params = sim_wf.parameter_manager.get_parameters_from_json()

st.title("FLASHIda acquisition")
st.caption("Configure one experiment from top to bottom. Inspect historical experiments on Results.")
mode_key = "flashida-acquisition-source-radio"
preference_key = "flashida-last-acquisition-source"
active = active_source(acquisition, states)
if active:
    # Render a separate read-only label rather than mutating the source widget.
    source = active
    st.session_state[preference_key] = source.title()
    st.caption(f"Acquisition source: {source.title()} (locked during execution)")
else:
    modes = ["Instrument", "Simulation"]
    previous_mode = st.session_state.get(preference_key, st.session_state.get("flashida-acquisition-source", "Instrument"))
    mode = st.radio("Acquisition source", modes, horizontal=True, key=mode_key,
                    index=modes.index(previous_mode) if previous_mode in modes else 0)
    st.session_state[preference_key] = mode
    source = mode.lower()
goal = workflow_choice(workspace, tdp.load_settings(workspace, sim_params), disabled=busy)

if source == "simulation":
    plan = render_simulation_setup(sim_wf, busy)
    problems = render_setup_tail(workspace, sim_wf.parameter_manager.get_parameters_from_json(),
                                 source, goal, disabled=busy)
    render_simulation_start(sim_wf, acquisition, plan, problems, disabled=busy)
else:
    wf_params = wf.parameter_manager.get_parameters_from_json()
    st.header("1. MS1 acquisitions")
    st.caption("Configure expected RAW filenames and methods. Xcalibur still controls the physical sequence.")
    configured = all(str(wf_params.get(k) or "").strip() for k in ("executable", "raw-files", "method-folder"))
    with st.expander("Instrument PC", expanded=not configured and not busy):
        if busy:
            for field, label in (("executable", "FLASHIda executable"), ("raw-files", "Raw file folder"),
                                 ("method-folder", "Method folder")):
                st.text_input(label, str(wf_params.get(field) or ""), disabled=True)
            st.caption("Managed MS1 experiment: " + ("yes" if wf_params.get("managed-experiment") else "no"))
        else:
            wf.configure()
            wf.parameter_manager.save_parameters()
            wf_params = wf.parameter_manager.get_parameters_from_json()
    raw_dir = str(wf_params.get("raw-files") or "").strip()
    method_dir = str(wf_params.get("method-folder") or "").strip()

    def setup_footer():
        # Keep the design and start controls inside the run-table fragment:
        # they must see edits to the authoritative run table immediately.
        if activity(acquisition) != states:
            st.rerun()
        st.header("2. Experimental design and contrasts")
        plan = None
        saved = design.load_plan(wf.workflow_dir, filename=design.INSTRUMENT_PLAN_FILE)
        try:
            plan = design.instrument_plan(saved, flashida_method.load_runs(wf.workflow_dir), raw_dir)
        except ValueError as exc:
            st.caption(f"Experimental design: {exc}")
        else:
            render_design_editor(wf.workflow_dir, plan, busy, instrument=True)
        st.caption("Enable Managed MS1 experiment under Instrument PC for finite MS1 runs and TDP analysis. "
                   "The existing continuous IDA watcher remains available when it is unchecked.")
        problems = render_setup_tail(workspace, sim_wf.parameter_manager.get_parameters_from_json(),
                                     source, goal, disabled=busy)
        if busy:
            st.caption("Setup locked during execution.")
            return
        current = wf.parameter_manager.get_parameters_from_json()
        problems += ida_runs.start_problems(wf.workflow_dir, current)
        if current.get("managed-experiment") is True:
            if plan is None or plan != saved:
                problems.append("Save the current instrument acquisition design first.")
            else:
                try:
                    design.validated_plan(plan, check_files=False)
                except ValueError as exc:
                    problems.append(str(exc))
        elif goal == "acquisition-and-analysis":
            st.info("Managed MS1 experiment is off. Starting will use the existing continuous IDA watcher, "
                    "not automatic TDP analysis.")
        warnings = ida_runs.method_warnings(wf.workflow_dir, str(current.get("method-folder") or ""))
        for problem in problems:
            st.warning(problem)
        for warning in warnings:
            st.warning(warning)
        override = bool(warnings) and not problems
        if not problems:
            st.caption(f"Watches {raw_dir} for the newest sequence and planned RAW files.")
        if st.button("Run anyway" if override else "Start acquisition", type="secondary" if override else "primary",
                     disabled=bool(problems), key="flashida-instrument-start"):
            try:
                acquisition.start("instrument")
            except (ValueError, OSError) as exc:
                st.error(str(exc))
            else:
                st.rerun()

    ida_runs.runs_table(wf.workflow_dir, local_workspaces_dir(st.session_state.settings), raw_dir,
                        busy, footer=setup_footer, folder=method_dir)

render_current(acquisition, source, states)
save_params(params)
