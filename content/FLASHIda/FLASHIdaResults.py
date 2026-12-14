"""Historical acquisition and TDP results, independent of experiment setup."""
import streamlit as st
from src import flashida
from src.common.common import page_setup, save_params
from src.flashida_controller import ready_for_analysis
from src.render.flashida_pages import page_session, activity, choose_experiment, render_record, render_experiment_download
from src.render.flashida_tdp import render_analysis_panel, render_settings
from content.FLASHIda.FLASHIdaSimulation import _show_results

params = page_setup()
if not flashida.available():
    st.info("FLASHIda is a developer feature of the desktop app.")
    st.stop()

session = page_session()
states = activity(session)
busy = any(states.values())
st.title("FLASHIda results")
st.caption("Inspect saved experiments from either acquisition source. Scientific plots and comparisons between analysis attempts will be added later.")
record = choose_experiment(session, "flashida-results-experiment")
if record:
    source = record["source"]
    wf = session.backends[source]
    render_record(record)
    render_experiment_download(wf.workflow_dir, record, busy)
    if source == "simulation":
        st.subheader("Native replay results")
        _show_results(wf, record)
    else:
        st.subheader("Native acquisition logs")
        for run in record["runs"].values():
            if run.get("native_log_directory"):
                st.code(str(run["native_log_directory"]), language=None)
        st.page_link("content/FLASHIda/FLASHIdaViewer.py", label="Open native FLASHIda viewer")
    if ready_for_analysis(record):
        st.subheader("Reanalysis settings")
        st.caption("Changes here are shared with Acquisition. Reanalysis never repeats the acquisition.")
        sim = session.backends["simulation"]
        from pathlib import Path
        render_settings(Path(wf.workflow_dir).parent, sim.parameter_manager.get_parameters_from_json(), busy)
        render_analysis_panel(wf, session.analysis, session, source, states[source], states["analysis"],
                              record=record, busy=busy)
        st.page_link("content/FLASHIda/FLASHIdaTargetedMS2.py", label="Prepare or inspect targeted MS2")
    else:
        st.info("Full managed MS1 completion is required for analysis and MS2 preparation.")
else:
    st.caption("Older native instrument logs remain available in Viewer.")

# Historical runs without an experiment record retain their existing reader.
with st.expander("Legacy standalone simulations"):
    _show_results(session.backends["simulation"])
st.page_link("content/FLASHIda/FLASHIdaAcquisition.py", label="Return to acquisition")
save_params(params)
