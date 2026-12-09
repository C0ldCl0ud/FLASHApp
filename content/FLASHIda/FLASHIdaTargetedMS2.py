"""Manual targeted MS2 preparation and execution, using existing M4 handlers."""
import streamlit as st
from src import flashida, flashida_tdp as tdp
from src.common.common import page_setup, save_params
from src.render.flashida_pages import page_session, activity, choose_experiment
from src.render.flashida_ms2 import render_targeted_panel, render_active_targeted

params = page_setup()
if not flashida.available():
    st.info("FLASHIda is a developer feature of the desktop app.")
    st.stop()

session = page_session()
states = activity(session)
st.title("Targeted MS2")
st.caption("Manual second-phase preparation, review and acquisition. Automatic two-phase execution is a design proposal only.")
if states["targeted"]:
    render_active_targeted(session.targeted, session)
else:
    record = choose_experiment(session, "flashida-ms2-experiment", completed_only=True)
    if record:
        source = record["source"]
        wf = session.backends[source]
        folders = [p for p in tdp.analysis_dirs(wf.workflow_dir, record["experiment_id"])
                   if tdp.analysis_status(p).get("state") == "complete"]
        if not folders:
            st.info("Complete a scientific analysis on Results first.")
        else:
            folder = st.selectbox("Completed analysis attempt", folders, format_func=lambda p: p.name,
                                  key="flashida-ms2-analysis-" + record["experiment_id"])
            render_targeted_panel(record, folder, session, disabled=any(states.values()),
                                  instrument=source == "instrument")
    st.page_link("content/FLASHIda/FLASHIdaResults.py", label="Open experiment results")
save_params(params)
