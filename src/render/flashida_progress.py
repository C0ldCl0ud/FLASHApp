"""Shared progress display for FLASHIda instrument and simulation."""
from pathlib import Path

import streamlit as st

from src.flashida_controller import read_progress, ready_for_analysis


@st.fragment(run_every="2s")
def render_experiment_progress(wf, was_running):
    running = wf.get_workflow_status()["running"]
    if running != was_running:
        st.rerun()
    log = Path(wf.workflow_dir) / "logs" / "minimal.log"
    try:
        cancelled = "WORKFLOW CANCELLED" in log.read_text(encoding="utf-8", errors="replace")
    except OSError:
        cancelled = False
    record = read_progress(wf.workflow_dir, running=running, cancelled=cancelled)
    st.subheader("Experiment progress")
    if not record:
        st.caption("Starting acquisition..." if running else "No experiment recorded in this mode yet.")
        return
    states = record["runs"]
    completed = sum(row["state"] == "complete" for row in states.values())
    st.progress(completed / max(len(states), 1), text=f"{completed}/{len(states)} acquisitions complete")
    st.caption(f"Experiment {record['experiment_id'][:8]} · {record['source']} · "
               f"{record['state'].replace('_', ' ')}")
    rows = []
    for source in record["plan"]["runs"]:
        from src.flashida_controller import acquisition_id
        run = states[acquisition_id(source["file_path"])]
        rows.append({"Acquisition": Path(source["file_path"]).name,
                     "Sample": source.get("sample_id", ""),
                     "Condition": source.get("condition", ""),
                     "Replicate": source.get("biological_replicate", ""),
                     "State": run["state"]})
    st.dataframe(rows, hide_index=True, width="stretch")
    if record.get("error"):
        st.error(record["error"])
    if ready_for_analysis(record, running=running):
        st.success("All planned acquisitions completed. TDP analysis is not started in M5.")
    elif record.get("state") == "ms1_complete" and not record.get("full_replay"):
        st.warning("Scan-limited replay completed; not eligible for full experiment analysis.")
    elif record.get("state") in ("failed", "cancelled", "interrupted"):
        st.warning("Acquisition did not finish successfully. No downstream analysis will start.")
    if record.get("managed"):
        st.caption("Planned analysis (M1): " + " → ".join(record["analysis_stages"])
                   + ". Conversion, analysis and inclusion-list generation are not yet executed.")
    with st.expander("Experiment snapshot"):
        st.json(record)
