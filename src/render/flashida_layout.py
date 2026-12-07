"""Presentation-only shared acquisition layout and future two-phase proposal.

No workflow/controller/native calls belong in the proposal renderer. Only the
two currently supported execution modes may reach the existing start handlers.
"""
from pathlib import Path
import hashlib

import streamlit as st

from src import flashida_tdp as tdp
from src.render.flashida_tdp import render_settings

PROPOSAL = "two-phase-proposal"
MODES = {
    "acquisition-only": "MS1 acquisition only",
    "acquisition-and-analysis": "MS1 acquisition + TDP analysis",
    PROPOSAL: "Complete two-phase experiment (proposal)",
}


def workflow_choice(workspace, saved, *, disabled=False):
    token = hashlib.sha256(str(Path(workspace).resolve()).encode()).hexdigest()[:12]
    key = f"flashida-workflow-choice-{token}"
    if disabled:
        st.caption("Workflow configuration is locked during execution.")
        return saved["execution-mode"]
    return st.radio("Experiment workflow", list(MODES), format_func=MODES.get,
                    index=list(MODES).index(saved["execution-mode"]), key=key)


def launch_problems(goal, saved_mode, *, busy=False):
    """UI-only launch guard; never translate a proposal into a live action."""
    if goal == PROPOSAL:
        return ["Complete two-phase experiment is a design proposal only. Select an implemented workflow to start."]
    if goal not in ("acquisition-only", "acquisition-and-analysis"):
        return ["Select a supported workflow."]
    if busy:
        return ["Another acquisition or analysis is running in this workspace."]
    if goal != saved_mode:
        return ["Save TDP settings to apply the selected workflow mode before starting."]
    return []


def render_two_phase_proposal(source, *, disabled=False):
    """Interactive mock-up. Session widgets only: no backend writes or actions."""
    st.header("4. Targeted MS2 parameters")
    st.warning("DESIGN PROPOSAL — automatic two-phase execution is not implemented. "
               "These controls are illustrative and are not applied to any run.")
    with st.container(border=True):
        st.multiselect("Target selection reasons", ["Quality", "Differential abundance", "Conditional"],
                       default=["Quality", "Differential abundance", "Conditional"],
                       key="proposal-reasons", disabled=disabled)
        st.selectbox("Quality-only targets", ["All measured samples", "Detected samples only"],
                     key="proposal-quality", disabled=disabled)
        st.selectbox("Differential-abundance targets", ["Both contrasted conditions", "Higher-abundance condition only",
                                                         "All measured samples"],
                     key="proposal-da", disabled=disabled)
        st.selectbox("Conditional targets", ["Detected condition only", "Detected individual samples",
                                              "All measured samples"], key="proposal-conditional", disabled=disabled)
        st.selectbox("Scheduling windows", ["Master list windows", "Sample-specific apex (master fallback)"],
                     key="proposal-rt", disabled=disabled)
        st.checkbox("Strict inclusion-list targeting", value=True, key="proposal-strict", disabled=disabled)
        st.text_input("MS2 FLASHIda method template (proposed)", key="proposal-template", disabled=disabled)
        st.caption("Current native format would require one injection per sample and measured CV; "
                   "CV-aware targeting in a single injection is a future design question.")
        if source == "instrument":
            st.text_input("Prepared MS2 Xcalibur sequence (proposed)", key="proposal-sequence", disabled=disabled)
            st.radio("Transition to MS2", ["Pause for operator review", "Automatically proceed after validation"],
                     key="proposal-handoff", disabled=disabled)
            st.caption("Automatic sequence control, readiness checks and safe handoff require supervisor review "
                       "and instrument validation. No Xcalibur commands will be sent.")
        else:
            st.info("Proposed simulation path: prepare and validate MS2 lists/methods only. "
                    "No fragment spectra or identifications would be generated.")
    st.caption("Proposed phases: MS1 → TDP analysis → sample-specific inclusion lists → "
               + ("targeted MS2 acquisition" if source == "instrument" else "MS2 plan dry run"))
    # Deliberately disabled, with no callback and no execution path.
    st.button("Start complete two-phase experiment (not implemented)", disabled=True, key="proposal-start")


def render_setup_tail(workspace, simulation_params, source, goal, *, disabled=False):
    st.header("3. TDP analysis parameters")
    render_settings(workspace, simulation_params, disabled, requested_mode=goal, proposal=goal == PROPOSAL)
    if goal == PROPOSAL:
        render_two_phase_proposal(source, disabled=disabled)
    st.header("5. Review and execute" if goal == PROPOSAL else "4. Review and execute")
    saved = tdp.load_settings(workspace, simulation_params)
    return launch_problems(goal, saved["execution-mode"], busy=disabled)
