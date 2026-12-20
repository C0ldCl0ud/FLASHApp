"""Review and explicitly arm a sample-specific targeted MS2 queue."""
import json
import os
import streamlit as st
from . import ms2
from .controller import STATE_FILE


def render_ms2(workflow, root):
    st.subheader("Targeted MS2 preparation")
    record = json.loads((root / STATE_FILE).read_text())
    settings = json.loads((root / "ms2-settings.json").read_text())
    template = st.text_input("MS2 method template", value=settings["template"], key=str(root)+"-template")
    busy = workflow.get_workflow_status()["running"]
    if st.button("Prepare sample-specific inclusion lists", key=str(root)+"-prepare", disabled=busy):
        try:
            ctx = ms2.read_context(record, root)
            folder, manifest = ms2.make_bundle(ctx,settings["policy"],ms2.proposed_runs(ctx,settings["policy"]),template)
            st.success(f"Prepared {len(manifest['runs'])} MS2 injections")
        except (ValueError,OSError,KeyError) as exc:
            st.error(str(exc))
    for folder in sorted((root/"targeted_ms2").glob("*")):
        if not (folder/ms2.BUNDLE_FILE).is_file():
            continue
        with st.expander("MS2 queue " + folder.name):
            try:
                manifest = ms2.validate_bundle(folder)
            except (ValueError,OSError,KeyError) as exc:
                st.error(str(exc))
                continue
            st.dataframe(manifest["runs"])
            if (folder/"acquisition-result.json").is_file():
                st.json(ms2.read_json(folder/"acquisition-result.json"))
                continue
            if record["source"] != "instrument" or os.name != "nt":
                st.caption("Export-only on this acquisition mode or host.")
                continue
            key = str(folder)
            st.caption("Save a fresh Xcalibur sequence containing exactly these RAW names. Arm before starting the sequence.")
            exe = st.text_input("Instrument Flash.exe", value=settings["executable"], key=key+"-exe")
            raw = st.text_input("MS2 RAW folder", value=settings["raw-files"], key=key+"-raw")
            try:
                request = ms2.preflight(folder, {"executable":exe,"raw-files":raw})
            except (ValueError,OSError,KeyError) as exc:
                st.info(str(exc))
                continue
            request["parent_run_id"] = workflow.run_id
            approval = st.checkbox("I reviewed these methods, targets and the fresh instrument sequence.",
                key=key+request["bundle_sha256"]+request["sequence_sha256"]+"-approve")
            if st.button("Arm targeted MS2 acquisition", key=key+"-arm", disabled=busy or not approval):
                from .phase2 import reviewed_request
                try:
                    reviewed_request(workflow.workflow_dir,request)
                    # Restore the parent settings and native follow-up metadata.
                    parent = workflow.run_id
                    if not workflow.follow_up(parent, changes={"targeted-ms2-request":request},
                                              note="Reviewed targeted MS2 acquisition"):
                        raise ValueError("Parent run parameters unavailable")
                    workflow.start_workflow()
                    if workflow.run_id == parent:
                        raise ValueError("Targeted MS2 was not started")
                except (ValueError,OSError,KeyError) as exc:
                    # An unsuccessful launch must not leave a reviewed request armed.
                    stored = workflow.parameter_manager.read_parameters_strict()
                    if stored.pop("targeted-ms2-request", None) is not None:
                        workflow.parameter_manager.write_parameters(stored)
                    st.session_state.pop(workflow.parameter_manager.param_prefix+"targeted-ms2-request", None)
                    st.error(str(exc))
                else:
                    st.switch_page(str(workflow.run_page))
