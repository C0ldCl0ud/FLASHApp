"""Shared target-review interface and real-instrument MS2 arming controls."""
from pathlib import Path
import hashlib
import json
import zipfile
import io

import pandas as pd
import streamlit as st

from src import flashida_ms2 as ms2
from src.flashida_controller import read_progress


@st.cache_data(ttl=60, max_entries=3, show_spinner=False)
def _context(record, analysis):
    return ms2.read_context(record, analysis)


def render_targeted_panel(record, analysis, acquisition, *, disabled=False, instrument=False):
    st.subheader("Targeted MS2 acquisition")
    st.caption("Prepare sample-specific inclusion lists. One injection per measured CV; "
               "the native five-column list does not encode CV. No hardware is started during preparation.")
    token = hashlib.sha256(str(analysis).encode()).hexdigest()[:12]
    if not st.checkbox("Open MS2 preparation and review", key=f"ms2-open-{token}", value=False):
        return
    try:
        ctx = _context(record, analysis)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        st.warning(f"Target preparation unavailable: {exc}")
        return
    if not ctx["groups"]:
        st.warning("No numerical FAIMS CV groups are available for native targeting.")
        return

    with st.expander("Prepare a new sample-specific MS2 queue", expanded=False):
        reasons = st.multiselect("Target selection reasons", ms2.REASONS, default=list(ms2.REASONS),
                                 key=f"ms2-reasons-{token}", disabled=disabled)
        conditional = st.selectbox("Conditional targets", ["detected_condition", "detected_sample", "all_measured"],
                                    format_func=lambda x: {"detected_condition": "Only the detected condition",
                                        "detected_sample": "Only individual samples with detection",
                                        "all_measured": "All samples measured at this CV"}[x],
                                    key=f"ms2-cond-{token}", disabled=disabled)
        differential = st.selectbox("Differential-abundance targets", ["both_conditions", "higher_condition", "all_measured"],
                                     format_func=lambda x: {"both_conditions": "Both contrasted conditions",
                                         "higher_condition": "Only higher-abundance condition",
                                         "all_measured": "All samples measured at this CV"}[x],
                                     key=f"ms2-da-{token}", disabled=disabled)
        quality = st.selectbox("Quality-only targets", ["all_measured", "detected_sample"],
                               format_func=lambda x: {"all_measured": "All samples measured at this CV",
                                   "detected_sample": "Only samples with detection"}[x],
                               key=f"ms2-quality-{token}", disabled=disabled)
        rt = st.selectbox("Scheduling windows", ["master", "sample_apex"],
                          format_func=lambda x: "Master list windows" if x == "master" else "Sample's original apex (master fallback)",
                          key=f"ms2-rt-{token}", disabled=disabled)
        strict = st.checkbox("Strict inclusion: only listed targets", value=True, key=f"ms2-strict-{token}", disabled=disabled)
        if not strict:
            st.warning("Non-strict mode may acquire additional native IDA targets.")
        st.caption("Conditional and DA scope restrictions are hard gates for multiply-tagged targets, "
                   "even if the quality reason is also selected. Only CVs actually measured for the sample are offered.")
        policy = dict(reasons=reasons, conditional=conditional, differential=differential,
                      quality=quality, rt=rt, strict=strict)
        try:
            proposed = ms2.proposed_runs(ctx, policy)
        except (ValueError, KeyError, TypeError) as exc:
            st.error(str(exc))
            proposed = []
        if proposed:
            version = hashlib.sha256(json.dumps(policy, sort_keys=True).encode()).hexdigest()[:10]
            queue = st.data_editor(pd.DataFrame(proposed), hide_index=True,
                                   disabled=True if disabled else ["sample_id", "cv_group", "cv", "targets"],
                                   key=f"ms2-queue-{token}-{version}", width="stretch")
            selected_rows = [r for r in queue.to_dict("records") if r["include"]]
            exclusions = {}
            if selected_rows:
                inspect = st.selectbox("Inspect / exclude individual targets", selected_rows,
                                       format_func=lambda r: r["sample_id"] + " · " + str(r["cv"]) + " V",
                                       key=f"ms2-inspect-{token}-{version}")
                # Exclusions persist independently for each sample/CV while reviewing.
                for row in selected_rows:
                    sample, group = row["sample_id"], row["cv_group"]
                    values, _ = ms2.select_for_sample(ctx, sample, group, policy)
                    ids = [t["consensus_feature_id"] for t in values]
                    widget = f"ms2-exclude-{token}-{version}-{sample}-{group}"
                    storage = widget + "-saved"
                    saved = [x for x in st.session_state.get(storage, []) if x in ids]
                    if (sample, group) == (inspect["sample_id"], inspect["cv_group"]):
                        if widget not in st.session_state:
                            st.session_state[widget] = saved
                        labels = {t["consensus_feature_id"]: f"{t['consensus_feature_id']} · {t['mass']} Da · {t['reason']}" for t in values}
                        saved = st.multiselect("Exclude targets from this injection", ids, format_func=labels.get,
                                               key=widget, disabled=disabled)
                        st.session_state[storage] = saved
                        st.caption(f"{len(values)-len(saved)} targets after manual exclusions")
                        st.dataframe(pd.DataFrame(values[:200]), hide_index=True, width="stretch")
                    exclusions[(sample, group)] = saved
            template = st.text_input("Absolute path to validated FLASHIda MS2 method template JSON",
                                     key=f"ms2-template-{token}", disabled=disabled)
            if st.button("Generate review bundle", key=f"ms2-prepare-{token}", disabled=disabled or not selected_rows or not template):
                try:
                    folder, _ = ms2.make_bundle(ctx, policy, selected_rows, template, excluded=exclusions)
                except (OSError, ValueError, KeyError, TypeError) as exc:
                    st.error(str(exc))
                else:
                    st.success(f"Prepared {folder.name}")
                    st.rerun()

    root = Path(analysis) / "targeted_ms2"
    bundles = sorted((p for p in root.iterdir() if (p / ms2.BUNDLE_FILE).is_file()),
                     key=lambda p: p.stat().st_mtime_ns, reverse=True) if root.is_dir() else []
    if not bundles:
        return
    folder = st.selectbox("Prepared MS2 bundle", bundles, format_func=lambda p: p.name,
                          key=f"ms2-bundle-{token}")
    try:
        manifest = ms2.validate_bundle(folder)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        st.error(f"Bundle no longer valid: {exc}")
        return
    st.dataframe(pd.DataFrame(manifest["runs"]), hide_index=True, width="stretch")
    st.caption(f"{len(manifest['runs'])} injections · {sum(r['targets'] for r in manifest['runs'])} scheduled target instances "
               "(not unique proteoforms)")
    with st.expander("Review generated native method and list"):
        run = st.selectbox("Injection", manifest["runs"], format_func=lambda r: r["name"],
                           key=f"ms2-review-{folder}")
        st.json(ms2.read_json(folder / run["method"]))
        st.code((folder / run["inclusion"]).read_text(encoding="utf-8")[:12000], language=None)
    # This package is a review/export, not a portable ready-to-launch method:
    # the absolute list and log paths must remain valid on the instrument PC.
    data = io.BytesIO()
    with zipfile.ZipFile(data, "w", zipfile.ZIP_DEFLATED) as z:
        for rel in [ms2.BUNDLE_FILE, *manifest["files"]]:
            z.write(folder / rel, rel)
    st.download_button("Download MS2 review bundle (ZIP)", data.getvalue(), file_name=f"ms2-{folder.name}.zip",
                       key=f"ms2-zip-{folder}")
    st.caption("Methods contain absolute local paths. Exported bundles are for review; "
               "regenerate on the instrument PC or explicitly remap and validate paths before use.")
    result_file = folder / "acquisition-result.json"
    if result_file.is_file():
        result = ms2.read_json(result_file)
        targeted = acquisition.targeted
        if result["state"] == "running" and targeted is not None and not targeted.get_workflow_status()["running"]:
            result = ms2.acquisition_report(folder, read_progress(targeted.workflow_dir, running=True))
        st.write("Targeted acquisition:", result["state"])
        st.dataframe(pd.DataFrame([{"Run": r["name"], "State": r["state"], "CV": r["cv"],
            "Planned targets": r["planned_targets"],
            "Matched returned MS2 targets": r.get("evaluation", {}).get("summary", {}).get("matched_acquired_targets"),
            "Logged identified targets": r.get("evaluation", {}).get("summary", {}).get("matched_logged_identified_targets"),
            "Evaluation": r.get("evaluation", {}).get("state", "")} for r in result["runs"]]), hide_index=True)
        st.download_button("Download acquisition report", json.dumps(result, indent=2), file_name=result_file.name,
                           key=f"ms2-result-{folder}")
        return
    if not instrument:
        st.info("Simulation can prepare/review lists, but cannot acquire MS2 spectra. Use Instrument mode on the instrument PC.")
        return
    st.caption("Prepare a fresh Xcalibur sequence containing exactly the reviewed RAW names, with the correct sample positions, "
               "LC gradient, instrument method and CV. Save it in the configured RAW folder. Arm FLASHApp before starting Xcalibur.")
    params = acquisition.backends["instrument"].parameter_manager.get_parameters_from_json()
    try:
        request = ms2.preflight(folder, params)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        st.warning(f"Not ready to arm: {exc}")
        return
    st.code(request["sequence"], language=None)
    approved = st.checkbox("I reviewed the target lists, methods, sample positions, CVs and fresh Xcalibur sequence. "
                           "I will start the sequence only after FLASHApp is watching.",
                           key=f"ms2-approved-{folder}-{request['bundle_sha256']}-{request['sequence_sha256']}", disabled=disabled)
    if st.button("Arm targeted MS2 acquisition", type="primary", key=f"ms2-arm-{folder}",
                 disabled=disabled or not approved):
        try:
            acquisition.start_targeted(folder, request["bundle_sha256"], request["sequence_sha256"])
        except (OSError, ValueError, KeyError, TypeError) as exc:
            st.error(str(exc))
        else:
            st.rerun()


@st.fragment(run_every="2s")
def render_active_targeted(workflow, acquisition):
    if not workflow.get_workflow_status()["running"]:
        st.rerun()
    st.subheader("Targeted MS2 acquisition running")
    request_path = Path(workflow.workflow_dir) / ms2.REQUEST_FILE
    if request_path.is_file():
        request = ms2.read_json(request_path)
        st.caption("Approved bundle: " + request["folder"])
        st.caption("Sequence: " + request["sequence"])
    record = read_progress(workflow.workflow_dir, running=True)
    if record.get("runs"):
        st.dataframe(pd.DataFrame([{"Acquisition": k, **v} for k, v in record["runs"].items()]), hide_index=True)
    log = Path(workflow.workflow_dir) / "logs" / "minimal.log"
    if log.is_file():
        st.code("\n".join(log.read_text(encoding="utf-8", errors="replace").splitlines()[-60:]), language=None)
    st.warning("Stopping FLASHApp is not a substitute for stopping the Xcalibur sequence or instrument.")
    if st.button("Stop targeted FLASHIda workflow", key="ms2-stop-active"):
        try:
            acquisition.stop_targeted()
        except (OSError, ValueError) as exc:
            st.error(str(exc))
        else:
            st.rerun()
