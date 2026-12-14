"""Shared TDP analysis settings, execution and history widgets."""
from pathlib import Path
import csv
from itertools import islice
import hashlib

import streamlit as st

from src import flashida_tdp as tdp


def render_settings(workspace, simulation_params, disabled, *, requested_mode=None, proposal=False):
    s = tdp.load_settings(workspace, simulation_params)
    token = hashlib.sha256(str(Path(workspace).resolve()).encode()).hexdigest()[:10]
    rt = f"{s['rt-min-minutes']:g}–{s['rt-max-minutes']:g} min" if s["rt-filter-enabled"] else "full RT range"
    st.caption(f"Saved: {s['min-mass-da']:g} Da · charge {s['min-charge']} · {rt} · "
               f"Qscore ≥ {s['min-qscore']:g} · top {100*s['top-fraction']:g}% · "
               f"{s['flashdeconv-threads']} FLASHDeconv thread(s) · "
               f"{s['rt-alignment']} alignment · {s['execution-mode']}")
    with st.expander("TDP analysis settings", expanded=False):
        st.caption("Shared for instrument and simulation. Save changes before starting acquisition or analysis.")
        with st.form(f"tdp-settings-{token}", clear_on_submit=False):
            if requested_mode is not None and not proposal:
                s["execution-mode"] = requested_mode
                st.caption("Execution mode follows the workflow selected above; save to apply.")
            elif proposal:
                st.caption("Design proposal: the existing executable workflow mode is not changed.")
            else:
                modes = ["acquisition-and-analysis", "acquisition-only"]
                s["execution-mode"] = st.radio("After a successful full MS1 experiment", modes,
                    index=modes.index(s["execution-mode"]), format_func=lambda x: {
                        "acquisition-and-analysis": "Automatically run TDP analysis",
                        "acquisition-only": "Acquisition only"}[x], disabled=disabled)
            s["wsl-project"] = st.text_input("WSL thesis checkout", value=s["wsl-project"], disabled=disabled)
            s["wsl-environment"] = st.text_input("WSL conda environment", value=s["wsl-environment"], disabled=disabled)
            st.markdown("**FAIMS and deconvolution**")
            s["faims-mode"] = st.selectbox("FAIMS mode", ["auto", "require"],
                index=["auto", "require"].index(s["faims-mode"]), disabled=disabled)
            a, b = st.columns(2)
            s["min-mass-da"] = a.number_input("Minimum mass (Da; 0 = native default)", min_value=0., value=float(s["min-mass-da"]), disabled=disabled)
            s["min-charge"] = b.number_input("Minimum charge (0 = native default)", min_value=0, value=int(s["min-charge"]), disabled=disabled)
            s["flashdeconv-threads"] = st.number_input("FLASHDeconv threads", min_value=1,
                value=int(s["flashdeconv-threads"]), step=1, disabled=disabled,
                help="Threads per FLASHDeconv invocation; samples and FAIMS groups remain sequential.")
            s["rt-filter-enabled"] = st.checkbox("Enable retention-time filtering", value=s["rt-filter-enabled"], disabled=disabled)
            a, b = st.columns(2)
            s["rt-min-minutes"] = a.number_input("RT min (minutes)", min_value=0., value=float(s["rt-min-minutes"]), disabled=disabled)
            s["rt-max-minutes"] = b.number_input("RT max (minutes)", min_value=0., value=float(s["rt-max-minutes"]), disabled=disabled)
            st.markdown("**Alignment and differential abundance**")
            s["rt-alignment"] = st.selectbox("RT alignment", ["pose", "none"], index=["pose", "none"].index(s["rt-alignment"]), disabled=disabled)
            st.caption("Partial FLASHQuant consensus; DA is executed only for explicit contrasts.")
            a, b = st.columns(2)
            s["q-threshold"] = a.number_input("Q-value threshold", min_value=0.000001, max_value=1., value=float(s["q-threshold"]), format="%.6f", disabled=disabled)
            s["abs-log2fc-threshold"] = b.number_input("Minimum absolute log2 fold change", min_value=0., value=float(s["abs-log2fc-threshold"]), disabled=disabled)
            st.markdown("**Inclusion-list selection**")
            a, b, c = st.columns(3)
            s["min-qscore"] = a.number_input("Minimum Qscore2D", min_value=0., max_value=1., value=float(s["min-qscore"]), disabled=disabled)
            fraction = b.number_input("Top fraction (%)", min_value=.01, max_value=100., value=float(s["top-fraction"])*100, disabled=disabled)
            s["top-fraction"] = fraction / 100
            s["rt-margin-seconds"] = c.number_input("RT margin (seconds)", min_value=0., value=float(s["rt-margin-seconds"]), disabled=disabled)
            a, b, c = st.columns(3)
            for col, key, label in ((a, "priority-quality", "Quality priority"),
                                    (b, "priority-diff-abundance", "DA priority"),
                                    (c, "priority-conditional", "Conditional priority")):
                s[key] = col.number_input(label, min_value=0, value=int(s[key]), disabled=disabled)
            st.markdown("**Native executable paths (in WSL)**")
            for key in tdp.DEFAULT_SETTINGS:
                if key.endswith("-executable"):
                    s[key] = st.text_input(key.removesuffix("-executable"), value=s[key], disabled=disabled)
            save = st.form_submit_button("Save TDP settings", disabled=disabled)
        if save:
            if s["rt-filter-enabled"] and s["rt-min-minutes"] >= s["rt-max-minutes"]:
                st.error("Minimum RT must be less than maximum RT.")
            elif not s["wsl-project"].strip() or not s["wsl-environment"].strip():
                st.error("Set the thesis checkout and conda environment.")
            elif any(not s[key].strip() for key in s if key.endswith("-executable")):
                st.error("Native executable names/paths cannot be empty.")
            else:
                tdp.save_settings(workspace, s)
                st.success("TDP settings saved.")


def render_table_artifacts(folder, stage, names):
    """Preview and export saved tables, without recomputing scientific results."""
    root = Path(folder) / stage
    files = sorted(p for p in root.rglob("*.tsv") if p.name in names) if root.is_dir() else []
    if not files:
        st.caption("No tables saved for this stage.")
        return
    chosen = st.selectbox("Saved table", files, format_func=lambda p: p.relative_to(root).as_posix(),
                          key=f"tdp-table-{folder}-{stage}")
    try:
        with chosen.open(encoding="utf-8-sig", newline="") as stream:
            preview = list(islice(csv.DictReader(stream, delimiter="\t"), 200))
        st.caption("First 200 rows; download for the complete table.")
        if preview:
            st.dataframe(preview, hide_index=True, width="stretch")
        st.download_button("Download table", chosen.read_bytes(), file_name=chosen.name,
                           key=f"tdp-table-download-{chosen}")
    except OSError as exc:
        st.warning(f"Saved table unavailable: {exc}")


@st.fragment(run_every="2s")
def render_analysis_panel(wf, analysis_wf, acquisition, source, was_running, was_analysis_running, *, record=None, busy=False):
    running = wf.get_workflow_status()["running"]
    analysis_running = analysis_wf.get_workflow_status()["running"]
    if running != was_running or analysis_running != was_analysis_running:
        st.rerun()
    root = Path(wf.workflow_dir)
    st.subheader("TDP analysis")
    records = [record] if record is not None and record.get("experiment_id") in {r["experiment_id"] for r in tdp.eligible_records(root)} else ([] if record is not None else tdp.eligible_records(root))
    if not records:
        st.caption("Complete a full managed acquisition before running analysis.")
        if analysis_running and st.button("Stop TDP analysis", key=f"tdp-stop-{root}"):
            acquisition.stop_analysis()
            st.rerun()
        return
    active = tdp.read_json(Path(analysis_wf.workflow_dir) / tdp.REQUEST_FILE) if analysis_running else {}
    ids = {record["experiment_id"]: record for record in records}
    requested = active.get("record", {}).get("experiment_id")
    if running:
        requested = tdp.read_json(root / "active-analysis.json").get("experiment_id") or tdp.read_json(root / "experiment-state.json").get("experiment_id")
    if record is not None:
        selected = record["experiment_id"]
        st.caption(f"Experiment {selected[:8]}")
    elif requested in ids:
        selected = requested
        st.caption(f"Analyzing experiment {selected[:8]}")
    else:
        selected = st.selectbox("Completed experiment", list(ids),
            format_func=lambda key: f"{key[:8]} · {ids[key].get('started', '')} · {len(ids[key]['runs'])} acquisitions",
            key=f"tdp-experiment-{root}", disabled=running or analysis_running)
    if analysis_running:
        if st.button("Stop TDP analysis", key=f"tdp-stop-{root}"):
            try:
                acquisition.stop_analysis()
            except (ValueError, OSError) as exc:
                st.error(str(exc))
            else:
                st.rerun()
    elif not running and st.button("Run / rerun analysis only", key=f"tdp-rerun-{root}", disabled=busy):
        try:
            acquisition.start_analysis(source, selected)
        except (ValueError, OSError) as exc:
            st.error(str(exc))
        else:
            st.rerun()
    folders = tdp.analysis_dirs(root, selected)
    if not folders:
        st.caption("No analysis attempts for this experiment.")
        return
    owner = analysis_wf if analysis_running else wf
    pointer = tdp.read_json(Path(owner.workflow_dir) / "active-analysis.json")
    active_folder = Path(pointer["folder"]).resolve() if pointer.get("folder") else None
    if active_folder in folders:
        folder = active_folder
    else:
        folder = st.selectbox("Analysis attempt", folders, format_func=lambda path: path.name,
                              key=f"tdp-attempt-{root}-{selected}")
    report = tdp.analysis_status(folder, running=folder == active_folder and (running or analysis_running))
    state = report.get("state", "unknown")
    st.caption(f"{folder.name} · {state}")
    if report.get("stages"):
        st.dataframe(report["stages"], hide_index=True, width="stretch")
    if state == "complete":
        st.success(f"Analysis completed · {report.get('inclusion_summary', {}).get('total_targets', 0)} targets")
        view = st.radio("Scientific results", ["Overview", "Features", "Differential abundance",
                                               "Inclusion list", "IDA comparison"],
                        horizontal=True, key=f"tdp-result-view-{folder}")
        if view == "Overview":
            st.json({k: report[k] for k in ("alignment_summary", "contrast_summary", "inclusion_summary")
                     if k in report}, expanded=False)
            st.caption("Detailed scientific plots and cross-attempt comparison will be added later.")
        elif view == "Features":
            render_table_artifacts(folder, "alignment", ("consensus.tsv", "abundance_matrix.tsv",
                                   "detection_patterns.tsv", "run_order.tsv"))
        elif view == "Differential abundance":
            if not (folder / "differential_abundance").is_dir():
                st.info("No differential-abundance outputs for this analysis (e.g. no contrast defined).")
            else:
                render_table_artifacts(folder, "differential_abundance",
                                       ("significant_features.tsv", "differential_abundance.tsv",
                                        "normalization_factors.tsv"))
        elif view == "Inclusion list":
            for cv, item in report.get("inclusion_summary", {}).get("cv_groups", {}).items():
                if item.get("warning"):
                    st.warning(f"{cv}: {item['warning']}")
            cv_reports = report.get("inclusion_summary", {}).get("cv_groups", {})
            if cv_reports:
                st.dataframe([{"CV group": cv, "Selection": item.get("selection_source"),
                               "Targets": item.get("exported_targets", 0)}
                              for cv, item in cv_reports.items()], hide_index=True)
            for contrast, item in report.get("contrast_summary", {}).get("contrasts", {}).items():
                for cv, reason in item.get("skipped_cv_groups", {}).items():
                    st.caption(f"Contrast {contrast} skipped for {cv}: {reason}")
            combined = folder / "inclusion_list" / "inclusion_list.tsv"
            if combined.is_file():
                with combined.open(encoding="utf-8", newline="") as stream:
                    preview = list(islice(csv.DictReader(stream, delimiter="\t"), 200))
                if preview:
                    st.caption("Inclusion list preview (first 200 targets)")
                    st.dataframe(preview, hide_index=True, width="stretch")
            for file in sorted((folder / "inclusion_list").glob("*.tsv")):
                st.download_button("Download " + file.name, file.read_bytes(), file_name=file.name,
                                   key=f"tdp-download-{folder}-{file.name}")
        else:
            from src.render.flashida_comparison import render_comparison
            render_comparison(ids[selected], folder, disabled=busy or running or analysis_running)
    elif state in ("failed", "cancelled", "interrupted"):
        st.warning(report.get("error", "Analysis did not complete successfully."))
    for file in (folder / "analysis-manifest.json", folder / "experimental_design" / "design.tsv",
                 folder / "experimental_design" / "run_metadata.tsv", folder / "experimental_design" / "contrast.tsv"):
        if file.is_file():
            st.download_button("Download " + file.name, file.read_bytes(), file_name=file.name,
                               key=f"tdp-artifact-{folder}-{file.name}")
    st.code(str(folder), language=None)
    with st.expander("Analysis manifest"):
        st.json(report)
