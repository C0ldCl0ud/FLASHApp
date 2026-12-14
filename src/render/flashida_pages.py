"""Shared presentation helpers for the FLASHIda lifecycle pages."""
from pathlib import Path
import streamlit as st

from src import flashida_tdp as tdp
from src.flashida_controller import read_progress, ready_for_analysis, STATE_FILE


def page_session():
    # Lazy import keeps the read-only UI helpers testable without native tools.
    from src.Workflow import IdaWorkflow, FlashidaSimulationWorkflow, TDPAnalysisWorkflow, TargetedMS2Workflow
    from src.flashida_acquisition import AcquisitionSession
    return AcquisitionSession(IdaWorkflow(), FlashidaSimulationWorkflow(),
                              TDPAnalysisWorkflow(), TargetedMS2Workflow())


def activity(session):
    states = {name: wf.get_workflow_status()["running"] for name, wf in session.backends.items()}
    states["analysis"] = session.analysis.get_workflow_status()["running"]
    states["targeted"] = session.targeted.get_workflow_status()["running"]
    return states


def active_source(session, states):
    if states["analysis"]:
        request = tdp.read_json(Path(session.analysis.workflow_dir) / tdp.REQUEST_FILE)
        return request.get("record", {}).get("source", "instrument")
    if states["targeted"]:
        return "instrument"
    return next((name for name in session.backends if states[name]), None)


def experiment_records(backends):
    """Read current and archived records from BOTH backends, without migration."""
    records = {}
    for source, wf in backends.items():
        root = Path(wf.workflow_dir)
        for file in [root / STATE_FILE, *sorted((root / "experiment-history").glob("*.json"))]:
            record = tdp.read_json(file)
            if (record.get("source") == source and record.get("experiment_id")
                    and isinstance(record.get("runs"), dict) and isinstance(record.get("plan"), dict)):
                records.setdefault((source, record["experiment_id"]), record)
    return sorted(records.values(), key=lambda r: r.get("started", ""), reverse=True)


def choose_experiment(session, key, *, completed_only=False):
    records = experiment_records(session.backends)
    if completed_only:
        records = [r for r in records if ready_for_analysis(r)]
    if not records:
        st.info("No eligible saved experiments yet.")
        return None
    ids = {f"{r['source']}:{r['experiment_id']}": r for r in records}
    def label(k):
        r = ids[k]
        return (f"{r['source'].title()} · {r['experiment_id'][:8]} · "
                f"{len(r['runs'])} acquisitions · {r.get('started', '')[:19]} · {r.get('state', '')}")
    selected = st.selectbox("Experiment", list(ids), format_func=label, key=key)
    return ids[selected]


def render_record(record):
    if not record:
        st.caption("No experiment recorded for this acquisition source.")
        return
    states = record["runs"]
    complete = sum(r.get("state") == "complete" for r in states.values())
    st.progress(complete / max(len(states), 1), text=f"{complete}/{len(states)} acquisitions complete")
    st.caption(f"{record['source'].title()} · {record['experiment_id'][:8]} · "
               f"{record.get('state', '').replace('_', ' ')}")
    from src.flashida_controller import acquisition_id
    rows = []
    for row in record["plan"]["runs"]:
        run = states.get(acquisition_id(row["file_path"]), {})
        rows.append({"Acquisition": Path(row["file_path"]).name, "Sample": row.get("sample_id", ""),
                     "Condition": row.get("condition", ""), "Replicate": row.get("biological_replicate", ""),
                     "State": run.get("state", "")})
    st.dataframe(rows, hide_index=True, width="stretch")
    if record.get("error"):
        st.error(record["error"])
    if ready_for_analysis(record):
        st.success("All planned MS1 acquisitions completed.")
    elif record.get("state") == "ms1_complete" and not record.get("full_replay"):
        st.info("Scan-limited replay: full experiment analysis is not enabled.")
    with st.expander("Experiment snapshot"):
        st.json(record)


def render_log(wf):
    try:
        log = (Path(wf.workflow_dir) / "logs" / "minimal.log").read_text(encoding="utf-8", errors="replace")
    except OSError:
        return
    with st.expander("Execution log"):
        st.code("\n".join(log.splitlines()[-100:]), language=None)


def current_analysis(session, source, record, states):
    root = Path(session.backends[source].workflow_dir)
    owner = session.analysis if states["analysis"] else session.backends[source]
    pointer = tdp.read_json(Path(owner.workflow_dir) / "active-analysis.json")
    folders = tdp.analysis_dirs(root, record["experiment_id"])
    if not folders:
        return None, {}
    active = Path(pointer["folder"]).resolve() if pointer.get("folder") else None
    is_active = pointer.get("experiment_id") == record["experiment_id"] and active in folders and (
        states["analysis"] or states[source])
    folder = active if is_active else folders[0]
    return folder, tdp.analysis_status(folder, running=is_active)



def render_replay_progress(wf, record, running):
    """Live per-file counters without historical selectors or bulk downloads."""
    import json
    from src import flashida_simulation as replay
    from src.flashida_controller import acquisition_id
    by_id = {}
    for key, row in record["runs"].items():
        if row.get("directory"):
            by_id[key] = Path(row["directory"])
    if running and record.get("state") == "acquiring_ms1":
        try:
            folders = replay.list_runs(wf.workflow_dir, wf.parameter_manager.get_parameters_from_json())
            for folder in folders:
                meta = replay.read_run(folder)
                if meta.get("experiment_id") == record["experiment_id"] and meta.get("source"):
                    by_id.setdefault(acquisition_id(meta["source"]), folder)
        except (OSError, ValueError):
            pass
    table = []
    for row in record["plan"]["runs"]:
        folder = by_id.get(acquisition_id(row["file_path"]))
        if folder is None:
            continue
        def read(name):
            raw = replay.read_display_bytes(folder / name)
            try:
                value = json.loads(raw.decode("utf-8-sig")) if raw is not None else {}
                return value if isinstance(value, dict) else {}
            except (ValueError, UnicodeError):
                return {}
        status, plan, meta = read("consumer_status.json"), read("replay-plan.json"), read("simulation.json")
        table.append({"Sample": row.get("sample_id") or Path(row["file_path"]).name,
                      "Replay state": meta.get("state", ""),
                      "MS1 processed": status.get("last_completed_sequence"),
                      "MS1 planned": plan.get("scan_count"),
                      "MS2 requests": meta.get("ms2_requests_unfulfilled")})
    if table:
        st.dataframe(table, hide_index=True, width="stretch")


@st.fragment(run_every="2s")
def render_current(session, source, previous):
    states = activity(session)
    if states != previous:
        st.rerun()
    st.header("Current experiment")
    if states["targeted"]:
        st.info("Targeted MS2 acquisition is active. Open Targeted MS2 for live controls.")
        st.page_link("content/FLASHIda/FLASHIdaTargetedMS2.py", label="Open targeted MS2")
        return
    wf = session.backends[source]
    record = read_progress(wf.workflow_dir, running=states[source])
    if states["analysis"]:
        request = tdp.read_json(Path(session.analysis.workflow_dir) / tdp.REQUEST_FILE)
        record = request.get("record") or record
    render_record(record)
    if record and source == "simulation":
        render_replay_progress(wf, record, states[source])
    if record and ready_for_analysis(record):
        folder, report = current_analysis(session, source, record, states)
        if folder:
            state = report.get("state", "unknown")
            st.subheader("Scientific analysis")
            st.caption(f"{folder.name} · {state}")
            if report.get("stages"):
                st.dataframe(report["stages"], hide_index=True, width="stretch")
            if state == "complete":
                st.success(f"Analysis completed · {report.get('inclusion_summary', {}).get('total_targets', 0)} targets")
            elif state in ("failed", "cancelled", "interrupted"):
                st.warning(report.get("error", "Analysis did not complete. MS1 acquisition is preserved."))
    if states["analysis"] or states[source]:
        if source == "instrument":
            st.caption("Stopping FLASHApp does not stop Xcalibur or the physical instrument.")
        if st.button("Stop workflow", key="flashida-current-stop"):
            try:
                if states["analysis"]:
                    session.stop_analysis()
                else:
                    session.stop(source)
            except (OSError, ValueError) as exc:
                st.error(str(exc))
            else:
                st.rerun()
    st.page_link("content/FLASHIda/FLASHIdaResults.py", label="Open experiment results")
    render_log(session.analysis if states["analysis"] else wf)


def experiment_zip(root, record):
    """Export experiment-owned artifacts only, never input data or shared caches."""
    import io
    import json
    import zipfile

    buffer = io.BytesIO()
    allowed = {".json", ".tsv", ".csv", ".log", ".txt", ".ini", ".xml", ".png", ".svg", ".pdf"}
    with zipfile.ZipFile(buffer, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        archive.writestr("experiment-state.json", json.dumps(record, indent=2))
        def add_tree(folder, prefix):
            folder = Path(folder)
            if not folder.is_dir():
                return
            for file in sorted(folder.rglob("*")):
                relative = file.relative_to(folder)
                if any(part.lower() in {"cache", ".cache", "scans", "share", "bin"} for part in relative.parts):
                    continue
                if any(p.is_symlink() for p in (file, *file.parents) if p != folder and folder in p.parents):
                    continue
                if file.is_file() and file.suffix.lower() in allowed:
                    archive.write(file, (Path(prefix) / relative).as_posix())
        for index, run in enumerate(record["runs"].values(), 1):
            for field, kind in (("directory", "simulation"), ("native_log_directory", "native_logs")):
                if run.get(field):
                    add_tree(run[field], f"{kind}/run_{index:03d}")
        for folder in tdp.analysis_dirs(root, record["experiment_id"]):
            add_tree(folder, f"analysis/{folder.name}")
    return buffer.getvalue()


def render_experiment_download(root, record, busy):
    """Prepare on demand rather than compressing on every page refresh."""
    key = "experiment-zip-" + record["experiment_id"]
    st.caption("Export all saved acquisition and analysis attempts for this experiment, "
               "including comparisons and parameter snapshots. RAW/mzML and caches are excluded.")
    if st.button("Prepare all results ZIP", key=key, disabled=busy):
        try:
            with st.spinner("Compressing experiment results..."):
                data = experiment_zip(root, record)
        except (OSError, ValueError) as exc:
            st.error(f"Could not export experiment: {exc}")
        else:
            st.download_button("Download all experiment results (.zip)", data=data,
                               file_name=f"flashida-{record['experiment_id'][:8]}-results.zip",
                               mime="application/zip", key=key + "-download", on_click="ignore")
