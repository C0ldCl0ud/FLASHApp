from pathlib import Path

import streamlit as st

from src import flashida, flashida_experiment as design, flashida_method
from src.common.common import local_workspaces_dir, page_setup, save_params
from src.workflow._log_status import classify_log_outcome


params = page_setup()
if not flashida.available():
    st.info('FLASHIda is a developer feature of the desktop app.')
    st.stop()

from src.Workflow import IdaWorkflow, FlashidaSimulationWorkflow, TDPAnalysisWorkflow, TargetedMS2Workflow  # noqa: E402
from src.render import ida_runs  # noqa: E402
from src.render.flashida_design import render_design_editor  # noqa: E402
from src.render.flashida_progress import render_experiment_progress  # noqa: E402
from src.flashida_acquisition import AcquisitionSession  # noqa: E402
from src.render.flashida_tdp import render_settings, render_analysis_panel  # noqa: E402
from src import flashida_tdp as tdp  # noqa: E402

wf = IdaWorkflow()
sim_wf = FlashidaSimulationWorkflow()
analysis_wf = TDPAnalysisWorkflow()
targeted_wf = TargetedMS2Workflow()
acquisition = AcquisitionSession(wf, sim_wf, analysis_wf, targeted_wf)
targeted_running = targeted_wf.get_workflow_status()["running"]
analysis_running = analysis_wf.get_workflow_status()["running"]
running = wf.get_workflow_status()['running']
sim_running = sim_wf.get_workflow_status()['running']
wf_params = wf.parameter_manager.get_parameters_from_json()

st.title('FLASHIda acquisition')
st.caption('🛠️ Developer feature · choose an instrument run or offline MS1 simulation')
mode_key = 'flashida-acquisition-source'
if targeted_running:
    st.session_state[mode_key] = 'Instrument'
elif analysis_running:
    request = tdp.read_json(Path(analysis_wf.workflow_dir) / tdp.REQUEST_FILE)
    st.session_state[mode_key] = 'Simulation' if request.get('record', {}).get('source') == 'simulation' else 'Instrument'
elif running != sim_running:
    st.session_state[mode_key] = 'Simulation' if sim_running else 'Instrument'
elif mode_key not in st.session_state:
    st.session_state[mode_key] = 'Instrument'
mode = st.segmented_control(
    'Acquisition source', ['Instrument', 'Simulation'],
    key=mode_key, disabled=running or sim_running or analysis_running or targeted_running,
    help='Instrument watches a Thermo/Xcalibur sequence; Simulation replays precollected MS1-only RAW/mzML.'
)
if targeted_running:
    from src.render.flashida_ms2 import render_active_targeted
    render_active_targeted(targeted_wf, acquisition)
    save_params(params)
    st.stop()
render_settings(wf.workflow_dir.parent, sim_wf.parameter_manager.get_parameters_from_json(),
                running or sim_running or analysis_running)
selected_wf = sim_wf if mode == 'Simulation' else wf
selected_running = sim_running if mode == 'Simulation' else running
render_analysis_panel(selected_wf, analysis_wf, acquisition, mode.lower(),
                      selected_running, analysis_running)
if analysis_running:
    save_params(params)
    st.stop()
if mode == 'Simulation':
    from content.FLASHIda.FLASHIdaSimulation import render_simulation
    render_experiment_progress(sim_wf, sim_running)
    render_simulation(sim_wf, acquisition)
    save_params(params)
    st.stop()

st.caption('Instrument mode · runs on the instrument PC and watches incoming RAW files')
render_experiment_progress(wf, running)

configured = all(str(wf_params.get(k) or '').strip() for k in ('executable', 'raw-files', 'method-folder'))
with st.expander('Instrument PC', expanded=not configured and not running):
    if running:
        st.caption('Stop the acquisition to change these.')
        st.text_input('FLASHIda executable', str(wf_params.get('executable') or ''), disabled=True)
        st.text_input('Raw file folder', str(wf_params.get('raw-files') or ''), disabled=True)
        st.text_input('Method folder', str(wf_params.get('method-folder') or ''), disabled=True)
    else:
        wf.configure()
        wf.parameter_manager.save_parameters()
        wf_params = wf.parameter_manager.get_parameters_from_json()

raw_dir = str(wf_params.get('raw-files') or '').strip()
method_dir = str(wf_params.get('method-folder') or '').strip()

st.subheader('Runs')
st.caption('One row per acquisition: the name is the raw file name the sequence writes '
           '(without .raw). FLASHIda is started only for raw files named here, each with '
           'the method picked from the method folder.')


def start_bar() -> None:
    """Run analysis, or Stop while running. Drawn in the fragment of the runs
    table, so its checks follow every edit of the table without a page reload."""
    now_running = wf.get_workflow_status()['running']
    if now_running != running:
        # The acquisition started or ended since the page was drawn
        st.rerun()
    # Keep the instrument run queue authoritative. A fragment rerun after a
    # name/method edit also refreshes this projection before the start bar.
    plan = None
    saved = design.load_plan(wf.workflow_dir, filename=design.INSTRUMENT_PLAN_FILE)
    try:
        plan = design.instrument_plan(saved, flashida_method.load_runs(wf.workflow_dir), raw_dir)
    except ValueError as exc:
        st.caption(f'Experimental design: {exc}')
    else:
        render_design_editor(wf.workflow_dir, plan, running, instrument=True)
        st.caption('Design metadata is optional for existing instrument-only IDA runs. '
                   'Enable Managed MS1 experiment to use TDP analysis.')
    st.write('')
    with st.container(border=True):
        a, b = st.columns([5, 1.4], vertical_alignment='center')
        if running:
            status = flashida.read_status(wf.workflow_dir)
            started = status.get('started')
            a.markdown(
                (f"**Running since {ida_runs._when(started)[:5]}.** " if started else '**Running.** ')
                + 'The table shows acquisition status; TDP analysis progress is shown above.'
            )
            if b.button('⏹️ Stop workflow', use_container_width=True):
                try:
                    acquisition.stop('instrument')
                except (ValueError, OSError) as exc:
                    st.error(str(exc))
                else:
                    st.rerun()
        else:
            current = wf.parameter_manager.get_parameters_from_json()
            problems = ida_runs.start_problems(wf.workflow_dir, current)
            if current.get('managed-experiment') is True:
                if plan is None or plan != saved:
                    problems.append('Save the current instrument acquisition design first.')
                else:
                    try:
                        design.validated_plan(plan, check_files=False)
                    except ValueError as exc:
                        problems.append(str(exc))
            # A method that fails FLASHApp's check only warns: the bundled schema
            # may be older than the FLASHIda on this PC, so the user can override.
            warnings = ida_runs.method_warnings(wf.workflow_dir, str(current.get('method-folder') or ''))
            a.markdown(
                '\n'.join(f'- {p}' for p in problems + warnings) if problems or warnings else
                f"Watches `{str(current.get('raw-files') or '').strip()}` for the newest sequence "
                'and the raw files it writes, and starts FLASHIda for each run of the table.'
            )
            override = bool(warnings) and not problems
            if b.button('⚠️ Run anyway' if override else '🚀 Start acquisition',
                        type='secondary' if override else 'primary', use_container_width=True,
                        disabled=bool(problems),
                        help="Starts with the methods as they are, overriding FLASHApp's method check. "
                             'FLASHIda checks each method itself when its run starts.' if override else None):
                try:
                    acquisition.start('instrument')
                except (ValueError, OSError) as exc:
                    st.error(str(exc))
                else:
                    st.rerun()

ida_runs.runs_table(wf.workflow_dir, local_workspaces_dir(st.session_state.settings), raw_dir, running,
                    footer=start_bar, folder=method_dir)

log = Path(wf.workflow_dir, 'logs', 'minimal.log')
if log.exists():
    content = log.read_text(encoding='utf-8', errors='replace')
    lines = content.splitlines()
    # A start that ended at once (Stop was not pressed) says why, next to the button
    failed = not running and classify_log_outcome(content) == 'error'
    if failed:
        reason = next((l.strip() for l in reversed(lines)
                       if l.strip() and 'Workflow execution reported failure' not in l), '')
        reason = reason.removeprefix('ERROR:').strip()
        st.error(f'The last acquisition stopped: {reason}' if reason else
                 'The last acquisition stopped with an error, see the log.')
    with st.expander('Log', expanded=failed):
        st.code('\n'.join(lines[-200:]), language=None)

save_params(params)
