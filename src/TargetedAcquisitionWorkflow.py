"""Two-phase targeted experiment on the FLASHApp workflow lifecycle."""
import json
from pathlib import Path
import uuid
import streamlit as st
from src.workflow.WorkflowManager import WorkflowManager
from src.workflow.ExperimentalDesign import load_design
from src.targeted_acquisition.instrument import InstrumentAcquisition

SCIENTIFIC_KEYS = ("min-mass-da","min-charge","min-qscore","top-fraction",
    "rt-margin-seconds","q-threshold","abs-log2fc-threshold","faims-mode",
    "min-run-fraction","mbr-fdr","mbr-policy","consensus-threads",
    "rt-filter-enabled","rt-min-minutes","rt-max-minutes",
    "priority-quality","priority-diff-abundance","priority-conditional",
    "fileconverter-executable","filefilter-executable","ionmobilitybinning-executable",
    "peakpicker-executable","flashdeconv-executable","consensus-executable")


class TargetedAcquisitionWorkflow(WorkflowManager, InstrumentAcquisition):
    multi_run = True
    configure_page = Path("content/TargetedAcquisition/Configure.py")
    run_page = Path("content/TargetedAcquisition/Run.py")
    results_page = Path("content/TargetedAcquisition/Results.py")
    export_page = Path("content/TargetedAcquisition/Download.py")

    def __init__(self):
        super().__init__("Targeted acquisition", st.session_state["workspace"])

    def current_mode(self):
        return st.session_state.get(self.parameter_manager.param_prefix + "acquisition-mode",
                                    self.params.get("acquisition-mode", "simulation"))

    def analysis_section(self):
        # A reviewed phase-II request is a one-shot launch, not a new MS1 configuration.
        prefix = self.parameter_manager.param_prefix
        if self.params.get("targeted-ms2-request"):
            st.session_state[prefix + "targeted-ms2-request"] = None
            self.parameter_manager.save_parameters()
        with st.container(border=True):
            st.markdown("##### 1 · Acquisition mode and samples")
            self.ui.input_widget("acquisition-mode", "simulation", "MS1 acquisition mode",
                widget_type="selectbox", options=["instrument", "simulation"], reactive=True)
            if self.current_mode() == "simulation":
                self.ui.select_input_file("mzML-files", name="Recorded MS1 files", multiple=True,
                    reactive=True, upload=dict(file_types=["raw", "mzML"], suggest_folders=True))
            self.sample_table()
            self.ui.input_widget("tdp-contrasts", "", "Contrasts (condition A,condition B; one per line)",
                widget_type="textarea")

    def sample_table(self):
        """One design editor for recorded and planned MS1 acquisitions."""
        import pandas as pd
        from src.workflow.StreamlitUI import editor_table
        from src.targeted_acquisition.sample_design import COLUMNS, normalize_rows, align_recorded_rows
        mode = self.current_mode()
        prefix = self.parameter_manager.param_prefix
        param_key = prefix + mode + "-samples"
        stored = st.session_state.get(param_key, self.params.get(mode + "-samples", []))
        rows = normalize_rows(stored)
        if mode == "simulation":
            selected = st.session_state.get(prefix + "mzML-files", self.params.get("mzML-files", [])) or []
            if isinstance(selected, str):
                selected = [selected]
            # An empty selection is valid while configuring a new experiment.
            paths = [str(p) for p in self.file_manager.get_files(selected)] if selected else []
            # Import previous native design assignments for existing workspaces.
            legacy = load_design(self.workflow_dir, paths).to_dict("records") if paths else []
            rows = align_recorded_rows(rows, paths, legacy)
        table = pd.DataFrame(rows, columns=COLUMNS).astype(
            {"file": "string", "condition": "string", "replicate": "Int64", "sample_id": "string"})
        editor_key = "_targeted-design-" + prefix + mode
        # A selection change must reset the editor's positional edit buffer.
        if mode == "simulation":
            import hashlib
            editor_key += "-" + hashlib.sha256(json.dumps(paths).encode()).hexdigest()[:16]
        base = editor_table(st.session_state, editor_key, table)
        st.markdown("**Experimental design**")
        st.caption("One row per biological sample. Replicate numbers are within each condition. "
                   "Sample ID defaults to the filename stem.")
        if mode == "instrument":
            st.caption("Add or remove rows for future RAW files; names must be fresh.")
        else:
            st.caption("Rows follow the selected recorded files. Change the file selection above to add or remove rows.")
        edited = st.data_editor(base, key=editor_key,
            num_rows="dynamic" if mode == "instrument" else "fixed",
            disabled=["file"] if mode == "simulation" else [],
            hide_index=True, column_config={
                "file": st.column_config.TextColumn("MS1 file / RAW name"),
                "condition": st.column_config.TextColumn("Condition"),
                "replicate": st.column_config.NumberColumn("Biological replicate", min_value=1, step=1),
                "sample_id": st.column_config.TextColumn("Sample ID (optional)"),
            })
        st.session_state[param_key] = normalize_rows(edited.astype(object).where(edited.notna(), None).to_dict("records"))
        self.parameter_manager.save_parameters()

    def configure(self):
        def text(key, name, default=""):
            self.ui.input_widget(key, default, name, widget_type="text")
        def number(key, default, label, maximum=None, step=None):
            low = 0 if isinstance(default, int) else 0.0
            self.ui.input_widget(key, default, label, min_value=low, max_value=maximum,
                step_size=step or (1 if isinstance(default, int) else .01))
        def choice(key, default, label, options):
            self.ui.input_widget(key, default, label, widget_type="selectbox", options=options)
        with st.expander("2 · Initial MS1 acquisition", expanded=True):
            if self.current_mode() == "simulation":
                from src.targeted_acquisition.runtime import bundled_simulator
                text("simulator-executable", "Flash.Simulator.exe path", bundled_simulator())
                text("simulation-method", "Untargeted FLASHIda method JSON")
                text("simulation-output-root", "Shared Windows replay output folder")
                import os
                if os.name != "nt":
                    text("wsl-environment", "WSL replay Conda environment", "openms-experiments")
                else:
                    st.caption("Replay uses the installed FLASHApp Python environment and configured native tools.")
                choice("faims-replay-mode", "recorded-cv", "FAIMS replay mode", ["recorded-cv","native-cycle"])
            else:
                text("executable", "Instrument Flash.exe path")
                text("raw-files", "Instrument RAW output folder")
                text("instrument-ms1-method", "Untargeted MS1 method JSON")
                st.caption("Arm the FLASHApp watcher before starting the matching Xcalibur sequence.")
        with st.expander("3 · FAIMS preprocessing and FLASHDeconv", expanded=True):
            choice("faims-mode", "auto", "FAIMS mode", ["auto","require"])
            self.ui.input_widget("rt-filter-enabled", False, "Filter RT window", widget_type="checkbox")
            number("rt-min-minutes", 5.0, "Minimum RT (minutes)", step=.5)
            number("rt-max-minutes", 30.0, "Maximum RT (minutes)", step=.5)
            number("min-mass-da", 0.0, "Minimum mass (Da)")
            number("min-charge", 0, "Minimum charge")
            with st.expander("Preprocessing executable paths"):
                for key, default in [("fileconverter","FileConverter"),("filefilter","FileFilter"),
                    ("ionmobilitybinning","IonMobilityBinning"),("peakpicker","PeakPickerHiRes"),("flashdeconv","FLASHDeconv")]:
                    text(key+"-executable", default+" executable", default)
        with st.expander("4 · Native consensus and quantification", expanded=True):
            number("min-run-fraction", .25, "Minimum direct run fraction", 1.0)
            self.ui.input_widget("mbr-fdr", .01, "Native MBR FDR (-1 disables MBR)",
                min_value=-1.0, max_value=1.0, step_size=.01)
            number("consensus-threads", 1, "Consensus threads")
            text("consensus-executable", "FLASHQuantConsensus executable", "FLASHQuantConsensus")
        with st.expander("5 · Differential abundance", expanded=True):
            choice("mbr-policy", "direct-only", "Statistical MBR policy", ["direct-only","include-mbr"])
            number("q-threshold", .05, "Adjusted p-value threshold", 1.0)
            number("abs-log2fc-threshold", .58, "Absolute log2 fold-change threshold")
        with st.expander("6 · Inclusion list selection", expanded=True):
            number("min-qscore", .8, "Minimum median Qscore2D", 1.0)
            number("top-fraction", .5, "Top abundance fraction", 1.0)
            number("rt-margin-seconds", 30.0, "RT margin (seconds)")
            for reason in ("quality","diff-abundance","conditional"):
                number("priority-"+reason, 2, "Priority: "+reason)
        with st.expander("7 · Sample-specific targeted MS2", expanded=True):
            choice("ms2-conditional", "detected_condition", "Conditional targets",
                ["detected_condition","detected_sample","all_measured"])
            choice("ms2-differential", "both_conditions", "Differential targets",
                ["both_conditions","higher_condition","all_measured"])
            choice("ms2-quality", "all_measured", "Quality targets", ["all_measured","detected_sample"])
            choice("ms2-rt", "master", "RT scheduling", ["master","sample_apex"])
            self.ui.input_widget("ms2-strict", True, "Strict inclusion", widget_type="checkbox")
            text("ms2-method", "Targeted MS2 method template JSON")
            st.caption("Prepare a reviewable queue after analysis. Real MS2 requires a fresh Xcalibur sequence and operator approval.")
        with st.expander("Runtime diagnostics"):
            if st.button("Check native runtime"):
                from src.targeted_acquisition.runtime import check_runtime
                prefix = self.parameter_manager.param_prefix
                settings = {**self.params, **{k[len(prefix):]:v for k,v in st.session_state.items() if k.startswith(prefix)}}
                findings = check_runtime(settings, simulation=self.current_mode()=="simulation", simulator=settings.get("simulator-executable",""))
                st.dataframe(findings, hide_index=True)
                st.caption("Startup checks do not prove native ABI or physical instrument compatibility.")

    def input_problems(self):
        if self._is_online_mode():
            return "Targeted acquisition requires local FLASHApp on the acquisition PC."
        base_problem = super().input_problems()
        if base_problem:
            return base_problem
        from src.targeted_acquisition.orchestrator import plan_from_workflow
        from types import SimpleNamespace
        params = self.parameter_manager.get_parameters_from_json()
        if params.get('targeted-ms2-request'):
            try:
                from src.targeted_acquisition.phase2 import reviewed_request
                reviewed_request(self.workflow_dir, params['targeted-ms2-request'])
                return ''
            except (ValueError, OSError, KeyError) as exc:
                return str(exc)
        try:
            plan_from_workflow(SimpleNamespace(params=params, file_manager=self.file_manager))
        except (ValueError, OSError, KeyError, TypeError) as exc:
            return str(exc)
        return ''

    def _new_run(self):
        # The approved request belongs to exactly one immutable run snapshot.
        super()._new_run()
        stored = self.parameter_manager.read_parameters_strict()
        if stored.pop("targeted-ms2-request", None) is not None:
            self.parameter_manager.write_parameters(stored)
            st.session_state.pop(self.parameter_manager.param_prefix+"targeted-ms2-request", None)

    def _stop_local_workflow(self, *, queued=False) -> bool:
        if queued:
            return super()._stop_local_workflow(queued=True)
        from src.targeted_acquisition.lifecycle import stop_acquisition_workflow
        return stop_acquisition_workflow(self)

    def execution(self) -> bool:
        from src.targeted_acquisition.orchestrator import execute_experiment
        try:
            if self.params.get('targeted-ms2-request'):
                from src.targeted_acquisition.phase2 import execute_phase2
                return execute_phase2(self, self.params['targeted-ms2-request'])
            return execute_experiment(self)
        except Exception as exc:
            self.logger.log(f"ERROR: {exc}")
            return False

    def results(self):
        import pandas as pd
        from src.targeted_acquisition.results import render_ms2
        phase2 = Path(self.results_dir) / "ms2-result.json"
        if phase2.is_file():
            st.subheader("Targeted MS2 acquisition")
            st.json(json.loads(phase2.read_text()))
            return
        for root in sorted(Path(self.results_dir).glob("targeted-*"), reverse=True):
            if not (root / "complete").exists():
                continue
            st.subheader("Experiment results")
            for path in sorted((root / "inclusion_list").rglob("*.tsv")):
                with st.expander(path.name):
                    st.dataframe(pd.read_csv(path, sep="\t"))
            for path in sorted((root / "comparisons").glob("*/comparison_summary.json")):
                with st.expander("Online IDA comparison"):
                    st.json(json.loads(path.read_text()))
            render_ms2(self, root)
