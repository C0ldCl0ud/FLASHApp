"""Targeted MS1 analysis using the FLASHApp workflow lifecycle."""
import json
from pathlib import Path
import uuid
import streamlit as st
from src.workflow.WorkflowManager import WorkflowManager
from src.workflow.ExperimentalDesign import load_design


class TargetedAcquisitionWorkflow(WorkflowManager):
    multi_run = True
    configure_page = Path("content/TargetedAcquisition/Configure.py")
    run_page = Path("content/TargetedAcquisition/Run.py")
    results_page = Path("content/TargetedAcquisition/Results.py")
    export_page = Path("content/TargetedAcquisition/Download.py")

    def __init__(self):
        super().__init__("Targeted acquisition", st.session_state["workspace"])

    def analysis_section(self):
        with st.container(border=True):
            st.markdown("##### Your analysis")
            self.ui.select_input_file("mzML-files", name="Completed MS1 acquisitions",
                multiple=True, reactive=True,
                upload=dict(file_types=["raw", "mzML"], suggest_folders=True))
            st.caption("Generate CV-specific consensus and targeted MS2 inclusion lists.")

    @st.fragment
    def configure(self):
        self.ui.experimental_design("mzML-files", suggest=True)
        self.ui.input_widget("tdp-contrasts", "", "Contrasts (one condition A,condition B per line)", widget_type="textarea")
        for key, default, label in [
            ("min-mass-da", 0.0, "Minimum mass (Da)"),
            ("min-charge", 0, "Minimum charge"),
            ("rt-margin-seconds", 30.0, "RT margin (seconds)"),
            ("abs-log2fc-threshold", 0.58, "Absolute log2 fold-change threshold"),
        ]:
            self.ui.input_widget(key, default, label, min_value=0 if isinstance(default, int) else 0.0,
                                 step_size=1 if isinstance(default, int) else .01)
        for key, default, label in [
            ("min-qscore", .8, "Minimum median Qscore2D"),
            ("top-fraction", .5, "Top abundance fraction"),
            ("q-threshold", .05, "Adjusted p-value threshold"),
            ("min-run-fraction", .25, "Minimum direct run fraction"),
        ]:
            self.ui.input_widget(key, default, label, min_value=0.0, max_value=1.0, step_size=.01)
        self.ui.input_widget("faims-mode", "auto", "FAIMS mode", widget_type="selectbox", options=["auto", "require"])
        self.ui.input_widget("mbr-fdr", .01, "Native MBR FDR (-1 disables MBR)",
                             min_value=-1.0, max_value=1.0, step_size=.01)
        self.ui.input_widget("mbr-policy", "direct-only", "Statistical MBR policy", widget_type="selectbox",
                             options=["direct-only", "include-mbr"])
        self.ui.input_widget("consensus-threads", 1, "Consensus threads", min_value=1)
        self.ui.input_widget("rt-filter-enabled", False, "Filter RT window", widget_type="checkbox")
        self.ui.input_widget("rt-min-minutes", 5.0, "Minimum RT (minutes)", min_value=0.0, step_size=.5)
        self.ui.input_widget("rt-max-minutes", 30.0, "Maximum RT (minutes)", min_value=0.0, step_size=.5)
        for reason in ("quality", "diff-abundance", "conditional"):
            self.ui.input_widget("priority-" + reason, 2, "Priority: " + reason, min_value=0)
        with st.expander("Native executable paths"):
            for key, default in [("fileconverter", "FileConverter"), ("filefilter", "FileFilter"),
                                 ("ionmobilitybinning", "IonMobilityBinning"), ("peakpicker", "PeakPickerHiRes"),
                                 ("flashdeconv", "FLASHDeconv"), ("consensus", "FLASHQuantConsensus")]:
                self.ui.input_widget(key + "-executable", default, default + " executable", widget_type="text")

    def execution(self) -> bool:
        try:
            selected = self.params.get("mzML-files") or []
            if isinstance(selected, str):
                selected = [selected]
            paths = [str(Path(p).resolve()) for p in self.file_manager.get_files(selected)]
            if not paths or len({Path(p).stem.casefold() for p in paths}) != len(paths):
                raise ValueError("Select uniquely named acquisitions")
            design = load_design(self.workflow_dir, paths)
            runs = []
            seen = set()
            for path, row in zip(paths, design.to_dict("records"), strict=True):
                key = (row["condition"], row["replicate"])
                if not key[0] or key in seen or row["fraction"] != 1:
                    raise ValueError("Assign distinct biological samples; fractions and technical replicates are not supported")
                seen.add(key)
                index = len(runs) + 1
                runs.append(dict(file_path=path, sample_id=f"sample_{index}", condition=key[0], biological_replicate=index))
            contrasts = []
            for line in self.params.get("tdp-contrasts", "").splitlines():
                if line.strip():
                    a, b = [v.strip() for v in line.split(",")]
                    contrasts.append(dict(contrast_id=f"contrast_{len(contrasts)+1}", condition_a=a, condition_b=b))
            root = Path(self.results_dir).resolve() / ("targeted-" + uuid.uuid4().hex)
            root.mkdir(parents=True)
            job = root / "job.json"
            job.write_text(json.dumps(dict(experiment_id=root.name, plan=dict(runs=runs, contrasts=contrasts),
                settings={k: self.params[k] for k in ("min-mass-da","min-charge","min-qscore","top-fraction",
                    "rt-margin-seconds","q-threshold","abs-log2fc-threshold","faims-mode",
                    "min-run-fraction","mbr-fdr","mbr-policy","consensus-threads",
                    "rt-filter-enabled","rt-min-minutes","rt-max-minutes",
                    "priority-quality","priority-diff-abundance","priority-conditional",
                    "fileconverter-executable","filefilter-executable","ionmobilitybinning-executable",
                    "peakpicker-executable","flashdeconv-executable","consensus-executable") if k in self.params},
                cache_dir=str(Path(self.workflow_dir).resolve() / "tdp-cache"))), encoding="utf-8")
            stages = ["prepare", "deconvolve", "consensus"] + (["statistics"] if contrasts else []) + ["inclusion"]
            for stage in stages:
                if not self.executor.run_python("targeted_stage", {"job": str(job),
                        "out": str(root), "stage": stage}):
                    return False
            (root / "complete").touch()
            return True
        except Exception as exc:
            self.logger.log(f"ERROR: {exc}")
            return False

    @st.fragment
    def results(self):
        import pandas as pd
        for root in sorted(Path(self.results_dir).glob("targeted-*"), reverse=True):
            if not (root / "complete").exists():
                continue
            with st.expander(root.name):
                for path in sorted((root / "inclusion_list").rglob("*.tsv")):
                    st.caption(path.name)
                    st.dataframe(pd.read_csv(path, sep="\t"))
