"""Targeted MS1 analysis using the FLASHApp workflow lifecycle."""
import json
from pathlib import Path
import uuid
import streamlit as st
from src.workflow.WorkflowManager import WorkflowManager
from src.workflow.ExperimentalDesign import load_design


class TargetedAcquisitionWorkflow(WorkflowManager):
    configure_page = Path("content/TargetedAcquisition/Configure.py")
    run_page = Path("content/TargetedAcquisition/Run.py")
    results_page = Path("content/TargetedAcquisition/Results.py")
    export_page = Path("content/TargetedAcquisition/Download.py")

    def __init__(self):
        super().__init__("Targeted acquisition", st.session_state["workspace"])

    def analysis_section(self):
        with self.ui.analysis_box():
            self.ui.select_input_file("mzML-files", multiple=True, reactive=True,
                upload=dict(name="Completed MS1 acquisitions", file_types=["raw", "mzML"]))
            self.ui.analysis_summary("Generate CV-specific consensus and targeted MS2 inclusion lists.")

    @st.fragment
    def configure(self):
        self.ui.experimental_design("mzML-files", suggest=True)
        self.ui.input_widget("tdp-checkout", "", "Path to migrated thesis checkout")
        self.ui.input_widget("tdp-contrasts", "", "Contrasts (one condition A,condition B per line)", widget_type="textarea")
        for key, default, label in [
            ("min-mass-da", 0.0, "Minimum mass (Da)"),
            ("min-charge", 0, "Minimum charge"),
            ("min-qscore", 0.8, "Minimum Qscore2D"),
            ("top-fraction", 0.5, "Top abundance fraction"),
            ("rt-margin-seconds", 30.0, "RT margin (seconds)"),
            ("q-threshold", 0.05, "Adjusted p-value threshold"),
            ("abs-log2fc-threshold", 0.58, "Absolute log2 fold-change threshold"),
        ]:
            self.ui.input_widget(key, default, label, min_value=0)
        self.ui.input_widget("faims-mode", "auto", "FAIMS mode", widget_type="selectbox", options=["auto", "require"])

    def execution(self) -> bool:
        try:
            selected = self.params.get("mzML-files") or []
            if isinstance(selected, str):
                selected = [selected]
            paths = [str(Path(p).resolve()) for p in self.file_manager.get_files(selected)]
            if len(paths) < 2 or len({Path(p).name for p in paths}) != len(paths):
                raise ValueError("Select at least two uniquely named acquisitions")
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
            checkout = Path(self.params.get("tdp-checkout", "")).expanduser().resolve()
            if not (checkout / "tdp_ms1_workflow.py").is_file():
                raise ValueError("Configure the migrated thesis checkout")
            root = Path(self.results_dir).resolve() / ("targeted-" + uuid.uuid4().hex)
            root.mkdir(parents=True)
            job = root / "job.json"
            job.write_text(json.dumps(dict(experiment_id=root.name, plan=dict(runs=runs, contrasts=contrasts),
                settings={k: self.params[k] for k in ("min-mass-da","min-charge","min-qscore","top-fraction",
                    "rt-margin-seconds","q-threshold","abs-log2fc-threshold","faims-mode") if k in self.params},
                cache_dir=str(Path(self.workflow_dir).resolve() / "tdp-cache"))), encoding="utf-8")
            for stage in ("prepare", "deconvolve", "consensus", "statistics", "inclusion"):
                if not self.executor.run_python("targeted_stage", {"checkout": str(checkout), "job": str(job),
                        "out": str(root), "stage": stage}):
                    return False
            return True
        except Exception as exc:
            self.logger.log(f"ERROR: {exc}")
            return False

    @st.fragment
    def results(self):
        import pandas as pd
        for root in sorted(Path(self.results_dir).glob("targeted-*"), reverse=True):
            with st.expander(root.name):
                for path in sorted((root / "inclusion_list").rglob("*.tsv")):
                    st.caption(path.name)
                    st.dataframe(pd.read_csv(path, sep="\t"))
