"""CV-first orchestration using native FLASHQuantConsensus.

A CV is an acquisition dimension, not a biological sample. One consensus
run is executed for each CV observed in two or more MS1 acquisitions.
"""
from __future__ import annotations

import json
from pathlib import Path

from .io import load_inputs, load_features, write_tsv
from .native import execute_native, adapt_native, prepare_spectral_aliases, validate_native_options

from .matrix import export_consensus_matrix
from tdp_experiment_design import read_experiment


def align_experiment(experiment_dir: Path, results_root: Path, output_dir: Path, log,
                     *, rt_alignment: str = "native", min_qscore: float = 0.0,
                     consensus_detector: str = "FLASHQuantConsensus",
                     coverage_mode: str = "partial", min_run_fraction: float = 0.25,
                     mbr_fdr: float = 0.01, threads: int = 1) -> dict:
    """Generate individual native FLASHQuant consensus results per CV.

    Original feature files remain untouched. An output summary is published only
    after all eligible groups complete; no merging across CVs is possible.
    """
    validate_native_options(min_run_fraction, mbr_fdr, threads)
    if coverage_mode not in {"partial", "complete"}:
        raise ValueError("coverage_mode must be 'partial' or 'complete'")
    if rt_alignment != "native" or not 0 <= min_qscore <= 1:
        raise ValueError("Invalid RT alignment or quality threshold")
    groups = load_inputs(experiment_dir, results_root)
    for cv, runs in groups.items():
        if len({r.sample_id for r in runs}) != len(runs):
            raise ValueError(f"Technical replicates within CV {cv} require an explicit aggregation strategy.")
    design_rows = read_experiment(experiment_dir).design_rows
    study_samples = {}
    for item in design_rows:
        sample_id, condition = item["Sample"], item["MSstats_Condition"]
        if sample_id in study_samples and study_samples[sample_id] != condition:
            raise ValueError(f"Conflicting experimental-design condition for sample {sample_id}")
        study_samples[sample_id] = condition
    output_dir = output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    summary_file = output_dir / "summary.json"
    summary_file.unlink(missing_ok=True)
    summary = {"rt_alignment": rt_alignment, "coverage_mode": coverage_mode, "min_qscore": min_qscore,
               "min_run_fraction": 1.0 if coverage_mode == "complete" else min_run_fraction,
               "mbr_fdr": mbr_fdr, "threads": threads, "cv_groups": {}}
    for cv, runs in groups.items():
        folder = output_dir / cv
        folder.mkdir(parents=True, exist_ok=True)
        # Prevent stale results from a previous invocation being mistaken for a completed group.
        (folder / "summary.json").unlink(missing_ok=True)
        for name in ("consensus.tsv", "native_membership.tsv", "consensus_adapter.tsv", "native_execution.json", "native_execution.log"):
            (folder / name).unlink(missing_ok=True)
        for output_name in ("abundance_matrix.tsv", "feature_membership.tsv", "detection_patterns.tsv", "detection_summary.json", "native_member_provenance.tsv"):
            (folder / output_name).unlink(missing_ok=True)
        run_order = []
        original = {}
        features_by_run = {}
        fields_by_run = {}
        for run in runs:
            if run.run_id in original:
                raise ValueError(f"Duplicate run_id in CV {cv}: {run.run_id}")
            fields, features = load_features(run.features_path, min_qscore=min_qscore)
            fields_by_run[run.run_id] = fields
            features_by_run[run.run_id] = features
            original[run.run_id] = [f.rt_min for f in features]
            run_order.append({"run_id": run.run_id, "sample_id": run.sample_id,
                              "condition": run.condition, "biological_replicate": run.replicate,
                              "cv_group": cv, "cv_volts": run.cv_volts,
                              "features_path": str(run.features_path),
                              "retained_features": len(features)})
        write_tsv(folder / "run_order.tsv", list(run_order[0]), run_order)
        group_summary = {"runs": len(runs), "feature_counts": {k: len(v) for k,v in features_by_run.items()},
                         "status": "pending"}
        summary["cv_groups"][cv] = group_summary
        if len(runs) < 2:
            group_summary["status"] = "skipped_insufficient_runs"
            log.event("CV_SKIPPED", "CV group needs >=2 runs for consensus", cv_group=cv)
            continue
        if any(not features for features in features_by_run.values()):
            raise ValueError(f"CV {cv} has empty post-filter feature list; adjust --min-qscore")
        inputs = []
        spectra = []
        for run in runs:
            target = folder / "native_inputs" / f"{run.run_id}.tsv"
            fields = fields_by_run[run.run_id]
            write_tsv(target, fields, [f.source for f in features_by_run[run.run_id]])
            inputs.append(target)
            spectra.append(run.spectra_path)
        spectra = prepare_spectral_aliases(spectra, [r.run_id for r in runs], folder / "native_spectra")
        write_tsv(folder / "native_input_mapping.tsv",
                  ["run_index", "run_id", "original_features", "native_features", "original_spectrum", "native_spectrum"],
                  [{"run_index": i, "run_id": run.run_id, "original_features": str(run.features_path),
                    "native_features": str(inputs[i]), "original_spectrum": str(run.spectra_path),
                    "native_spectrum": str(spectra[i])} for i, run in enumerate(runs)])
        native = folder / "consensus.tsv"
        membership = folder / "native_membership.tsv"
        command = execute_native(spectra, inputs, native, membership, log,
                                 tool_name=consensus_detector, complete=coverage_mode == "complete",
                                 min_run_fraction=min_run_fraction, mbr_fdr=mbr_fdr, threads=threads)
        adapted = folder / "consensus_adapter.tsv"
        adapt_native(native, membership, inputs, adapted, runs, folder, spectra=spectra)
        report = export_consensus_matrix(adapted, folder / "run_order.tsv", folder,
                                         native_complete_only=(coverage_mode == "complete" or min_run_fraction == 1),
                                         expected_samples=study_samples)
        group_summary.update(status="complete",  consensus_output=str(native), command=command,
                             abundance_matrix=str(folder / "abundance_matrix.tsv"),
                             detection_summary=report)
        (folder / "summary.json").write_text(json.dumps(group_summary, indent=2), encoding="utf-8")
        log.event("CV_ALIGNMENT_COMPLETE", "Aligned and grouped CV-specific features", cv_group=cv,
                  runs=len(runs), consensus=str(native))
    summary_file.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary