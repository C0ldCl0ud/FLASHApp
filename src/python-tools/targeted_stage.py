"""Execute one independently reported TDP processing stage."""
import json
from pathlib import Path
import sys

DEFAULTS = [{"key": k, "value": ""} for k in ("job", "out", "stage")]


def main(params):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "targeted_backend"))
    from tdp_ms1_workflow import effective_settings, input_rows, validate_contrasts, write_design, fingerprint, write_json
    from tdp_logging import start_run_logging
    job = json.loads(Path(params["job"]).read_text())
    out = Path(params["out"])
    s = effective_settings(job["settings"])
    rows = input_rows(job["plan"])
    contrasts = job["plan"]["contrasts"]
    validate_contrasts(contrasts, rows)
    cache = Path(job["cache_dir"])
    experiment, deconv, alignment = (out / n for n in ("experimental_design", "deconv", "alignment"))
    abundance = out / "differential_abundance" if contrasts else None
    stage = params["stage"]
    sequence = ["prepare", "deconvolve", "consensus"] + (["statistics"] if contrasts else []) + ["inclusion"]
    if stage not in sequence:
        raise ValueError(f"Unknown or ineligible stage: {stage}")
    manifest_path = out / "analysis-manifest.json"
    if stage == "prepare":
        if manifest_path.exists():
            raise FileExistsError(manifest_path)
        manifest = {"schema_version": 1, "experiment_id": job["experiment_id"], "state": "running",
                    "settings": s, "plan": job["plan"], "stages": []}
    else:
        manifest = json.loads(manifest_path.read_text())
        if manifest["state"] != "running" or manifest["settings"] != s or manifest["plan"] != job["plan"]:
            raise ValueError("Analysis configuration or state changed between stages")
        if [x["stage"] for x in manifest["stages"] if x["state"] == "complete"] != sequence[:sequence.index(stage)]:
            raise ValueError("Stage prerequisites not complete")
    entry = {"stage": stage, "state": "running"}
    manifest["stages"].append(entry)
    write_json(manifest_path, manifest)
    try:
        snapshot = out / "input-fingerprints.json"
        current = {str(r[0]): fingerprint(r[0]) for r in rows}
        if stage == "prepare":
            if any(not v["size"] for v in current.values()):
                raise ValueError("Empty acquisition")
            snapshot.write_text(json.dumps(current))
        elif json.loads(snapshot.read_text()) != current:
            raise RuntimeError("Acquisition changed during analysis")
        with start_run_logging(stage, cwd=out) as log:
            if stage == "prepare":
                from tdp_quick_inspect.processing import ensure_indexed_mzml
                converted = [ensure_indexed_mzml(r[0], cache, s["fileconverter-executable"], False, log) for r in rows]
                write_design(rows, converted, contrasts, experiment)
            elif stage == "deconvolve":
                from tdp_flashdeconv.workflow import deconvolve
                for source, *_ in rows:
                    deconvolve(source, deconv, cache, log, fileconverter=s["fileconverter-executable"],
                        peakpicker=s["peakpicker-executable"], flashdeconv=s["flashdeconv-executable"],
                        faims_mode=s["faims-mode"], ionmobilitybinning=s["ionmobilitybinning-executable"],
                        filefilter=s["filefilter-executable"], min_mass=s["min-mass-da"] or None,
                        min_charge=s["min-charge"] or None,
                        rt_min=s["rt-min-minutes"] if s["rt-filter-enabled"] else None,
                        rt_max=s["rt-max-minutes"] if s["rt-filter-enabled"] else None)
                from tdp_feature_alignment.io import load_inputs
                from tdp_experiment_design import read_experiment, write_experiment
                groups = load_inputs(experiment, deconv)
                manifest["cv_coverage"] = {cv: [r.sample_id for r in runs] for cv, runs in groups.items()}
                observed = {source.stem: [] for source, *_ in rows}
                for runs in groups.values():
                    for run in runs:
                        if run.cv_volts:
                            observed[run.run_id].append(float(run.cv_volts))
                ready = read_experiment(experiment)
                for row in ready.run_rows:
                    row["faims_cv_volts"] = json.dumps(sorted(set(observed[row["run_id"]])))
                write_experiment(ready, experiment, force=True)
            elif stage == "consensus":
                from tdp_feature_alignment.workflow import align_experiment
                manifest["alignment_summary"] = align_experiment(experiment, deconv, alignment, log,
                    consensus_detector=s["consensus-executable"], rt_alignment=s["rt-alignment"],
                    coverage_mode=s["coverage-mode"], min_run_fraction=s["min-run-fraction"],
                    mbr_fdr=s["mbr-fdr"], threads=s["consensus-threads"])
            elif stage == "statistics":
                if contrasts:
                    from tdp_differential_abundance.workflow import analyze_alignment
                    manifest["contrast_summary"] = analyze_alignment(experiment, alignment, abundance, log, contrasts_path=experiment / "contrast.tsv",
                        q_threshold=s["q-threshold"], abs_log2fc_threshold=s["abs-log2fc-threshold"], skip_ineligible_cv=True, mbr_policy=s["mbr-policy"])
            elif stage == "inclusion":
                from tdp_inclusion_list.selection import generate
                manifest["inclusion_summary"] = generate(experiment, alignment, abundance, out / "inclusion_list", log,
                    min_qscore=s["min-qscore"], top_fraction=s["top-fraction"], rt_margin_seconds=s["rt-margin-seconds"],
                    reason_priorities={"quality": s["priority-quality"], "diff_abundance": s["priority-diff-abundance"],
                        "conditional": s["priority-conditional"]}, flexible=True)
            else:
                raise ValueError(f"Unknown stage: {stage}")
        if {str(r[0]): fingerprint(r[0]) for r in rows} != current:
            raise RuntimeError("Acquisition changed during stage")
        entry["state"] = "complete"
        if stage == "inclusion":
            manifest["state"] = "complete"
    except BaseException as exc:
        entry.update(state="failed", error=str(exc))
        manifest.update(state="failed", error=str(exc))
        raise
    finally:
        write_json(manifest_path, manifest)


if __name__ == "__main__":
    main(json.loads(Path(sys.argv[1]).read_text()))
