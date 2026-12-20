"""Execute one independently reported TDP processing stage."""
import json
from pathlib import Path
import sys

DEFAULTS = [{"key": k, "value": ""} for k in ("job", "out", "stage")]


def main(params):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "targeted_backend"))
    from tdp_ms1_workflow import effective_settings, input_rows, validate_contrasts, write_design, fingerprint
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
                    min_charge=s["min-charge"] or None)
        elif stage == "consensus":
            from tdp_feature_alignment.workflow import align_experiment
            align_experiment(experiment, deconv, alignment, log, consensus_detector=s["consensus-executable"])
        elif stage == "statistics":
            if contrasts:
                from tdp_differential_abundance.workflow import analyze_alignment
                analyze_alignment(experiment, alignment, abundance, log, contrasts_path=experiment / "contrast.tsv",
                    q_threshold=s["q-threshold"], abs_log2fc_threshold=s["abs-log2fc-threshold"], skip_ineligible_cv=True)
        elif stage == "inclusion":
            from tdp_inclusion_list.selection import generate
            generate(experiment, alignment, abundance, out / "inclusion_list", log,
                min_qscore=s["min-qscore"], top_fraction=s["top-fraction"], rt_margin_seconds=s["rt-margin-seconds"],
                reason_priorities={"quality": s["priority-quality"], "diff_abundance": s["priority-diff-abundance"],
                    "conditional": s["priority-conditional"]}, flexible=True)
        else:
            raise ValueError(f"Unknown stage: {stage}")
    if {str(r[0]): fingerprint(r[0]) for r in rows} != current:
        raise RuntimeError("Acquisition changed during stage")


if __name__ == "__main__":
    main(json.loads(Path(sys.argv[1]).read_text()))
