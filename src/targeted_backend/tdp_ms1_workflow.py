"""Experiment-design-driven MS1 analysis; no dependence on FLASHApp.

Run with python -m tdp_ms1_workflow --job <json> --out <new directory>.
Native algorithms and provenance caches are reused unchanged.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
from pathlib import Path
import shutil
import signal
import threading
import time

DEFAULT_SETTINGS = {
    "faims-mode": "auto", "min-mass-da": 0.0, "min-charge": 0,
    "rt-filter-enabled": False, "rt-min-minutes": 5.0, "rt-max-minutes": 30.0,
    "rt-alignment": "native", "coverage-mode": "partial",
    "min-run-fraction": 0.25, "mbr-fdr": 0.01, "consensus-threads": 1,
    "mbr-policy": "direct-only",
    "q-threshold": 0.05, "abs-log2fc-threshold": 0.58,
    "min-qscore": 0.8, "top-fraction": 0.5, "rt-margin-seconds": 30.0,
    "priority-quality": 2, "priority-diff-abundance": 2, "priority-conditional": 2,
    "fileconverter-executable": "FileConverter", "filefilter-executable": "FileFilter",
    "ionmobilitybinning-executable": "IonMobilityBinning",
    "peakpicker-executable": "PeakPickerHiRes", "flashdeconv-executable": "FLASHDeconv",
    "consensus-executable": "FLASHQuantConsensus",
}


def effective_settings(params):
    s = dict(DEFAULT_SETTINGS, **{k: v for k, v in params.items() if k in DEFAULT_SETTINGS})
    for key, choices in {"faims-mode": {"auto", "require"},
                         "rt-alignment": {"native"},
                         "coverage-mode": {"partial"},
                         "mbr-policy": {"direct-only", "include-mbr"}}.items():
        if s[key] not in choices:
            raise ValueError(f"Invalid {key}: {s[key]}")
    from tdp_feature_alignment.native import validate_native_options
    validate_native_options(s["min-run-fraction"], s["mbr-fdr"], s["consensus-threads"])
    if type(s["rt-filter-enabled"]) is not bool:
        raise ValueError("RT filtering must be a boolean")
    for key in ("min-charge", "priority-quality", "priority-diff-abundance", "priority-conditional"):
        if type(s[key]) is not int or s[key] < 0:
            raise ValueError(f"{key} must be a nonnegative integer")
    for key in ("min-mass-da", "rt-min-minutes", "rt-max-minutes", "q-threshold",
                "abs-log2fc-threshold", "min-qscore", "top-fraction", "rt-margin-seconds"):
        if isinstance(s[key], bool) or not isinstance(s[key], (float, int)) or not math.isfinite(s[key]) or s[key] < 0:
            raise ValueError(f"{key} must be a finite nonnegative number")
    if not 0 < s["q-threshold"] <= 1 or not 0 < s["top-fraction"] <= 1 or not 0 <= s["min-qscore"] <= 1:
        raise ValueError("Invalid quality, significance or top-fraction threshold")
    if s["rt-filter-enabled"] and s["rt-min-minutes"] >= s["rt-max-minutes"]:
        raise ValueError("Minimum RT must be less than maximum RT")
    for key in DEFAULT_SETTINGS:
        if key.endswith("-executable") and (not isinstance(s[key], str) or not s[key].strip()):
            raise ValueError(f"Missing executable: {key}")
    return s


def write_json(path, value):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(path)


def input_rows(plan):
    runs = plan["runs"]
    if not runs:
        raise ValueError("At least one MS1 acquisition is required")
    seen, assignments, owners = set(), {}, {}
    rows = []
    for row in runs:
        source = Path(row["file_path"]).expanduser().resolve(strict=True)
        if not source.is_file() or source.suffix.lower() not in {".raw", ".mzml"}:
            raise ValueError(f"Not a RAW/mzML file: {source}")
        if source.stem.casefold() in seen:
            raise ValueError(f"Duplicate acquisition basename: {source.stem}")
        seen.add(source.stem.casefold())
        sample, condition, rep = (str(row[k]).strip() for k in ("sample_id", "condition", "biological_replicate"))
        if not sample or not condition or not rep.isdecimal() or int(rep) <= 0:
            raise ValueError(f"Incomplete biological assignment for {source}")
        rep = str(int(rep))
        if assignments.setdefault(sample, (condition, rep)) != (condition, rep) or owners.setdefault(rep, sample) != sample:
            raise ValueError("Conflicting sample/biological replicate assignments")
        rows.append((source, sample, condition, rep))
    return rows


def write_design(rows, converted, contrasts, destination):
    from tdp_experiment_design import DESIGN_COLUMNS, RUN_COLUMNS, Experiment, validate_experiment, write_experiment
    destination.mkdir(parents=True, exist_ok=True)
    def relative(p):
        try:
            return Path(os.path.relpath(p, destination)).as_posix()
        except ValueError:
            # Windows cannot express a relative path across drive letters.
            return Path(p).resolve().as_posix()
    design, metadata = [], []
    for index, ((source, sample, condition, rep), mzml) in enumerate(zip(rows, converted, strict=True), 1):
        mzml_path = relative(mzml)
        design.append(dict(zip(DESIGN_COLUMNS, (str(index), "1", mzml_path, "1", sample, condition, rep))))
        row = dict.fromkeys(RUN_COLUMNS, "")
        row.update(run_id=source.stem, sample_id=sample, acquisition_type="MS1_ONLY",
                   raw_path=relative(source) if source.suffix.lower() == ".raw" else "",
                   mzml_path=mzml_path, mzml_status="present")
        metadata.append(row)
    experiment = Experiment(design, metadata)
    report = validate_experiment(experiment, destination, mode="ready")
    if not report.valid:
        raise ValueError("; ".join(issue.message for issue in report.issues if issue.severity == "error"))
    write_experiment(experiment, destination)
    with (destination / "contrast.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=("contrast_id", "condition_a", "condition_b"),
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(contrasts)


def validate_contrasts(contrasts, rows):
    from collections import Counter
    counts = Counter(condition for _, condition in {sample: condition for _, sample, condition, _ in rows}.items())
    seen = set()
    for contrast in contrasts:
        cid, a, b = (contrast[k] for k in ("contrast_id", "condition_a", "condition_b"))
        if not cid or not all(c.isascii() and (c.isalnum() or c in "_-") for c in cid) or cid in seen:
            raise ValueError(f"Invalid or duplicate contrast ID: {cid}")
        if a == b or min(counts[a], counts[b]) < 2:
            raise ValueError(f"Contrast {cid} requires two biological samples in each distinct condition")
        seen.add(cid)


def fingerprint(path):
    stat = path.stat()
    return {"size": stat.st_size, "mtime_ns": stat.st_mtime_ns}


def run_job(job, out, log, *, check_cancel=lambda: None):
    """Run stages in a new directory, recording progress and failures."""
    out = Path(out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    report_path = out / "analysis-manifest.json"
    if report_path.exists():
        raise FileExistsError(f"Refusing to overwrite analysis: {out}")
    report = {"schema_version": 1, "experiment_id": job["experiment_id"], "state": "running",
              "stages": [], "plan": job["plan"], "settings": job["settings"]}
    def save():
        write_json(report_path, report)
    def stage(name, function):
        check_cancel()
        entry = {"stage": name, "state": "running"}
        report["stages"].append(entry)
        save()
        log.event("STAGE_STARTED", name)
        try:
            result = function()
            check_cancel()
        except BaseException as exc:
            entry.update(state="cancelled" if (out / "cancel-requested").exists() else "failed", error=str(exc))
            raise
        entry["state"] = "complete"
        save()
        return result
    save()
    try:
        s = effective_settings(job["settings"])
        report["settings"] = s
        rows = input_rows(job["plan"])
        contrasts = job["plan"]["contrasts"]
        validate_contrasts(contrasts, rows)
        cache = Path(job["cache_dir"]).expanduser().resolve()
        sources = [r[0] for r in rows]
        baseline = {str(p): fingerprint(p) for p in sources}
        if any(not x["size"] for x in baseline.values()):
            raise ValueError("An input acquisition is empty")
        if job.get("source") == "instrument":
            # A quiet file is a minimum safeguard, not a vendor-level closure check.
            for _ in range(3):
                time.sleep(2)
                check_cancel()
                if any(fingerprint(p) != baseline[str(p)] for p in sources):
                    raise RuntimeError("Instrument RAW file is still changing; retry analysis after acquisition closes")
        report["input_fingerprints"] = baseline
        # Resolve configured tools before costly processing. FileConverter is
        # required only for RAW; FileFilter only for an enabled RT window.
        tools = {}
        for key in (k for k in DEFAULT_SETTINGS if k.endswith("-executable")):
            if key == "fileconverter-executable" and not any(p.suffix.lower() == ".raw" for p in sources):
                tools[key] = s[key]
                continue
            if key == "filefilter-executable" and not s["rt-filter-enabled"]:
                tools[key] = s[key]
                continue
            # The detector is needed only if a CV contains >=2 acquisitions.
            if key == "consensus-executable":
                tools[key] = s[key]
                continue
            found = shutil.which(s[key])
            if not found:
                raise FileNotFoundError(f"Native tool not found: {s[key]}")
            tools[key] = str(Path(found).resolve())
        report["executables"] = tools
        save()
        from tdp_quick_inspect.processing import ensure_indexed_mzml
        from tdp_flashdeconv.workflow import deconvolve
        from tdp_feature_alignment.workflow import align_experiment
        from tdp_feature_alignment.io import load_inputs
        from tdp_differential_abundance.workflow import analyze_alignment
        from tdp_inclusion_list.selection import generate
        converted = []
        for source in sources:
            converted.append(stage(f"Conversion: {source.name}",
                lambda source=source: ensure_indexed_mzml(source, cache, tools["fileconverter-executable"], False, log)))
        experiment = out / "experimental_design"
        stage("Experimental design", lambda: write_design(rows, converted, contrasts, experiment))
        deconv = out / "deconv"
        for source in sources:
            stage(f"FLASHDeconv: {source.name}", lambda source=source: deconvolve(
                source, deconv, cache, log, fileconverter=tools["fileconverter-executable"],
                peakpicker=tools["peakpicker-executable"], flashdeconv=tools["flashdeconv-executable"],
                faims_mode=s["faims-mode"], ionmobilitybinning=tools["ionmobilitybinning-executable"],
                filefilter=tools["filefilter-executable"],
                rt_min=s["rt-min-minutes"] if s["rt-filter-enabled"] else None,
                rt_max=s["rt-max-minutes"] if s["rt-filter-enabled"] else None,
                min_mass=s["min-mass-da"] or None, min_charge=s["min-charge"] or None))
        groups = load_inputs(experiment, deconv)
        report["cv_coverage"] = {cv: [r.sample_id for r in runs] for cv, runs in groups.items()}
        # Record actual observed voltages from the deconvolution manifests,
        # rather than treating an optional acquisition-plan CV as ground truth.
        from tdp_experiment_design import read_experiment, write_experiment
        observed = {source.stem: [] for source in sources}
        for runs in groups.values():
            for run in runs:
                if run.cv_volts:
                    observed[run.run_id].append(float(run.cv_volts))
        ready_design = read_experiment(experiment)
        for row in ready_design.run_rows:
            row["faims_cv_volts"] = json.dumps(sorted(set(observed[row["run_id"]])))
        write_experiment(ready_design, experiment, force=True)
        save()
        for cv, runs in groups.items():
            if len({r.sample_id for r in runs}) != len(runs):
                raise ValueError(f"Technical replicates in {cv} require explicit aggregation")
        alignment = out / "alignment"
        report["alignment_summary"] = stage("CV-specific feature processing", lambda: align_experiment(
            experiment, deconv, alignment, log, rt_alignment=s["rt-alignment"],
            coverage_mode=s["coverage-mode"], consensus_detector=tools["consensus-executable"],
            min_run_fraction=s["min-run-fraction"], mbr_fdr=s["mbr-fdr"], threads=s["consensus-threads"]))
        abundance = out / "differential_abundance" if contrasts else None
        if contrasts:
            report["contrast_summary"] = stage("Differential abundance", lambda: analyze_alignment(
                experiment, alignment, abundance, log, contrasts_path=experiment / "contrast.tsv",
                q_threshold=s["q-threshold"], abs_log2fc_threshold=s["abs-log2fc-threshold"],
                skip_ineligible_cv=True, mbr_policy=s["mbr-policy"]))
        else:
            report["stages"].append({"stage": "Differential abundance", "state": "skipped",
                                     "reason": "No contrasts defined"})
            save()
        inclusion = out / "inclusion_list"
        summary = stage("Inclusion-list generation", lambda: generate(
            experiment, alignment, abundance, inclusion, log, min_qscore=s["min-qscore"],
            top_fraction=s["top-fraction"], rt_margin_seconds=s["rt-margin-seconds"],
            reason_priorities={"quality": s["priority-quality"], "diff_abundance": s["priority-diff-abundance"],
                               "conditional": s["priority-conditional"]}, flexible=True))
        if any(fingerprint(p) != baseline[str(p)] for p in sources):
            raise RuntimeError("An acquisition changed during analysis; results are invalid")
        check_cancel()
        report.update(state="complete", inclusion_summary=summary)
        save()
        return report
    except BaseException as exc:
        report.update(state="cancelled" if (out / "cancel-requested").exists() else "failed",
                      error=str(exc) or type(exc).__name__)
        save()
        raise


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--job", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    job = json.loads(args.job.read_text(encoding="utf-8"))
    args.out.mkdir(parents=True, exist_ok=True)
    cancel = args.out / "cancel-requested"
    # Isolate native descendants from the UI/conda wrapper. A cancellation
    # marker also works when Windows/WSL does not propagate wrapper signals.
    if os.name == "posix":
        if os.getpgrp() != os.getpid():
            os.setpgid(0, 0)
        def terminate(*_):
            signal.signal(signal.SIGTERM, signal.SIG_IGN)
            os.killpg(os.getpgrp(), signal.SIGTERM)
            raise SystemExit(130)
        signal.signal(signal.SIGTERM, terminate)
        def watch():
            while not cancel.exists():
                time.sleep(.25)
            os.kill(os.getpid(), signal.SIGTERM)
        threading.Thread(target=watch, daemon=True).start()
    def check_cancel():
        if cancel.exists():
            raise SystemExit("Analysis cancelled")
    from tdp_logging import start_run_logging
    with start_run_logging("ms1_workflow", cwd=args.out) as log:
        run_job(job, args.out, log, check_cancel=check_cancel)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
