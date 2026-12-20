"""Shared settings and design utilities for staged MS1 analysis."""
from __future__ import annotations

import csv
import json
import math
import os
from pathlib import Path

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
