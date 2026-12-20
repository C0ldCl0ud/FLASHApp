"""Experiment-level comparison orchestration, bound to recorded acquisition logs."""
from collections import Counter, defaultdict
from datetime import datetime, timezone
import json
from pathlib import Path
import re
from uuid import uuid4

from src.targeted_acquisition.comparison import compare, load_targets, rows, cv_key, validated_options
from src.targeted_acquisition.controller import acquisition_id


def log_folders(parent, raw_name):
    """Native LogPathResolver uses <raw stem>_<timestamp>[_n]."""
    parent = Path(parent)
    pattern = re.compile(re.escape(Path(raw_name).stem) + r"_\d{4}-\d{2}-\d{2}-\d{2}-\d{2}-\d{2}(?:_\d+)?$", re.I)
    return {p.resolve() for p in parent.iterdir()
            if p.is_dir() and pattern.fullmatch(p.name)} if parent.is_dir() else set()


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def baseline_log(record, run):
    source = record["source"]
    if source == "simulation":
        directory = run.get("directory")
        if not directory:
            raise ValueError("No experiment-bound replay log directory")
        folder = Path(directory)
        meta = read_json(folder / "simulation.json")
        if (meta.get("experiment_id") != record["experiment_id"] or meta.get("state") != "complete"
                or meta.get("max_scans") != "all"
                or Path(meta.get("source", "")).stem.casefold() != acquisition_id(run["file_path"])):
            raise ValueError("Replay log is not a completed full replay for this acquisition")
        log = folder / "commands.tsv"
    elif source == "instrument":
        directory = run.get("native_log_directory")
        if not directory:
            raise ValueError("No uniquely recorded native run folder (use explicit CLI comparison for older instrument runs)")
        folder = Path(directory)
        log = folder
    else:
        raise ValueError("Unsupported acquisition source")
    method = read_json(folder / "method.json")
    if (method.get("precursor_selection") or {}).get("targeting", "none") != "none":
        raise ValueError("Native acquisition method was targeted; not an untargeted baseline")
    return log, method


def measured_cvs(analysis, run, method, source):
    stem = Path(run.get("raw_path") or run["file_path"]).stem
    manifest = Path(analysis) / "deconv" / stem / "cv_groups.tsv"
    # Windows path spelling can differ in the WSL pipeline output.
    if not manifest.is_file():
        deconv = Path(analysis) / "deconv"
        candidates = [p / "cv_groups.tsv" for p in deconv.iterdir()
                      if p.is_dir() and p.name.casefold() == stem.casefold()] if deconv.is_dir() else []
        if len(candidates) != 1:
            raise ValueError(f"No unique deconvolution CV manifest for {stem}")
        manifest = candidates[0]
    cvs = {cv_key(r["cv_volts"]) for r in rows(manifest, {"cv_volts", "processing_status"})
           if r["processing_status"] == "complete" and r["cv_volts"]}
    cvs.discard(None)
    if source == "simulation":
        folder = Path(run["directory"])
        if (folder / "replay-plan.json").is_file():
            from src.targeted_acquisition.simulation import verified_replay
            audit = verified_replay(folder)
            observed = {cv_key(g["cv"]) for g in audit["replayed_cv_groups"] if g["cv"] is not None}
        else:
            # Historical single-CV logs have no M3 audit.
            configured = (method.get("faims") or {}).get("cv_values", [])
            if not isinstance(configured, list):
                raise ValueError("Unsupported simulator method FAIMS configuration")
            observed = {cv_key(cv) for cv in configured}
            if None in observed or len(observed) > 1:
                raise ValueError("Unaudited multi-CV legacy replay is not comparable")
        cvs &= observed
    else:
        configured = (method.get("faims") or {}).get("cv_values", [])
        if not isinstance(configured, list):
            raise ValueError("Unsupported native method FAIMS configuration")
        cvs &= {cv_key(cv) for cv in configured}
    return cvs


def compare_experiment(record, analysis, *, ppm=10., rt_margin_seconds=0., max_charge=100):
    validated_options(ppm, rt_margin_seconds, max_charge)
    analysis = Path(analysis)
    manifest = read_json(analysis / "analysis-manifest.json")
    if manifest.get("state") != "complete" or manifest.get("experiment_id") != record["experiment_id"]:
        raise ValueError("Comparison requires a completed analysis of the selected experiment")
    if not record.get("full_replay") or not record.get("managed"):
        raise ValueError("Comparison requires a full managed acquisition")
    inclusion = analysis / "inclusion_list" / "inclusion_list_details.tsv"
    targets = load_targets(inclusion)
    settings = manifest.get("settings", {})
    rt_range = (settings["rt-min-minutes"], settings["rt-max-minutes"]) if settings.get("rt-filter-enabled") else None
    out = analysis / "comparisons" / (datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "-" + uuid4().hex[:8])
    out.mkdir(parents=True)
    per_run, statuses, measured = [], defaultdict(set), set()
    commands = Counter()
    for key, run in record["runs"].items():
        entry = {"acquisition": key}
        try:
            if run["state"] != "complete":
                raise ValueError("Acquisition was not completed")
            log, method = baseline_log(record, run)
            cvs = measured_cvs(analysis, run, method, record["source"])
            summary, coverage = compare(inclusion, log, out / key, source=record["source"],
                                        measured_cvs=cvs, ppm=ppm, rt_margin_seconds=rt_margin_seconds,
                                        max_charge=max_charge, rt_range=rt_range)
            if record["source"] == "simulation":
                meta = read_json(Path(run["directory"]) / "simulation.json")
                entry["replay_mode"] = meta.get("replay_mode", "legacy-single-cv")
                entry["all_source_ms1"] = meta.get("all_source_ms1")
            entry.update(state="complete", summary=summary)
            commands.update(summary["command_status"])
            measured.update(cvs)
            for row in coverage:
                statuses[row["target_id"]].add(row["status"])
        except (OSError, ValueError, KeyError, TypeError) as exc:
            entry.update(state="unavailable", error=str(exc))
        per_run.append(entry)
    # Union of unique inclusion targets across eligible runs, never sum of per-run hits.
    by_reason = defaultdict(Counter)
    by_cv = defaultdict(Counter)
    counts = Counter()
    aggregate = []
    for target in targets:
        observed = statuses[target.id]
        status = next((s for s in ("matched", "ambiguous", "tentative_mz", "not_matched") if s in observed), "not_evaluable")
        counts[status] += 1
        by_cv[str(target.cv) if target.cv is not None else "unannotated"][status] += 1
        for reason in target.reasons:
            by_reason[reason][status] += 1
        aggregate.append({"target_id": target.id, "mass": target.mass, "cv": target.cv,
                          "rt_start": target.start, "rt_end": target.end,
                          "reason": ";".join(target.reasons), "status": status})
    from src.targeted_acquisition.comparison import write_table
    write_table(out / "experiment_target_coverage.tsv", aggregate,
                ("target_id", "mass", "cv", "rt_start", "rt_end", "reason", "status"))
    eligible = len(targets) - counts["not_evaluable"]
    summary = {"experiment_id": record["experiment_id"], "source": record["source"],
               "state": "complete" if all(r["state"] == "complete" for r in per_run) else "partial",
               "settings": {"mass_tolerance_ppm": ppm, "extra_rt_margin_seconds": rt_margin_seconds,
                            "max_hypothesis_charge": max_charge, "analysis_rt_range_min": rt_range},
               "acquisitions": per_run, "command_status": dict(commands),
               "measured_cvs": sorted(measured), "inclusion_targets": len(targets),
               "eligible_targets": eligible, "matched_targets": counts["matched"],
               "target_status": dict(counts),
               "confirmed_coverage_lower_bound": counts["matched"] / eligible if eligible else None,
               "by_cv": {cv: dict(values) for cv, values in by_cv.items()},
               "by_reason": {reason: dict(values) for reason, values in by_reason.items()}}
    from src.targeted_acquisition.simulation import write_json
    write_json(out / "comparison_summary.json", summary)
    return out, summary
