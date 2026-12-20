"""Generate CV-specific FLASHIda neutral-mass targets from FLASHQuant consensus.

This is an experiment-level selection adapter. No statistical tests, feature
matching, or mass-based merging are performed here.
"""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
from statistics import median, mean

HEADERS = ("mass", "charge", "rt_start", "rt_end", "priority", "cv", "reason")
FLASHIDA_HEADERS = HEADERS[:5]
DETAIL_HEADERS = ("cv_group", "consensus_feature_id", *HEADERS,
                  "median_qscore2d", "mean_feature_quantity",
                  "original_apex_rt_min", "detected_replicates",
                  "contributing_features", "significant_contrasts",
                  "conditional_contrasts", "statistics", "mbr_samples")
REASONS = ("quality", "diff_abundance", "conditional")
DEFAULT_PRIORITY = 2


def resolve_reason_priorities(reason_priorities: dict[str, int] | None) -> dict[str, int]:
    """Return a priority for every reason, applying the default to unspecified ones."""
    if reason_priorities is None:
        reason_priorities = {}
    if not isinstance(reason_priorities, dict):
        raise ValueError("reason_priorities must be a mapping of reason names to integers")
    unknown = set(reason_priorities) - set(REASONS)
    if unknown:
        raise ValueError(f"Unknown inclusion-list reason(s): {sorted(unknown)}")
    for reason, priority in reason_priorities.items():
        if type(priority) is not int or priority < 0:
            raise ValueError(f"Priority for {reason} must be a non-negative integer")
    return {reason: reason_priorities.get(reason, DEFAULT_PRIORITY) for reason in REASONS}



def read_tsv(path: Path, required: set[str]) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(path)
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)) or not required.issubset(fields):
            raise ValueError(f"Invalid TSV columns in {path}: missing {sorted(required - set(fields))}")
        rows = []
        for line, row in enumerate(reader, 2):
            if None in row:
                raise ValueError(f"Extra fields in {path} at line {line}")
            rows.append({key: (value or "").strip() for key, value in row.items()})
        return rows


def write_tsv(path: Path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def number(text: str, context: str, *, positive=False) -> float:
    try:
        value = float(text)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Invalid number at {context}: {text!r}") from exc
    if not math.isfinite(value) or (positive and value <= 0):
        raise ValueError(f"Nonfinite or nonpositive number at {context}: {text!r}")
    return value


def cv_voltage(cv_group: str, run_rows: list[dict[str, str]]) -> float:
    if cv_group == "no_cv":
        raise ValueError("Unannotated CV cannot be exported for FAIMS targeting")
    voltages = {number(r["cv_volts"], f"{cv_group} voltage") for r in run_rows}
    if len(voltages) != 1 or any(r["cv_group"] != cv_group for r in run_rows):
        raise ValueError(f"Inconsistent FAIMS voltage in {cv_group}/run_order.tsv")
    return next(iter(voltages))


def contrast_hits(diff_dir: Path, cv_group: str, feature_ids: set[str]):
    """Use existing significance boolean; do not recompute q-value cutoffs."""
    summary_path = diff_dir / "summary.json"
    if not summary_path.is_file():
        raise FileNotFoundError(summary_path)
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    if summary.get("input_alignment") is None or not isinstance(summary.get("contrasts"), dict):
        raise ValueError("Expected pairwise differential-abundance summary.json")
    hits = defaultdict(list)
    contrasts = summary["contrasts"]
    for name in sorted(contrasts):
        contrast = contrasts[name]
        if cv_group in contrast.get("skipped_cv_groups", {}):
            continue
        a, b = contrast["condition_a"], contrast["condition_b"]
        path = diff_dir / name / cv_group / "significant_features.tsv"
        rows = read_tsv(path, {"consensus_feature_id", "q_value", "log2_fold_change", "significant"})
        for row in rows:
            fid = row["consensus_feature_id"]
            if fid not in feature_ids:
                raise ValueError(f"Unknown consensus feature {fid} in {path}")
            if row["significant"] != "true":
                raise ValueError(f"Not significant in {path}: {fid}")
            hits[fid].append({"contrast": name, "condition_a": a, "condition_b": b,
                              "q_value": number(row["q_value"], f"{path} q"),
                              "log2_fold_change": number(row["log2_fold_change"], f"{path} log2FC")})
    return hits, contrasts, summary


def generate(experiment: Path, alignment: Path, differential_abundance: Path | None, out: Path,
             log=None, *, min_qscore: float = .8, top_fraction: float = .5,
             rt_margin_seconds: float = 30.0,
             reason_priorities: dict[str, int] | None = None, flexible: bool = False):
    """Select one target per consensus feature and numerical CV.

    Quality-only intensity rank is within each CV, after median Qscore filtering.
    The q/FC thresholds are inherited from the upstream differential-abundance run.
    """
    priority_by_reason = resolve_reason_priorities(reason_priorities)
    if not (math.isfinite(min_qscore) and 0 <= min_qscore <= 1):
        raise ValueError("min_qscore must be in [0,1]")
    if not (math.isfinite(top_fraction) and 0 < top_fraction <= 1):
        raise ValueError("top_fraction must be in (0,1]")
    if not math.isfinite(rt_margin_seconds) or rt_margin_seconds < 0:
        raise ValueError("rt_margin_seconds must be finite and nonnegative")
    experiment, alignment, out = map(lambda x: Path(x).resolve(), (experiment, alignment, out))
    differential_abundance = Path(differential_abundance).resolve() if differential_abundance is not None else None
    if not (experiment / "design.tsv").is_file():
        raise FileNotFoundError(experiment / "design.tsv")
    if not alignment.is_dir():
        raise FileNotFoundError(alignment)
    if differential_abundance is not None and not differential_abundance.is_dir():
        raise FileNotFoundError(differential_abundance)
    all_rows, details = [], []
    counters = Counter()
    cv_reports = {}
    alignment_folders = sorted(p for p in alignment.iterdir()
                               if p.is_dir() and ((p / "abundance_matrix.tsv").is_file()
                               or (flexible and (p / "run_order.tsv").is_file())))
    if not alignment_folders:
        raise ValueError(f"No CV-specific abundance matrices found in {alignment}")
    diff_summary = (json.loads((differential_abundance / "summary.json").read_text(encoding="utf-8"))
                    if differential_abundance is not None else {})
    if differential_abundance is not None and Path(diff_summary["input_alignment"]).resolve() != alignment:
        raise ValueError("Differential-abundance results were produced from a different alignment")
    for folder in alignment_folders:
        cv = folder.name
        if cv == "no_cv" and not flexible:
            counters["skipped_no_cv_groups"] += 1
            continue
        run_rows = read_tsv(folder / "run_order.tsv",
                            {"run_id", "sample_id", "condition", "cv_group", "cv_volts"})
        if not run_rows:
            raise ValueError(f"No runs in {folder}")
        cv_value = None if cv == "no_cv" else cv_voltage(cv, run_rows)
        if cv == "no_cv" and any(r["cv_volts"] or r["cv_group"] != cv for r in run_rows):
            raise ValueError("Invalid unannotated CV group")
        if len({r["run_id"] for r in run_rows}) != len(run_rows):
            raise ValueError(f"Duplicate run_id in {folder}")
        samples = [r["sample_id"] for r in run_rows]
        if len(set(samples)) != len(samples):
            raise ValueError(f"Duplicate sample_id in {folder}")
        sample_condition = {r["sample_id"]: r["condition"] for r in run_rows}
        run_samples = {r["run_id"]: r["sample_id"] for r in run_rows}
        singleton = flexible and len(run_rows) == 1
        if singleton:
            from tdp_feature_alignment.io import load_features
            run = run_rows[0]
            _, features = load_features(Path(run["features_path"]), min_qscore=0)
            matrix_rows = features
            candidates = []
            for feature in features:
                if feature.qscore < min_qscore:
                    counters["excluded_low_median_qscore"] += 1
                    continue
                candidates.append({"id": feature.feature_id, "mass": feature.mass_da,
                                   "rt": feature.rt_min, "qscore": feature.qscore,
                                   "quantity": feature.abundance, "significant": [], "conditional": [],
                                   "observations": [(feature.qscore, feature.rt_min, feature.abundance,
                                                     run["run_id"], feature.feature_id, run["sample_id"])]})
        else:
            matrix_rows = read_tsv(folder / "abundance_matrix.tsv",
                                   {"consensus_feature_id", "avg_monoisotopic_mass_da", *samples})
            ids = [r["consensus_feature_id"] for r in matrix_rows]
            if not all(ids) or len(set(ids)) != len(ids):
                raise ValueError(f"Blank/duplicate consensus IDs in {folder}")
            known_ids = set(ids)
            membership = read_tsv(folder / "feature_membership.tsv",
                                  {"consensus_feature_id", "run_id", "sample_id",
                                   "source_feature_index", "feature_quantity", "detected"})
            by_id = defaultdict(list)
            for row in membership:
                fid = row["consensus_feature_id"]
                if fid not in known_ids:
                    raise ValueError(f"Unknown consensus ID in membership: {fid}")
                by_id[fid].append(row)
            run_features = {}
            for run in run_rows:
                run_id = run["run_id"]
                path = folder / "aligned_features" / f"{run_id}.tsv"
                feature_rows = read_tsv(path, {"FeatureIndex", "Qscore2D",
                                                "OriginalApexRetentionTime"})
                by_index = {}
                for feature in feature_rows:
                    idx = feature["FeatureIndex"]
                    if idx in by_index:
                        raise ValueError(f"Duplicate feature index in {path}: {idx}")
                    by_index[idx] = feature
                run_features[run_id] = by_index
            stats_hits, contrasts, _ = (contrast_hits(differential_abundance, cv, known_ids)
                                        if differential_abundance is not None else ({}, {}, {}))
            detection = json.loads((folder / "detection_summary.json").read_text(encoding="utf-8"))
            eligible_conditional = detection.get("detection_statistics_evaluable") is True
            if not eligible_conditional and contrasts and not flexible:
                # Never infer 0/4 from complete-only FLASHQuant or missing CV acquisitions.
                raise ValueError(f"Conditional selection cannot be evaluated for {cv}: "
                                 "requires partial consensus and complete study CV coverage")
            candidates = []
            for matrix in matrix_rows:
                fid = matrix["consensus_feature_id"]
                observations = []
                transferred_samples = set()
                members = by_id[fid]
                if len(members) != len(run_rows) or len({r["run_id"] for r in members}) != len(members):
                    raise ValueError(f"Invalid membership coverage for {cv}/{fid}")
                for member in members:
                    if member["run_id"] not in run_features:
                        raise ValueError(f"Unknown run in membership: {member['run_id']}")
                    present = member["detected"] == "true"
                    if member["detected"] not in {"true", "false"}:
                        raise ValueError(f"Invalid detected flag for {cv}/{fid}")
                    idx = member["source_feature_index"]
                    if present != bool(idx):
                        raise ValueError(f"Inconsistent detection/index for {cv}/{fid}")
                    sample = member["sample_id"]
                    if sample not in sample_condition or sample_condition[sample] != member["condition"] or run_samples[member["run_id"]] != sample:
                        raise ValueError(f"Inconsistent sample/condition for {cv}/{fid}")
                    status = member.get("quantification_status")
                    if status is not None:
                        amount = matrix[sample]
                        if (status not in {"detected", "mbr", "mbr_id", "nan"}
                                or present != (status == "detected")
                                or member.get("quantified") != str(bool(amount)).lower()
                                or bool(member["feature_quantity"]) != bool(amount)
                                or (amount and number(amount, f"{cv}/{fid} abundance", positive=True) != number(member["feature_quantity"], f"{cv}/{fid} member abundance", positive=True))
                                or (status in {"mbr", "mbr_id"} and not amount)
                                or (status == "nan" and amount)):
                            raise ValueError(f"Invalid native quantification metadata for {cv}/{fid}/{sample}")
                        if status in {"mbr", "mbr_id"}:
                            transferred_samples.add(sample)
                    elif bool(matrix[sample]) != present:
                        raise ValueError(f"Abundance/membership detection mismatch for {cv}/{fid}/{sample}")
                    if present:
                        feature = run_features[member["run_id"]].get(idx)
                        if feature is None:
                            raise ValueError(f"Unresolved source feature {member['run_id']}/{idx}")
                        q = number(feature["Qscore2D"], f"{cv}/{fid} Qscore")
                        if not 0 <= q <= 1:
                            raise ValueError(f"Out-of-range Qscore at {cv}/{fid}")
                        rt = number(feature["OriginalApexRetentionTime"], f"{cv}/{fid} RT")
                        # Acquisition ranking uses original direct FLASHDeconv signal, never transferred abundance.
                        quantity = number(member["source_feature_quantity"] if member.get("source_feature_quantity") else member["feature_quantity"], f"{cv}/{fid} quantity", positive=True)
                        if rt < 0:
                            raise ValueError(f"Negative RT at {cv}/{fid}")
                        observations.append((q, rt, quantity, member["run_id"], idx, sample))
                if not observations:
                    raise ValueError(f"Consensus feature without observations: {cv}/{fid}")
                quality = median(o[0] for o in observations)
                if quality < min_qscore:
                    counters["excluded_low_median_qscore"] += 1
                    continue
                mass = number(matrix["avg_monoisotopic_mass_da"], f"{cv}/{fid} mass", positive=True)
                counts = Counter(o[5] for o in observations)
                conditional = []
                for contrast_name, contrast in sorted(contrasts.items()):
                    if cv in contrast.get("skipped_cv_groups", {}):
                        continue
                    a, b = contrast["condition_a"], contrast["condition_b"]
                    if not eligible_conditional:
                        expected = detection.get("expected_study_samples", {})
                        required = {s for s, condition in expected.items() if condition in (a, b)}
                        if not (flexible and detection.get("native_consensus_policy") == "retains_partial"
                                and required and required <= set(samples)):
                            continue
                    samples_a = [s for s in samples if sample_condition[s] == a]
                    samples_b = [s for s in samples if sample_condition[s] == b]
                    if not samples_a or not samples_b:
                        raise ValueError(f"Contrast {contrast_name} conditions absent for {cv}")
                    n_a = sum(bool(counts[s]) for s in samples_a)
                    n_b = sum(bool(counts[s]) for s in samples_b)
                    if (n_a == len(samples_a) and n_b == 0) or (n_b == len(samples_b) and n_a == 0):
                        conditional.append(contrast_name)
                candidates.append({"id": fid, "mass": mass, "rt": median(o[1] for o in observations),
                                   "qscore": quality, "quantity": mean(o[2] for o in observations),
                                   "observations": observations, "significant": stats_hits.get(fid, []),
                                   "conditional": conditional, "transferred_samples": sorted(transferred_samples)})
        count_top = math.ceil(len(candidates) * top_fraction)
        ranked = sorted(candidates, key=lambda x: (-x["quantity"], x["id"]))
        quality_ids = {c["id"] for c in ranked[:count_top]}
        selected = 0
        for c in sorted(candidates, key=lambda x: (x["rt"], x["mass"], x["id"])):
            tags = [reason for reason, match in (
                ("quality", c["id"] in quality_ids),
                ("diff_abundance", bool(c["significant"])),
                ("conditional", bool(c["conditional"]))) if match]
            if not tags:
                continue
            rt_start = max(0., c["rt"] - rt_margin_seconds / 60.)
            rt_end = c["rt"] + rt_margin_seconds / 60.
            record = {"mass": format(c["mass"], ".8f"), "charge": "-1",
                      "rt_start": format(rt_start, ".5f"), "rt_end": format(rt_end, ".5f"),
                      "priority": str(max(priority_by_reason[tag] for tag in tags)),
                      "cv": format(cv_value, "g") if cv_value is not None else "",
                      "reason": ";".join(tags)}
            all_rows.append(record)
            details.append({"cv_group": cv, "consensus_feature_id": c["id"], **record,
                            "median_qscore2d": format(c["qscore"], ".6g"),
                            "mean_feature_quantity": format(c["quantity"], ".12g"),
                            "original_apex_rt_min": format(c["rt"], ".8g"),
                            "detected_replicates": str(len(c["observations"])),
                            "contributing_features": ";".join(f"{o[3]}:{o[4]}" for o in c["observations"]),
                            "significant_contrasts": ";".join(h["contrast"] for h in c["significant"]),
                            "conditional_contrasts": ";".join(c["conditional"]),
                            "statistics": json.dumps(c["significant"], separators=(",", ":")),
                            "mbr_samples": ";".join(c.get("transferred_samples", []))})
            for tag in tags:
                counters[f"reason_{tag}"] += 1
            if len(tags) > 1:
                counters["multiply_tagged"] += 1
            selected += 1
        cv_reports[cv] = {"cv_volts": cv_value, "input_consensus_features": len(matrix_rows),
                          "passed_median_qscore": len(candidates), "quality_branch_count": count_top,
                          "exported_targets": selected,
                          "selection_source": "single_run_features" if singleton else "consensus"}
        counters["input_consensus_features"] += len(matrix_rows)
        counters["passed_median_qscore"] += len(candidates)
    if not cv_reports:
        raise ValueError("No numerical FAIMS CV groups available")
    all_rows.sort(key=lambda r: (float(r["cv"]) if r["cv"] else math.inf, float(r["rt_start"]), float(r["mass"]), r["reason"]))
    details.sort(key=lambda r: (float(r["cv"]) if r["cv"] else math.inf, float(r["rt_start"]), float(r["mass"]), r["consensus_feature_id"]))
    out.mkdir(parents=True, exist_ok=True)
    write_tsv(out / "inclusion_list.tsv", HEADERS, all_rows)
    write_tsv(out / "inclusion_list_details.tsv", DETAIL_HEADERS, details)
    # Native FLASHIda expects exactly five original headers; CV is in the filename.
    for cv, report in cv_reports.items():
        if cv == "no_cv":
            report["flashida_file"] = None
            report["warning"] = "Unannotated CV candidates are included in combined/detail tables only; not exported for native FAIMS acquisition."
            continue
        cv_rows = [r for r in details if r["cv_group"] == cv]
        write_tsv(out / f"inclusion_list_{cv}.tsv", FLASHIDA_HEADERS, cv_rows)
        report["flashida_file"] = f"inclusion_list_{cv}.tsv"
    summary = {"input_experiment": str(experiment), "input_alignment": str(alignment),
               "input_differential_abundance": str(differential_abundance) if differential_abundance is not None else None,
               "selection": {"median_qscore_min": min_qscore, "top_fraction": top_fraction,
                             "rt_margin_seconds": rt_margin_seconds, "charge": -1,
                             "default_priority": DEFAULT_PRIORITY,
                             "conditional_basis": "direct detection only; MBR evidence is reported separately, not proof of absence",
                             "quality_quantity_basis": "original direct FLASHDeconv quantity for native results; legacy member quantity otherwise",
                             "differential_abundance_mbr_policy": diff_summary.get("mbr_policy"),
                             "reason_priorities": priority_by_reason,
                             "upstream_q_threshold": diff_summary.get("q_threshold"),
                             "upstream_abs_log2fc_threshold": diff_summary.get("abs_log2_fold_change_threshold")},
               "total_targets": len(all_rows), "counters": dict(counters), "cv_groups": cv_reports}
    (out / "selection_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    if log is not None:
        log.event("INCLUSION_LIST_COMPLETE", "Generated per-CV FLASHIda targets",
                  targets=len(all_rows), output=str(out))
    return summary
