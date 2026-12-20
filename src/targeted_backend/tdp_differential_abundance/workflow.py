"""Differential-abundance workflow over CV-specific FLASHQuant abundance matrices."""
from __future__ import annotations

import json
import math
from pathlib import Path

from tdp_experiment_design import read_experiment
from tdp_feature_alignment.io import load_tsv, write_tsv

from .stats import benjamini_hochberg, welch_ttest_log2


BASE_MATRIX_COLUMNS = {
    "consensus_feature_id",
    "avg_monoisotopic_mass_da",
    "avg_aligned_rt_min",
}


def _format_number(value: float | None) -> str:
    return "" if value is None else format(value, ".12g")


def _parse_abundance(text: str, *, sample: str, matrix: Path, line: int) -> float | None:
    if text == "":
        return None
    try:
        value = float(text)
    except ValueError as exc:
        raise ValueError(
            f"Invalid abundance for sample {sample} in {matrix}, line {line}: {text!r}"
        ) from exc
    if not math.isfinite(value) or value <= 0:
        raise ValueError(
            f"Expected finite positive abundance for sample {sample} in {matrix}, line {line}"
        )
    return value


def _design_conditions(experiment_dir: Path) -> dict[str, str]:
    experiment = read_experiment(experiment_dir)
    conditions: dict[str, str] = {}
    for row in experiment.design_rows:
        sample = row["Sample"]
        condition = row["MSstats_Condition"]
        if sample in conditions and conditions[sample] != condition:
            raise ValueError(f"Conflicting conditions for sample {sample} in design.tsv")
        conditions[sample] = condition
    if not conditions:
        raise ValueError("Experimental design contains no biological samples")
    return conditions


def _cv_folders(alignment_dir: Path, *, allow_empty=False) -> list[Path]:
    if not alignment_dir.is_dir():
        raise FileNotFoundError(alignment_dir)
    folders = [
        path
        for path in alignment_dir.iterdir()
        if path.is_dir()
        and (path / "abundance_matrix.tsv").is_file()
        and (path / "run_order.tsv").is_file()
    ]
    if not folders and not allow_empty:
        raise ValueError(f"No per-CV abundance matrices found in {alignment_dir}")
    return sorted(folders, key=lambda path: path.name)


def _normalize_matrix(
    matrix_path: Path,
    samples: list[str],
    matrix_rows: list[dict[str, str]],
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    """Median-normalize a CV's runs using all observed positive intensities.

    The global median is calculated from all observed intensities pooled over
    the runs in this CV. Normalization precedes contrast-specific filtering.
    """
    from statistics import median

    values_by_sample: dict[str, list[float]] = {sample: [] for sample in samples}
    for line, row in enumerate(matrix_rows, 2):
        for sample in samples:
            value = _parse_abundance(row[sample], sample=sample, matrix=matrix_path, line=line)
            if value is not None:
                values_by_sample[sample].append(value)

    for sample, values in values_by_sample.items():
        if not values:
            raise ValueError(f"No observed positive intensities for sample {sample} in {matrix_path}")
    global_median = float(median(
        value for values in values_by_sample.values() for value in values
    ))
    factors = {
        sample: global_median / float(median(values_by_sample[sample]))
        for sample in samples
    }
    factors_rows = [
        {
            "sample_id": sample,
            "observed_features": str(len(values_by_sample[sample])),
            "run_median": _format_number(float(median(values_by_sample[sample]))),
            "global_median": _format_number(global_median),
            "scale_factor": _format_number(factors[sample]),
        }
        for sample in samples
    ]
    normalized = []
    for line, row in enumerate(matrix_rows, 2):
        item = row.copy()
        for sample in samples:
            value = _parse_abundance(row[sample], sample=sample, matrix=matrix_path, line=line)
            item[sample] = "" if value is None else _format_number(value * factors[sample])
        normalized.append(item)
    return normalized, factors_rows


def apply_mbr_policy(folder, matrix_rows, samples, policy):
    """Mask MBR before normalization, retaining the original alignment output."""
    if policy not in {"direct-only", "include-mbr"}:
        raise ValueError(f"Unknown MBR policy: {policy}")
    path = folder / "feature_membership.tsv"
    native = (folder / "native_membership.tsv").exists() or (folder / "native_execution.json").exists()
    if not path.is_file():
        if native:
            raise ValueError("Native alignment missing observation metadata")
        return [r.copy() for r in matrix_rows], {}, 0
    fields, members = load_tsv(path, {"consensus_feature_id", "sample_id", "detected", "feature_quantity"})
    if "quantification_status" not in fields:
        if native:
            raise ValueError("Native alignment missing quantification status")
        return [r.copy() for r in matrix_rows], {}, 0
    if "quantified" not in fields:
        raise ValueError("Native alignment missing quantified flag")
    by_key = {}
    for member in members:
        key = (member["consensus_feature_id"], member["sample_id"])
        if key in by_key:
            raise ValueError("Duplicate observation metadata")
        by_key[key] = member
    result, statuses, masked = [], {}, 0
    for row in matrix_rows:
        fid = row["consensus_feature_id"]
        item = row.copy()
        for sample in samples:
            key = (fid, sample)
            member = by_key.pop(key, None)
            if member is None:
                raise ValueError(f"Missing observation metadata: {key}")
            status = member["quantification_status"]
            amount = _parse_abundance(row[sample], sample=sample, matrix=folder / "abundance_matrix.tsv", line=0)
            member_amount = _parse_abundance(member["feature_quantity"], sample=sample, matrix=path, line=0)
            if (status not in {"detected", "mbr", "mbr_id", "nan"}
                    or member["detected"] != str(status == "detected").lower()
                    or member["quantified"] != str(amount is not None).lower()
                    or amount != member_amount
                    or (status in {"mbr", "mbr_id"} and amount is None)
                    or (status == "nan" and amount is not None)):
                raise ValueError(f"Inconsistent observation metadata: {key}")
            statuses[key] = status
            if policy == "direct-only" and status in {"mbr", "mbr_id"}:
                item[sample] = ""
                masked += 1
        result.append(item)
    if by_key:
        raise ValueError("Unexpected observation metadata")
    return result, statuses, masked


def _analyze_contrast(
    experiment_dir: Path,
    alignment_dir: Path,
    output_dir: Path,
    log,
    *,
    condition_a: str,
    condition_b: str,
    q_threshold: float = 0.05,
    abs_log2fc_threshold: float = 0.58,
    skip_ineligible_cv: bool = False,
    mbr_policy: str = "direct-only",
) -> dict:
    """Compare complete-case, per-run median-normalized intensities."""
    if not condition_a or not condition_b or condition_a == condition_b:
        raise ValueError("Two distinct, nonempty conditions are required")
    if not math.isfinite(q_threshold) or not 0 < q_threshold <= 1:
        raise ValueError("q_threshold must be in (0, 1]")
    if not math.isfinite(abs_log2fc_threshold) or abs_log2fc_threshold < 0:
        raise ValueError("abs_log2fc_threshold must be finite and non-negative")

    experiment_dir = Path(experiment_dir).resolve()
    alignment_dir = Path(alignment_dir).resolve()
    output_dir = Path(output_dir).resolve()
    conditions_by_sample = _design_conditions(experiment_dir)
    if {condition_a, condition_b} - set(conditions_by_sample.values()):
        raise ValueError("Contrast conditions not present in experimental design")

    analyses: list[dict] = []
    skipped_cv = {}
    if skip_ineligible_cv:
        alignment_summary = alignment_dir / "summary.json"
        if alignment_summary.is_file():
            skipped_cv.update({cv: "Fewer than two acquisitions in CV"
                               for cv, item in json.loads(alignment_summary.read_text(encoding="utf-8")).get("cv_groups", {}).items()
                               if item.get("status") == "skipped_insufficient_runs"})
    tested_records: list[tuple[dict[str, str], float]] = []
    total_input_features = 0
    total_excluded_features = 0
    derived_fields = [
        "contrast_condition_a",
        "contrast_condition_b",
        "n_condition_a",
        "n_condition_b",
        "mean_log2_condition_a",
        "mean_log2_condition_b",
        "log2_fold_change",
        "p_value",
        "q_value",
        "significant",
        "mbr_values_condition_a",
        "mbr_values_condition_b",
    ]

    for folder in _cv_folders(alignment_dir, allow_empty=skip_ineligible_cv):
        run_order_path = folder / "run_order.tsv"
        _, run_rows = load_tsv(
            run_order_path,
            {"sample_id", "condition", "biological_replicate", "run_id"},
        )
        if not run_rows:
            raise ValueError(f"Empty run order: {run_order_path}")

        sample_rows: dict[str, dict[str, str]] = {}
        for row in run_rows:
            sample = row["sample_id"]
            if not sample or sample in sample_rows:
                raise ValueError(f"Blank/duplicate sample_id in {run_order_path}: {sample!r}")
            if sample not in conditions_by_sample:
                raise ValueError(f"Sample {sample} from {run_order_path} absent from design.tsv")
            if row["condition"] != conditions_by_sample[sample]:
                raise ValueError(f"Condition mismatch for {sample} in {run_order_path}")
            sample_rows[sample] = row

        condition_a_samples = [
            row["sample_id"] for row in run_rows if row["condition"] == condition_a
        ]
        condition_b_samples = [
            row["sample_id"] for row in run_rows if row["condition"] == condition_b
        ]
        expected_a = {sample for sample, condition in conditions_by_sample.items() if condition == condition_a}
        expected_b = {sample for sample, condition in conditions_by_sample.items() if condition == condition_b}
        reason = None
        if len(condition_a_samples) < 2 or len(condition_b_samples) < 2:
            reason = (f"CV {folder.name}: Welch's test requires at least two biological "
                      f"replicates in each contrasted condition; "
                      f"{condition_a}={len(condition_a_samples)}, {condition_b}={len(condition_b_samples)}")
        elif set(condition_a_samples) != expected_a or set(condition_b_samples) != expected_b:
            reason = (f"CV {folder.name} lacks required experiment-design replicates for "
                      f"{condition_a} or {condition_b}; complete-case testing cannot proceed")
        if reason:
            if not skip_ineligible_cv:
                raise ValueError(reason)
            skipped_cv[folder.name] = reason
            log.event("CONTRAST_CV_SKIPPED", reason, cv_group=folder.name)
            continue

        matrix_path = folder / "abundance_matrix.tsv"
        matrix_fields, matrix_rows = load_tsv(
            matrix_path, BASE_MATRIX_COLUMNS | set(sample_rows)
        )
        if any(field in matrix_fields for field in derived_fields):
            raise ValueError(f"Reserved differential-abundance columns in {matrix_path}")
        policy_rows, statuses, masked = apply_mbr_policy(folder, matrix_rows, list(sample_rows), mbr_policy)
        if not policy_rows or any(not any(row[sample] for row in policy_rows) for sample in sample_rows):
            reason = f"CV {folder.name}: no eligible positive intensities for at least one run under {mbr_policy}"
            if not skip_ineligible_cv:
                raise ValueError(reason)
            skipped_cv[folder.name] = reason
            log.event("CONTRAST_CV_SKIPPED", reason, cv_group=folder.name)
            continue
        normalized, factors = _normalize_matrix(
            matrix_path, list(sample_rows), policy_rows
        )

        result_rows: list[dict[str, str]] = []
        excluded = 0
        selected_samples = [*condition_a_samples, *condition_b_samples]
        for row in normalized:
            # Complete-case filtering is strictly over the two contrasted groups.
            if any(not row[sample] for sample in selected_samples):
                excluded += 1
                continue

            values_a = [float(row[sample]) for sample in condition_a_samples]
            values_b = [float(row[sample]) for sample in condition_b_samples]
            test = welch_ttest_log2(values_a, values_b)
            result = {
                **row,
                "contrast_condition_a": condition_a,
                "contrast_condition_b": condition_b,
                "n_condition_a": str(len(values_a)),
                "n_condition_b": str(len(values_b)),
                "mean_log2_condition_a": _format_number(test.mean_log2_numerator),
                "mean_log2_condition_b": _format_number(test.mean_log2_denominator),
                "log2_fold_change": _format_number(test.log2_fold_change),
                "p_value": _format_number(test.p_value),
                "q_value": "",
                "significant": "false",
                "mbr_values_condition_a": str(sum(statuses.get((row["consensus_feature_id"], sample)) in {"mbr", "mbr_id"} for sample in condition_a_samples)),
                "mbr_values_condition_b": str(sum(statuses.get((row["consensus_feature_id"], sample)) in {"mbr", "mbr_id"} for sample in condition_b_samples)),
            }
            result_rows.append(result)
            tested_records.append((result, test.p_value))

        total_input_features += len(matrix_rows)
        total_excluded_features += excluded
        analyses.append({
            "cv_group": folder.name,
            "fields": [*matrix_fields, *derived_fields],
            "rows": result_rows,
            "normalization_factors": factors,
            "input_features": len(matrix_rows),
            "excluded_missing_features": excluded,
            "mbr_values_masked_before_normalization": masked,
            "participating_condition_a_samples": condition_a_samples,
            "participating_condition_b_samples": condition_b_samples,
        })

    # Each contrast has its own BH family, pooled over its testable CV features.
    q_values = benjamini_hochberg([p_value for _, p_value in tested_records])
    for (row, _), q_value in zip(tested_records, q_values):
        row["q_value"] = _format_number(q_value)
        row["significant"] = str(
            q_value <= q_threshold
            and abs(float(row["log2_fold_change"])) >= abs_log2fc_threshold
        ).lower()

    total_significant = 0
    per_cv_summary = {}
    for analysis in analyses:
        cv = analysis["cv_group"]
        destination = output_dir / cv
        rows = analysis["rows"]
        fields = analysis["fields"]
        write_tsv(destination / "differential_abundance.tsv", fields, rows)
        significant = [row for row in rows if row["significant"] == "true"]
        write_tsv(destination / "significant_features.tsv", fields, significant)
        write_tsv(
            destination / "normalization_factors.tsv",
            ["sample_id", "observed_features", "run_median", "global_median", "scale_factor"],
            analysis["normalization_factors"],
        )
        total_significant += len(significant)
        cv_summary = {
            "cv_group": cv,
            "input_features": analysis["input_features"],
            "excluded_missing_features": analysis["excluded_missing_features"],
            "mbr_values_masked_before_normalization": analysis["mbr_values_masked_before_normalization"],
            "tested_features_with_mbr": sum(int(row["mbr_values_condition_a"]) + int(row["mbr_values_condition_b"]) > 0 for row in rows),
            "features": len(rows),
            "tested_features": len(rows),
            "significant_features": len(significant),
            "participating_condition_a_samples": analysis["participating_condition_a_samples"],
            "participating_condition_b_samples": analysis["participating_condition_b_samples"],
        }
        per_cv_summary[cv] = cv_summary
        (destination / "summary.json").write_text(
            json.dumps(cv_summary, indent=2) + "\n", encoding="utf-8"
        )
        log.event(
            "DIFFERENTIAL_ABUNDANCE_CV_COMPLETE",
            "Normalized complete-case differential abundance written",
            cv_group=cv, features=len(rows), significant_features=len(significant),
        )

    summary = {
        "contrast": {
            "condition_a": condition_a,
            "condition_b": condition_b,
            "log2_fold_change_definition": (
                "mean(log2(normalized condition_a FeatureQuantity)) - "
                "mean(log2(normalized condition_b FeatureQuantity))"
            ),
        },
        "mbr_policy": mbr_policy,
        "preprocessing": {
            "normalization": "per-run median scaling within each CV",
            "global_median": "median of all observed positive intensities pooled across runs in the CV",
            "scale_factor": "global_median / run_median",
            "filter": "complete-case in all replicates of both contrasted conditions",
        },
        "test": "two-sided Welch's t-test on log2-transformed normalized FeatureQuantity",
        "multiple_testing": "Benjamini-Hochberg across complete-case features in all CV groups",
        "q_threshold": q_threshold,
        "abs_log2_fold_change_threshold": abs_log2fc_threshold,
        "input_alignment": str(alignment_dir),
        "input_features": total_input_features,
        "excluded_missing_features": total_excluded_features,
        "features": len(tested_records),
        "tested_features": len(tested_records),
        "significant_features": total_significant,
        "cv_groups": per_cv_summary,
        "skipped_cv_groups": skipped_cv,
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    log.event(
        "DIFFERENTIAL_ABUNDANCE_COMPLETE",
        "Median-normalized complete-case differential abundance complete",
        tested_features=len(tested_records), significant_features=total_significant,
    )
    return summary


def read_contrasts(path: Path, available_conditions: set[str]) -> list[dict[str, str]]:
    """Read an explicit pairwise contrast table, rejecting ambiguous identifiers."""
    path = Path(path)
    fields, rows = load_tsv(path, {"contrast_id", "condition_a", "condition_b"})
    if set(fields) != {"contrast_id", "condition_a", "condition_b"}:
        raise ValueError("contrast.tsv must contain exactly contrast_id, condition_a, condition_b")
    if not rows:
        raise ValueError(f"No contrasts defined in {path}")
    ids: set[str] = set()
    for line, row in enumerate(rows, 2):
        contrast_id = row["contrast_id"]
        if (
            not contrast_id
            or contrast_id in {".", ".."}
            or not all(char.isalnum() or char in "_-" for char in contrast_id)
            or "/" in contrast_id or "\\\\" in contrast_id
        ):
            raise ValueError(f"Invalid contrast_id on line {line}: {contrast_id!r}")
        if contrast_id in ids:
            raise ValueError(f"Duplicate contrast_id on line {line}: {contrast_id}")
        ids.add(contrast_id)
        if not row["condition_a"] or not row["condition_b"] or row["condition_a"] == row["condition_b"]:
            raise ValueError(f"Contrast {contrast_id} requires two distinct conditions")
        unknown = {row["condition_a"], row["condition_b"]} - available_conditions
        if unknown:
            raise ValueError(f"Unknown conditions in contrast {contrast_id}: {sorted(unknown)}")
    return rows


def analyze_alignment(
    experiment_dir: Path,
    alignment_dir: Path,
    output_dir: Path,
    log,
    *,
    contrasts_path: Path,
    q_threshold: float = 0.05,
    abs_log2fc_threshold: float = 0.58,
    skip_ineligible_cv: bool = False,
    mbr_policy: str = "direct-only",
) -> dict:
    """Apply every TSV-defined pairwise contrast independently.

    Within each contrast, BH correction pools all tested features across CVs.
    """
    experiment_dir = Path(experiment_dir).resolve()
    alignment_dir = Path(alignment_dir).resolve()
    output_dir = Path(output_dir).resolve()
    contrasts_path = Path(contrasts_path).resolve()
    conditions = _design_conditions(experiment_dir)
    if mbr_policy not in {"direct-only", "include-mbr"}:
        raise ValueError(f"Unknown MBR policy: {mbr_policy}")
    contrasts = read_contrasts(contrasts_path, set(conditions.values()))
    results: dict[str, dict] = {}
    for contrast in contrasts:
        contrast_id = contrast["contrast_id"]
        log.event(
            "CONTRAST_STARTED",
            "Starting pairwise differential-abundance contrast",
            contrast_id=contrast_id,
            condition_a=contrast["condition_a"],
            condition_b=contrast["condition_b"],
        )
        result = _analyze_contrast(
            experiment_dir, alignment_dir, output_dir / contrast_id, log,
            condition_a=contrast["condition_a"],
            condition_b=contrast["condition_b"],
            q_threshold=q_threshold,
            abs_log2fc_threshold=abs_log2fc_threshold,
            skip_ineligible_cv=skip_ineligible_cv, mbr_policy=mbr_policy,
        )
        results[contrast_id] = {
            "condition_a": contrast["condition_a"],
            "condition_b": contrast["condition_b"],
            "input_features": result["input_features"],
            "excluded_missing_features": result["excluded_missing_features"],
            "features": result["features"],
            "tested_features": result["tested_features"],
            "significant_features": result["significant_features"],
            "skipped_cv_groups": result["skipped_cv_groups"],
            "mbr_policy": mbr_policy,
            "tested_features_with_mbr": sum(v["tested_features_with_mbr"] for v in result["cv_groups"].values()),
            "mbr_values_masked_before_normalization": sum(v["mbr_values_masked_before_normalization"] for v in result["cv_groups"].values()),
        }
    summary = {
        "contrasts_file": str(contrasts_path),
        "input_alignment": str(alignment_dir),
        "test": "two-sided Welch's t-test on log2-transformed median-normalized FeatureQuantity",
        "multiple_testing": "Benjamini-Hochberg independently per contrast across all testable features in all CV groups",
        "q_threshold": q_threshold,
        "abs_log2_fold_change_threshold": abs_log2fc_threshold,
        "preprocessing": "per-CV per-run median normalization; complete-case features per contrast",
        "mbr_policy": mbr_policy,
        "contrast_count": len(results),
        "contrasts": results,
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    log.event("CONTRASTS_COMPLETE", "All requested contrasts completed", contrasts=len(results))
    return summary
