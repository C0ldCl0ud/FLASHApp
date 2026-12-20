"""Lossless export of FLASHQuant's native consensus columns to sample abundances.

This is a FORMAT ADAPTER, not feature matching. In the published upstream
ConsensusFeatureGroupDetector, output consensus groups require every input run.
Therefore sparse occurrence classes must never be interpreted as zero from its
complete-case output. A sparse-aware native future version can be supported by
this parser without modifying the cross-run matching algorithm.
"""
from __future__ import annotations

from collections import Counter
import csv
import json
import math
from pathlib import Path

from .io import load_tsv, write_tsv

NATIVE_COLUMNS = {"ConsensusFeatureGroupIndex", "AvgMonoisotopicMass", "AvgApexRetentionTime"}
ABSENT = {"", "NA", "N/A", "nan", "NaN", "null", "NULL", "-1"}


def _run_order(path: Path) -> list[dict[str, str]]:
    _, rows = load_tsv(path, {"run_id", "sample_id", "condition", "biological_replicate"})
    if not rows:
        raise ValueError(f"Run order has no runs: {path}")
    for field in ("run_id", "sample_id", "condition", "biological_replicate"):
        values = [r[field] for r in rows]
        if any(not value for value in values) or len(set(values)) != len(values) and field in ("run_id", "sample_id", "biological_replicate"):
            raise ValueError(f"Blank/duplicate {field} in {path}; aggregate technical repeats separately")
    return rows


def _quantity(text: str, *, required: bool) -> float | None:
    if text in ABSENT:
        if required:
            raise ValueError("Matched feature has no finite positive abundance")
        return None
    try:
        value = float(text)
    except ValueError as exc:
        raise ValueError(f"Invalid abundance {text!r}") from exc
    if not math.isfinite(value) or (required and value <= 0) or value < 0:
        raise ValueError(f"Nonfinite or invalid abundance {text!r}")
    return value


def _index(text: str) -> str | None:
    if text in ABSENT:
        return None
    if not text.isdecimal():
        raise ValueError(f"Invalid feature index: {text!r}")
    return str(int(text))


def _pattern(found: dict[str, int], total: dict[str, int]) -> str:
    """Mutually exclusive detection patterns; absence is not zero abundance."""
    observed = sum(found.values())
    possible = sum(total.values())
    if observed == possible:
        return "all_samples"
    full = [c for c in total if found[c] == total[c]]
    partial = [c for c in total if 0 < found[c] < total[c]]
    if len(full) == 1 and all(found[c] == 0 for c in total if c != full[0]):
        return "condition_specific_complete"
    if partial and len(partial) == len(total):
        return "missing_within_all_conditions"
    if len(partial) == 1:
        return "missing_within_one_condition"
    return "other_pattern"


def export_consensus_matrix(consensus: Path, run_order: Path, output_dir: Path,
                            *, native_complete_only: bool = True,
                            expected_samples: dict[str, str] | None = None) -> dict:
    """Export native FLASHQuant TSV; never infer absent proteoforms from strict consensus.

    When native_complete_only=True (published detector), all requested incomplete
    detection statistics are declared not_evaluable. Parsing sparse records is
    supported for future native FLASHQuant output that explicitly retains them.
    """
    runs = _run_order(Path(run_order))
    names = [r["sample_id"] for r in runs]
    observed_conditions = {r["sample_id"]: r["condition"] for r in runs}
    if expected_samples is None:
        expected_samples = dict(observed_conditions)
    if any(sample not in expected_samples or expected_samples[sample] != condition
           for sample, condition in observed_conditions.items()):
        raise ValueError("Run order sample/condition does not match experimental design")
    unmeasured_cv_samples = sorted(set(expected_samples) - set(names))
    study_cv_coverage_complete = not unmeasured_cv_samples
    fields, rows = load_tsv(Path(consensus), NATIVE_COLUMNS)
    expected = ( {f"AbundanceInFile{i}" for i in range(len(runs))} |
                 {f"FeatureGroupIndexInFile{i}" for i in range(len(runs))} )
    if not expected.issubset(fields):
        raise ValueError(f"FLASHQuant schema incompatible with run_order ({len(runs)} runs): missing {sorted(expected-set(fields))}")
    # Reject column counts that silently indicate a different number of input runs.
    numbered = {k for k in fields if k.startswith(("AbundanceInFile", "FeatureGroupIndexInFile"))}
    if numbered != expected:
        raise ValueError(f"FLASHQuant input-order mismatch: unexpected native sample columns {sorted(numbered-expected)}")
    if len(set(r["condition"] for r in runs)) < 1:
        raise ValueError("No biological condition information")
    conditions = list(dict.fromkeys(r["condition"] for r in runs))
    totals = Counter(r["condition"] for r in runs)
    counts = Counter()
    per_condition = {condition: {"complete": 0, "partial": 0, "absent": 0} for condition in conditions}
    exclusive_complete = Counter()
    partial_one = Counter()
    ids: set[str] = set()
    linked_features: list[set[str]] = [set() for _ in runs]
    matrix_rows: list[dict[str, str]] = []
    membership_rows: list[dict[str, str]] = []
    detection_rows: list[dict[str, str]] = []
    for number, row in enumerate(rows, 2):
        feature_id = _index(row["ConsensusFeatureGroupIndex"])
        if feature_id is None or feature_id in ids:
            raise ValueError(f"Missing/duplicate consensus feature ID at line {number}")
        ids.add(feature_id)
        try:
            mass = float(row["AvgMonoisotopicMass"])
            rt_seconds = float(row["AvgApexRetentionTime"])
        except ValueError as exc:
            raise ValueError(f"Invalid consensus mass/RT on line {number}") from exc
        if not math.isfinite(mass) or mass <= 0 or not math.isfinite(rt_seconds):
            raise ValueError(f"Invalid native consensus mass/RT at line {number}")
        quantities: list[float | None] = []
        indices: list[str | None] = []
        for i, run in enumerate(runs):
            index = _index(row[f"FeatureGroupIndexInFile{i}"])
            amount = _quantity(row[f"AbundanceInFile{i}"], required=index is not None)
            if index is None:
                # Optional zero-as-placeholder is *only* valid with absent index.
                if amount not in (None, 0.0):
                    raise ValueError(f"Unmatched index with nonzero abundance in row {number}, run {i}")
                amount = None
            else:
                if index in linked_features[i]:
                    raise ValueError(f"Input feature {index} assigned twice in run {run['run_id']}")
                linked_features[i].add(index)
            indices.append(index)
            quantities.append(amount)
        if all(v is None for v in quantities):
            raise ValueError(f"Consensus {feature_id} contains no observed features")
        if native_complete_only and any(v is None for v in quantities):
            raise ValueError("Published native FLASHQuant output is complete-case only, but a sparse consensus row was found. "
                             "Confirm whether the detector was modified before exporting incomplete patterns.")
        present = Counter(r["condition"] for r, q in zip(runs, quantities) if q is not None)
        category = _pattern(present, totals)
        counts[category] += 1
        if category == "condition_specific_complete":
            exclusive_complete[next(c for c in conditions if present[c] == totals[c])] += 1
        elif category == "missing_within_one_condition":
            partial_one[next(c for c in conditions if 0 < present[c] < totals[c])] += 1
        for condition in conditions:
            n = present[condition]
            per_condition[condition]["absent" if n == 0 else "complete" if n == totals[condition] else "partial"] += 1
        common = {"consensus_feature_id":feature_id,
                  "avg_monoisotopic_mass_da":str(mass),
                  "avg_aligned_rt_min":str(rt_seconds / 60.0)}
        matrix_rows.append({**common, **{name: "" if q is None else str(q) for name, q in zip(names, quantities)}})
        for run, index, amount in zip(runs, indices, quantities):
            membership_rows.append({"consensus_feature_id":feature_id, "run_id":run["run_id"],
                                    "sample_id":run["sample_id"], "condition":run["condition"],
                                    "biological_replicate":run["biological_replicate"],
                                    "source_feature_index":"" if index is None else index,
                                    "feature_quantity":"" if amount is None else str(amount),
                                    "detected":str(index is not None).lower()})
        detection_rows.append({**common,"detection_pattern":category,
                               "detected_total":str(sum(v is not None for v in quantities)),
                               "replicates_total":str(len(runs)),
                               "condition_specific_for":(next((c for c in conditions if category == "condition_specific_complete" and present[c] == totals[c]), "")),
                               "partial_missing_in":(",".join(c for c in conditions if 0 < present[c] < totals[c])),
                               **{f"detected_{condition}":str(present[condition]) for condition in conditions},
                               **{f"total_{condition}":str(totals[condition]) for condition in conditions}})
    output_dir = Path(output_dir)
    matrix_fields = ["consensus_feature_id", "avg_monoisotopic_mass_da", "avg_aligned_rt_min", *names]
    member_fields = ["consensus_feature_id", "run_id", "sample_id", "condition", "biological_replicate", "source_feature_index", "feature_quantity", "detected"]
    pattern_fields = ["consensus_feature_id", "avg_monoisotopic_mass_da", "avg_aligned_rt_min",
                      "detection_pattern", "detected_total", "replicates_total",
                      "condition_specific_for", "partial_missing_in",
                      *[f"detected_{c}" for c in conditions], *[f"total_{c}" for c in conditions]]
    write_tsv(output_dir / "abundance_matrix.tsv", matrix_fields, matrix_rows)
    write_tsv(output_dir / "feature_membership.tsv", member_fields, membership_rows)
    write_tsv(output_dir / "detection_patterns.tsv", pattern_fields, detection_rows)
    categories = ("all_samples", "condition_specific_complete", "missing_within_one_condition",
                  "missing_within_all_conditions", "other_pattern")
    # Do NOT count '0' for missing classes when native tool excludes such rows.
    evaluable = not native_complete_only and study_cv_coverage_complete
    report = {
        "consensus_features":len(matrix_rows),
        "runs":len(runs),
        "samples":names,
        "condition_sizes":dict(totals),
        "expected_study_samples":dict(expected_samples),
        "unmeasured_cv_samples":unmeasured_cv_samples,
        "study_cv_coverage_complete":study_cv_coverage_complete,
        "participating_sample_pattern_counts":dict(counts),
        "matrix_values":"native consensus abundance; no additional normalization or imputation",
        "absence_semantics":"blank means no native matched feature; never a zero-intensity measurement",
        "native_consensus_policy":"complete_only" if native_complete_only else "retains_partial",
        "detection_statistics_evaluable":evaluable,
        "pattern_counts":{name: (counts[name] if (evaluable or
                             (name == "all_samples" and study_cv_coverage_complete)) else None) for name in categories},
        "per_condition_detection_counts": per_condition if evaluable else None,
        "condition_specific_complete_by_condition":dict(exclusive_complete) if evaluable else None,
        "missing_within_one_condition_by_condition":dict(partial_one) if evaluable else None,
        "warnings":([
            "Published FLASHQuant outputs complete-case groups only. Missingness classes are not evaluable (null is not zero)."
        ] if native_complete_only else []) + ([
            "Not every biological sample has this CV acquisition. Missing CV measurements are not undetected features; study-wide pattern counts are not evaluable."
        ] if unmeasured_cv_samples else []),
    }
    (output_dir / "detection_summary.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report