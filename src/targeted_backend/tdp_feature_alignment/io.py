"""Strict input adapters for the existing experimental design and CV manifests.

No custom alignment or feature grouping is performed in this module.
"""
from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
import csv
import math
from pathlib import Path

from tdp_experiment_design import read_experiment
from tdp_flashdeconv.faims import cv_name

REQUIRED_FEATURES = {"FeatureIndex", "MonoisotopicMass", "ApexRetentionTime", "FeatureQuantity", "Qscore2D"}
REQUIRED_MANIFEST = {"run_id", "cv_group", "cv_volts", "features_path", "centroided_mzml", "processing_status"}


@dataclass(frozen=True)
class InputRun:
    run_id: str
    sample_id: str
    condition: str
    replicate: str
    cv_group: str
    cv_volts: str
    features_path: Path
    manifest_path: Path
    spectra_path: Path


@dataclass(frozen=True)
class FeatureRecord:
    feature_id: str
    mass_da: float
    rt_min: float
    abundance: float
    qscore: float
    source: dict[str, str]


def load_tsv(path: Path, required: set[str]) -> tuple[list[str], list[dict[str, str]]]:
    if not path.is_file():
        raise FileNotFoundError(path)
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)) or not required.issubset(fields):
            raise ValueError(f"Invalid TSV columns in {path}: expected {sorted(required)}")
        rows = []
        for n, row in enumerate(reader, 2):
            if None in row:
                raise ValueError(f"Extra cells in {path}, line {n}")
            rows.append({k: (v or "").strip() for k, v in row.items()})
    return fields, rows


def _cv_key(value: str) -> str:
    if not value:
        return "no_cv"
    try:
        cv = float(Decimal(value))
    except (InvalidOperation, ValueError, OverflowError) as exc:
        raise ValueError(f"Invalid CV value {value!r}") from exc
    if not math.isfinite(cv):
        raise ValueError(f"Non-finite CV {value!r}")
    return cv_name(cv)


def load_inputs(experiment_dir: Path, results_root: Path) -> dict[str, list[InputRun]]:
    """Resolve one manifest per MS1 acquisition; group strictly by CV identity."""
    experiment_dir = experiment_dir.resolve()
    results_root = results_root.resolve()
    experiment = read_experiment(experiment_dir)
    design_by_path = {row["Spectra_Filepath"]: row for row in experiment.design_rows}
    if len(design_by_path) != len(experiment.design_rows):
        raise ValueError("Duplicate mzML path in design.tsv")
    runs = []
    seen_run_ids = set()
    for metadata in experiment.run_rows:
        if metadata["acquisition_type"] != "MS1_ONLY":
            continue
        run_id = metadata["run_id"]
        if not run_id or run_id in seen_run_ids:
            raise ValueError(f"Duplicate or empty run_id: {run_id!r}")
        seen_run_ids.add(run_id)
        design = design_by_path.get(metadata["mzml_path"])
        if design is None or design["Sample"] != metadata["sample_id"]:
            raise ValueError(f"MS1 run {run_id} does not match design.tsv")
        results_dir = metadata.get("results_dir", "")
        if results_dir:
            manifest = (experiment_dir / results_dir / "cv_groups.tsv").resolve()
        else:
            manifest = (results_root / run_id / "cv_groups.tsv").resolve()
        _, groups = load_tsv(manifest, REQUIRED_MANIFEST)
        if not groups:
            raise ValueError(f"Empty CV manifest: {manifest}")
        seen_cvs = set()
        for group in groups:
            if group["processing_status"] != "complete":
                raise ValueError(f"Incomplete CV group for {run_id}: {group}")
            if group["run_id"] != run_id:
                raise ValueError(f"Manifest run_id mismatch: {group['run_id']} != {run_id}")
            key = _cv_key(group["cv_volts"])
            if key != group["cv_group"] or key in seen_cvs:
                raise ValueError(f"Invalid/duplicate CV group in {manifest}: {group['cv_group']}")
            seen_cvs.add(key)
            relative = Path(group["features_path"])
            if not relative.as_posix() or relative.is_absolute() or "\\" in str(relative):
                raise ValueError(f"Expected relative features_path in {manifest}")
            features = (manifest.parent / relative).resolve()
            if not features.is_file():
                raise FileNotFoundError(f"Missing FLASHDeconv features: {features}")
            runs.append(InputRun(run_id, metadata["sample_id"],
                                 design["MSstats_Condition"], design["MSstats_BioReplicate"],
                                 key, group["cv_volts"], features, manifest,
                                 (manifest.parent / group["centroided_mzml"]).resolve()))
    if not runs:
        raise ValueError("No complete MS1 CV groups found in experiment")
    grouped: dict[str, list[InputRun]] = {}
    for run in runs:
        grouped.setdefault(run.cv_group, []).append(run)
    for cv in grouped:
        grouped[cv].sort(key=lambda r: (r.sample_id, r.run_id))
    return dict(sorted(grouped.items()))


def load_features(path: Path, *, min_qscore: float = 0.0) -> tuple[list[str], list[FeatureRecord]]:
    fields, rows = load_tsv(path, REQUIRED_FEATURES)
    seen = set()
    features = []
    for n, row in enumerate(rows, 2):
        fid = row["FeatureIndex"]
        if not fid or not fid.isdecimal() or fid in seen:
            raise ValueError(f"Missing/duplicate FeatureIndex in {path}, line {n}")
        seen.add(fid)
        try:
            mass, rt, quantity, qscore = (float(row[k]) for k in
                ("MonoisotopicMass", "ApexRetentionTime", "FeatureQuantity", "Qscore2D"))
        except ValueError as exc:
            raise ValueError(f"Invalid feature values in {path}, line {n}") from exc
        if not all(map(math.isfinite, (mass, rt, quantity, qscore))) or mass <= 0 or rt < 0 or quantity < 0 or not 0 <= qscore <= 1:
            raise ValueError(f"Nonfinite/out-of-range feature values: {path}, line {n}")
        if qscore >= min_qscore and quantity > 0:
            features.append(FeatureRecord(fid, mass, rt, quantity, qscore, row))
    return fields, features


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)