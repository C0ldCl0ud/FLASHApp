"""Pure-Python experimental-design data model for OpenMS and future web UIs.

No filesystem discovery, serialization or validation here depends on Streamlit,
pyOpenMS, CLI state or the FLASHDeconv/inclusion-list branches.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass, field
from datetime import date
import json
import math
import os
from pathlib import Path
import re
from tempfile import NamedTemporaryFile

DESIGN_COLUMNS = (
    "Fraction_Group", "Fraction", "Spectra_Filepath", "Label", "Sample",
    "MSstats_Condition", "MSstats_BioReplicate",
)
RUN_COLUMNS = (
    "run_id", "sample_id", "acquisition_type", "raw_path", "mzml_path",
    "mzml_status", "faims_cv_volts", "injection_volume_ul", "run_duration_min",
    "instrument", "method", "acquisition_date", "batch", "results_dir",
    "parent_run_id",
)
MAP_COLUMNS = ("file_stem", "sample_id", "condition", "biological_replicate")
ACQUISITION_TYPES = {"MS1_ONLY", "TARGETED_MS2", "UNKNOWN"}


@dataclass
class Experiment:
    """UI-ready and serializable plain-string tables, not a pyOpenMS object."""
    design_rows: list[dict[str, str]] = field(default_factory=list)
    run_rows: list[dict[str, str]] = field(default_factory=list)


@dataclass(frozen=True)
class DiscoveredRun:
    stem: str
    raw: Path | None = None
    mzml: Path | None = None


@dataclass(frozen=True)
class Issue:
    severity: str
    code: str
    message: str
    table: str = ""
    row: int | None = None

    def as_dict(self) -> dict:
        return dict(severity=self.severity, code=self.code, message=self.message,
                    table=self.table, row=self.row)


@dataclass
class ValidationReport:
    issues: list[Issue] = field(default_factory=list)

    @property
    def valid(self) -> bool:
        return not any(issue.severity == "error" for issue in self.issues)

    def as_dict(self) -> dict:
        return {"valid": self.valid,
                "errors": sum(i.severity == "error" for i in self.issues),
                "warnings": sum(i.severity == "warning" for i in self.issues),
                "issues": [i.as_dict() for i in self.issues]}


def _relative(path: Path, root: Path) -> str:
    """Use design-directory-relative POSIX paths across CLI and workspace UIs."""
    return Path(os.path.relpath(path.resolve(), root.resolve())).as_posix()


def discover_runs(directory: Path, *, recursive: bool = True) -> list[DiscoveredRun]:
    """Pair .raw/.mzML by case-insensitive stem; reject ambiguous duplicate stems."""
    directory = Path(directory).expanduser().resolve()
    if not directory.is_dir():
        raise ValueError(f"Input directory does not exist: {directory}")
    paths = directory.rglob("*") if recursive else directory.iterdir()
    grouped: dict[str, dict[str, Path | str]] = {}
    for path in paths:
        if not path.is_file() or path.suffix.lower() not in {".raw", ".mzml"}:
            continue
        key = path.stem.casefold()
        ext = path.suffix.lower()
        group = grouped.setdefault(key, {"stem": path.stem})
        if ext in group:
            raise ValueError(
                f"Ambiguous {ext} files for stem '{path.stem}': "
                f"{group[ext]} and {path}; organize or rename inputs before init")
        group[ext] = path
    return [DiscoveredRun(stem=str(group["stem"]), raw=group.get(".raw"),
                          mzml=group.get(".mzml"))
            for _, group in sorted(grouped.items())]


def ecoli_sample_for(stem: str) -> tuple[str, str, str] | None:
    """Sample suffixes are used ONLY when the named preset was selected."""
    match = re.search(r"(?:^|[_-])(AA|AB|AC|AD|GA|GB|GC|GD)$", stem, re.IGNORECASE)
    if not match:
        return None
    sample_id = match.group(1).upper()
    order = "A" if sample_id.startswith("A") else "G"
    condition = "acetate" if order == "A" else "glucose"
    replicate = str("ABCD".index(sample_id[1]) + (1 if order == "A" else 5))
    return sample_id, condition, replicate


def _acquisition_type(stem: str) -> str:
    ms1 = re.search(r"(?:^|[_-])MS1(?:[_-]|$)", stem, re.IGNORECASE) is not None
    ms2 = re.search(r"(?:^|[_-])MS2(?:[_-]|$)", stem, re.IGNORECASE) is not None
    if ms1 and not ms2:
        return "MS1_ONLY"
    if ms2 and not ms1:
        return "TARGETED_MS2"
    return "UNKNOWN"


def read_sample_map(path: Path) -> dict[str, tuple[str, str, str]]:
    rows = _read_tsv(Path(path), MAP_COLUMNS)
    result: dict[str, tuple[str, str, str]] = {}
    for index, row in enumerate(rows, 2):
        stem = row["file_stem"].casefold()
        values = (row["sample_id"], row["condition"], row["biological_replicate"])
        if not stem or any(not x for x in values):
            raise ValueError(f"sample-map line {index}: all fields must be populated")
        if stem in result:
            raise ValueError(f"sample-map line {index}: duplicate file_stem {stem}")
        result[stem] = values
    return result


def build_template(runs: list[DiscoveredRun], output_dir: Path, *,
                   preset: str | None = None,
                   sample_map: dict[str, tuple[str, str, str]] | None = None) -> Experiment:
    """Assign biological identities only from an explicit preset or mapping.

    Missing mzML is represented by an expected path with mzml_status=pending.
    Such paths do NOT imply that conversion has already happened.
    """
    if (preset is None) == (sample_map is None):
        raise ValueError("Specify exactly one of preset or sample_map")
    if preset is not None and preset != "ecoli-aa-gd":
        raise ValueError(f"Unknown preset: {preset}")
    if not runs:
        raise ValueError("No .raw or .mzML acquisitions found")
    root = Path(output_dir).expanduser().resolve()
    design, metadata = [], []
    unresolved = []
    used_ids: set[str] = set()
    for run in sorted(runs, key=lambda x: x.stem.casefold()):
        match = ecoli_sample_for(run.stem) if preset else sample_map.get(run.stem.casefold())
        if match is None:
            unresolved.append(run.stem)
            continue
        sample_id, condition, replicate = match
        run_id = re.sub(r"[^a-zA-Z0-9_.-]+", "_", run.stem).strip("._-")
        if not run_id or run_id.casefold() in used_ids:
            raise ValueError(f"Non-unique run_id derived from filename: {run.stem}")
        used_ids.add(run_id.casefold())
        acq_type = _acquisition_type(run.stem)
        mzml = run.mzml or (run.raw.with_suffix(".mzML") if run.raw else None)
        if mzml is None:
            raise ValueError(f"No source file for run {run.stem}")
        values = dict.fromkeys(RUN_COLUMNS, "")
        values.update(run_id=run_id, sample_id=sample_id,
                      acquisition_type=acq_type,
                      raw_path=_relative(run.raw, root) if run.raw else "",
                      mzml_path=_relative(mzml, root),
                      mzml_status="present" if run.mzml else "pending")
        metadata.append(values)
        if acq_type == "MS1_ONLY":
            design.append(dict(zip(DESIGN_COLUMNS, (
                str(len(design) + 1), "1", values["mzml_path"], "1",
                sample_id, condition, replicate,
            ))))
    if unresolved:
        raise ValueError(
            "No biological assignment for: " + ", ".join(unresolved) +
            ". Use a matching preset or provide a sample map; nothing was inferred.")
    if sample_map is not None:
        unexpected = sorted(set(sample_map) - {r.stem.casefold() for r in runs})
        if unexpected:
            raise ValueError("sample-map entries without acquired files: " + ", ".join(unexpected))
    return Experiment(design, metadata)


def _read_tsv(path: Path, required: tuple[str, ...], *, allow_extra: bool = True) -> list[dict[str, str]]:
    try:
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fields = reader.fieldnames
            if not fields:
                raise ValueError(f"Missing TSV header: {path}")
            if len(set(fields)) != len(fields) or any(not f for f in fields):
                raise ValueError(f"Duplicate/empty column header in {path}")
            missing = set(required) - set(fields)
            if not allow_extra and set(fields) != set(required):
                raise ValueError(f"OpenMS design.tsv must have exactly {list(required)}; got {fields}")
            if missing:
                raise ValueError(f"Missing columns in {path}: {', '.join(sorted(missing))}")
            rows = []
            for i, raw in enumerate(reader, 2):
                if None in raw:
                    raise ValueError(f"Extra TSV cells in {path} line {i}")
                rows.append({k: v.strip() for k, v in raw.items() if k is not None})
    except csv.Error as exc:
        raise ValueError(f"Malformed TSV {path}: {exc}") from exc
    return rows


def read_experiment(directory: Path) -> Experiment:
    directory = Path(directory)
    return Experiment(_read_tsv(directory / "design.tsv", DESIGN_COLUMNS, allow_extra=False),
                      _read_tsv(directory / "run_metadata.tsv", RUN_COLUMNS))


def _write_tsv(path: Path, columns: tuple[str, ...], rows: list[dict[str, str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, columns, delimiter="\t", lineterminator="\n",
                                extrasaction="raise")
        writer.writeheader()
        writer.writerows(rows)


def write_experiment(experiment: Experiment, directory: Path, *, force: bool = False) -> None:
    """Write both files; existing files are not silently overwritten."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    target_design = directory / "design.tsv"
    target_metadata = directory / "run_metadata.tsv"
    if not force and (target_design.exists() or target_metadata.exists()):
        raise FileExistsError("Design files already exist; pass --force to replace")
    # Strict columns for OpenMS; run metadata may have extra user fields.
    additions = sorted(set().union(*(set(r) for r in experiment.run_rows)) - set(RUN_COLUMNS)) if experiment.run_rows else []
    tmp = []
    try:
        for columns, rows in [(DESIGN_COLUMNS, experiment.design_rows),
                              (RUN_COLUMNS + tuple(additions), experiment.run_rows)]:
            with NamedTemporaryFile(prefix=".experiment-", dir=directory,
                                    delete=False) as handle:
                path = Path(handle.name)
            tmp.append(path)
            _write_tsv(path, columns, rows)
        os.replace(tmp[0], target_design)
        os.replace(tmp[1], target_metadata)
    finally:
        for path in tmp:
            path.unlink(missing_ok=True)


def _number(text: str, *, positive: bool = False) -> bool:
    try:
        value = float(text)
    except (ValueError, TypeError):
        return False
    return math.isfinite(value) and (not positive or value > 0)


def _path_problem(text: str, expected_ext: str | None = None) -> str | None:
    if not text:
        return "missing relative path"
    if Path(text).is_absolute() or re.match(r"^[A-Za-z]:[\\/]", text):
        return "absolute path is not portable; use a path relative to design.tsv"
    if "\\" in text:
        return "use POSIX separators ('/') for portable workspace paths"
    if expected_ext is not None and not text.lower().endswith(expected_ext):
        return f"expected a {expected_ext} file"
    return None


def validate_experiment(experiment: Experiment, directory: Path, *,
                        mode: str = "draft") -> ValidationReport:
    """Check OpenMS one-table invariants, run relationships and file readiness.

    This is an application validator, not a substitute for OpenMS parser tests.
    mode='draft' accepts expected/unconverted mzML paths with warnings.
    mode='ready' requires physical MS1 mzML files.
    """
    if mode not in {"draft", "ready"}:
        raise ValueError("mode must be 'draft' or 'ready'")
    directory = Path(directory).expanduser().resolve()
    report = ValidationReport()

    def add(severity, code, message, table="", row=None):
        report.issues.append(Issue(severity, code, message, table, row))

    design = experiment.design_rows
    runs = experiment.run_rows
    if not design:
        add("warning" if runs and mode == "draft" else "error", "NO_MS1_ROWS",
            "No MS1 rows in OpenMS design.tsv", "design")
    design_by_path: dict[str, dict[str, str]] = {}
    fractions: set[int] = set()
    triples, file_labels, group_sample = set(), set(), {}
    samples: dict[str, tuple[str, str]] = {}
    replicate_owners: dict[str, str] = {}
    for n, row in enumerate(design, 2):
        table = "design"
        extra = set(row) - set(DESIGN_COLUMNS)
        if extra:
            add("error", "UNEXPECTED_DESIGN_FACTOR",
                f"Unsupported columns may alter OpenMS condition grouping: {sorted(extra)}", table, n)
        sample = row.get("Sample", "")
        cond = row.get("MSstats_Condition", "")
        bio = row.get("MSstats_BioReplicate", "")
        for name, value in [("Sample", sample), ("MSstats_Condition", cond),
                            ("MSstats_BioReplicate", bio)]:
            if not value:
                add("error", "MISSING_FIELD", f"Missing {name}", table, n)
        nums = []
        for name in ("Fraction_Group", "Fraction", "Label"):
            value = row.get(name, "")
            if not value.isdecimal() or int(value) <= 0:
                add("error", "INVALID_INTEGER", f"{name} must be a positive integer", table, n)
                nums.append(None)
            else:
                nums.append(int(value))
        group, fraction, label = nums
        if group is not None:
            fractions.add(group)
            prev = group_sample.setdefault(group, sample)
            if prev != sample:
                add("error", "GROUP_SAMPLE_MISMATCH",
                    f"Fraction group {group} contains multiple samples", table, n)
        if None not in nums:
            triple = tuple(nums)
            if triple in triples:
                add("error", "DUPLICATE_FRACTION", "Duplicate (group, fraction, label)", table, n)
            triples.add(triple)
            if fraction != 1 or label != 1:
                add("error", "NOT_LABEL_FREE", "v1 supports only unfractionated, label-free MS1", table, n)
        path = row.get("Spectra_Filepath", "")
        problem = _path_problem(path, ".mzml")
        if problem:
            add("error", "INVALID_MZML_PATH", problem, table, n)
        else:
            if (path, label) in file_labels:
                add("error", "DUPLICATE_SPECTRA", f"Repeated spectra/label: {path}", table, n)
            file_labels.add((path, label))
            if path in design_by_path:
                add("error", "DUPLICATE_SPECTRA", f"Repeated MS1 mzML path: {path}", table, n)
            design_by_path[path] = row
            if mode == "ready" and not (directory / path).resolve().is_file():
                add("error", "MZML_NOT_FOUND", f"Missing MS1 mzML: {path}", table, n)
            elif mode == "draft" and not (directory / path).resolve().is_file():
                add("warning", "MZML_PENDING", f"MS1 mzML not found yet: {path}", table, n)
        if sample:
            prev = samples.setdefault(sample, (cond, bio))
            if prev != (cond, bio):
                add("error", "SAMPLE_METADATA_CONFLICT",
                    f"Sample {sample} has conflicting condition/replicate annotations", table, n)
            if bio:
                owner = replicate_owners.setdefault(bio, sample)
                if owner != sample:
                    add("error", "REPLICATE_REUSED",
                        f"Biological replicate {bio} reused for different samples: {owner}, {sample}", table, n)
    if fractions and fractions != set(range(1, max(fractions) + 1)):
        add("error", "FRACTION_GROUP_GAP", "Fraction groups must start at 1 without gaps", "design")

    run_ids: dict[str, dict[str, str]] = {}
    spectra_to_run: dict[str, dict[str, str]] = {}
    for n, row in enumerate(runs, 2):
        table = "run_metadata"
        rid = row.get("run_id", "")
        sample = row.get("sample_id", "")
        typ = row.get("acquisition_type", "")
        if not rid or not sample:
            add("error", "MISSING_FIELD", "run_id and sample_id are required", table, n)
        if rid in run_ids:
            add("error", "DUPLICATE_RUN_ID", f"Duplicate run_id: {rid}", table, n)
        elif rid:
            run_ids[rid] = row
        if typ not in ACQUISITION_TYPES:
            add("error", "INVALID_ACQUISITION_TYPE", f"Invalid acquisition_type: {typ}", table, n)
        if typ == "UNKNOWN":
            add("warning", "UNKNOWN_ACQUISITION", f"Review MS1/MS2 type for run: {rid}", table, n)
        if sample and sample not in samples:
            add("warning", "SAMPLE_WITHOUT_MS1", f"Sample {sample} has no MS1 design row", table, n)
        raw = row.get("raw_path", "")
        mzml = row.get("mzml_path", "")
        for col, p, extension in (("raw_path", raw, ".raw"), ("mzml_path", mzml, ".mzml")):
            if not p and col == "raw_path":
                continue
            problem = _path_problem(p, extension)
            if problem:
                add("error", "INVALID_SOURCE_PATH", f"{col}: {problem}", table, n)
        if not raw and not mzml:
            add("error", "NO_SOURCE", "Missing RAW and mzML paths", table, n)
        if mzml:
            if mzml in spectra_to_run:
                add("error", "DUPLICATE_MZML", f"mzML path assigned to multiple runs: {mzml}", table, n)
            spectra_to_run[mzml] = row
        status = row.get("mzml_status", "")
        if status not in {"present", "pending"}:
            add("error", "INVALID_STATUS", "mzml_status must be present or pending", table, n)
        exists = bool(mzml) and (directory / mzml).resolve().is_file()
        if status == "present" and not exists:
            add("error" if mode == "ready" and typ == "MS1_ONLY" else "warning",
                "MZML_STATUS_STALE", "Marked present but mzML missing", table, n)
        if status == "pending" and exists:
            add("warning", "MZML_STATUS_STALE", "mzML exists but metadata still says pending", table, n)
        if typ == "MS1_ONLY":
            linked = design_by_path.get(mzml)
            if linked is None:
                add("error", "MS1_NOT_IN_DESIGN", f"MS1 run {rid} is missing in design.tsv", table, n)
            elif linked.get("Sample") != sample:
                add("error", "MS1_SAMPLE_MISMATCH", f"MS1 run {rid} sample differs from design.tsv", table, n)
        if typ == "TARGETED_MS2" and mode == "ready":
            if not any((directory / p).resolve().is_file() for p in (raw, mzml) if p):
                add("error", "MS2_FILE_NOT_FOUND", f"No source file found for MS2 run {rid}", table, n)
        cv = row.get("faims_cv_volts", "")
        if cv:
            try:
                array = json.loads(cv)
                if not isinstance(array, list) or any(isinstance(v, bool) or not isinstance(v, (int, float))
                                                      or not math.isfinite(v) for v in array):
                    raise ValueError("expected JSON array of finite numeric voltages")
            except (json.JSONDecodeError, ValueError, TypeError) as exc:
                add("error", "INVALID_FAIMS", f"Invalid faims_cv_volts: {exc}", table, n)
        for col in ("injection_volume_ul", "run_duration_min"):
            value = row.get(col, "")
            if value and not _number(value, positive=True):
                add("error", "INVALID_POSITIVE_NUMBER", f"{col} must be finite and positive", table, n)
        if row.get("acquisition_date", ""):
            try:
                if not re.fullmatch(r"\d{4}-\d{2}-\d{2}", row["acquisition_date"]):
                    raise ValueError("not an ISO extended date")
                date.fromisoformat(row["acquisition_date"])
            except ValueError:
                add("error", "INVALID_DATE", "Expected YYYY-MM-DD acquisition_date", table, n)
        results_dir = row.get("results_dir", "")
        if results_dir and _path_problem(results_dir):
            add("error", "INVALID_RESULTS_PATH", f"results_dir: {_path_problem(results_dir)}", table, n)
        if row.get("parent_run_id", "") and typ != "TARGETED_MS2":
            add("error", "INVALID_PARENT_LINK", "Only MS2 runs can have parent_run_id", table, n)
    for n, row in enumerate(runs, 2):
        parent = row.get("parent_run_id", "")
        if parent:
            p = run_ids.get(parent)
            if p is None or p.get("acquisition_type") != "MS1_ONLY" or p.get("sample_id") != row.get("sample_id"):
                add("error", "INVALID_PARENT_LINK", f"MS2 parent must reference an MS1 run of the same sample: {parent}",
                    "run_metadata", n)
    for path, row in design_by_path.items():
        item = spectra_to_run.get(path)
        if item is None or item.get("acquisition_type") != "MS1_ONLY" or item.get("sample_id") != row.get("Sample"):
            add("error", "DESIGN_NOT_IN_METADATA", f"MS1 design row has no matching run: {path}", "design")
    return report