"""Serializable planned sample rows for the FLASHApp run parameter snapshot."""
import csv
from pathlib import Path
import re

COLUMNS = ["file", "condition", "replicate", "sample_id"]


def normalize_rows(value):
    # Migrate the former text input without discarding existing user data.
    if isinstance(value, str):
        result = []
        for line in csv.reader(value.splitlines()):
            if not line or not any(line):
                continue
            if len(line) != 4:
                raise ValueError("Existing sample row must contain RAW name, sample ID, condition and replicate")
            name, sample, condition, rep = line
            result.append(dict(file=name, condition=condition, replicate=rep, sample_id=sample))
        value = result
    rows = []
    for row in value or []:
        file = str(row.get("file") or "").strip()
        condition = str(row.get("condition") or "").strip()
        sample = str(row.get("sample_id") or "").strip()
        rep = row.get("replicate")
        if not (file or condition or sample or rep is not None):
            continue
        if rep not in (None, ""):
            number = float(rep)
            if not number.is_integer() or number < 1:
                raise ValueError("Replicate must be a positive integer")
            rep = int(number)
        else:
            rep = None
        rows.append(dict(file=file, condition=condition, replicate=rep, sample_id=sample))
    return rows


def align_recorded_rows(value, paths, legacy=()):
    names = [Path(p).name for p in paths]
    if len({Path(n).stem.casefold() for n in names}) != len(names):
        raise ValueError("Selected acquisitions must have unique filename stems")
    previous = {r["file"]: r for r in normalize_rows(value)}
    old = {r["file"]: r for r in legacy}
    return [previous.get(name, dict(file=name, condition=old.get(name, {}).get("condition", ""),
                                   replicate=old.get(name, {}).get("replicate", index+1),
                                   sample_id=""))
            for index, name in enumerate(names)]


def _validated_runs(rows, paths):
    if len(rows) != len(paths):
        raise ValueError("Design and acquisition selection disagree")
    samples, assignments, stems, runs = set(), set(), set(), []
    for row, path in zip(rows, paths):
        name = Path(path).stem
        if name.casefold() in stems:
            raise ValueError(f"Duplicate acquisition name: {name}")
        stems.add(name.casefold())
        condition, replicate = row["condition"], row["replicate"]
        if not condition or replicate is None:
            raise ValueError(f"{name}: condition and replicate required")
        if (condition, replicate) in assignments:
            raise ValueError("Technical replicates are not supported")
        assignments.add((condition, replicate))
        sample = row["sample_id"] or name
        if sample in samples:
            raise ValueError(f"Duplicate sample ID: {sample}")
        samples.add(sample)
        # Backend uses globally unique replicate IDs; retain the UI's
        # condition-local replicate separately in the parameter snapshot.
        runs.append(dict(file_path=str(path), sample_id=sample,
                         condition=condition, biological_replicate=len(runs)+1))
    return runs


def instrument_runs(value, raw_folder):
    from src.flashida_method import name_problem
    rows = normalize_rows(value)
    names = []
    for row in rows:
        name = row["file"]
        if name.lower().endswith(".raw"):
            name = name[:-4]
        if not re.fullmatch(r"[A-Za-z0-9_-]+", name) or name_problem(name, names):
            raise ValueError(f"Invalid or duplicate RAW name: {name}")
        names.append(name)
    return _validated_runs(rows, [Path(raw_folder)/(name+".raw") for name in names]), names


def simulation_runs(value, paths):
    rows = normalize_rows(value)
    names = [Path(p).name for p in paths]
    if len(set(names)) != len(names) or len(rows) != len(names) or {r["file"] for r in rows} != set(names):
        raise ValueError("Recorded file selection changed; review the experimental design")
    by_name = {r["file"]: r for r in rows}
    return _validated_runs([by_name[n] for n in names], paths)
