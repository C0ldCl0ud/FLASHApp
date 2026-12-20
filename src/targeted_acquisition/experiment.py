"""Validate explicit MS1 acquisition plans for the bundled analysis stages."""
from __future__ import annotations

import math
from pathlib import Path
import re

_SAFE_CONTRAST = re.compile(r"^[A-Za-z0-9_-]+$")


def validated_plan(plan: dict, *, check_files: bool = True) -> dict:
    if not isinstance(plan, dict):
        raise ValueError("Acquisition plan must be an object.")
    original = plan.get("runs", [])
    if not original:
        raise ValueError("Add at least one MS1 RAW/mzML file.")
    runs = []
    seen_paths, seen_stems = set(), set()
    assignments, replicate_owner = {}, {}
    for i, row in enumerate(original, 1):
        if not isinstance(row, dict):
            raise ValueError(f"Run {i}: invalid design row.")
        path = str(row.get("file_path") or "").strip()
        if not path:
            raise ValueError(f"Run {i}: choose a RAW/mzML file.")
        file = Path(path).expanduser()
        if not file.is_absolute() or file.suffix.lower() not in (".raw", ".mzml"):
            raise ValueError(f"Run {i}: file must be an absolute .raw/.mzML path.")
        if check_files and not file.is_file():
            raise ValueError(f"Run {i}: MS1 file does not exist: {path}")
        source = str(file.resolve()) if check_files else str(file)
        key = source.casefold()
        if key in seen_paths:
            raise ValueError(f"Run {i}: file selected twice.")
        seen_paths.add(key)
        stem = file.stem.casefold()
        if stem in seen_stems:
            raise ValueError(f"Run {i}: duplicate file stem {file.stem}; OpenMS needs unique acquisition IDs.")
        seen_stems.add(stem)
        sample = str(row.get("sample_id") or "").strip()
        condition = str(row.get("condition") or "").strip()
        replicate = str(row.get("biological_replicate") or "").strip()
        if not sample or not condition or not replicate:
            raise ValueError(f"Run {i}: enter sample ID, condition and biological replicate.")
        if not replicate.isdecimal() or int(replicate) <= 0:
            raise ValueError(f"Run {i}: biological replicate must be a positive integer.")
        previous = assignments.setdefault(sample, (condition, replicate))
        if previous != (condition, replicate):
            raise ValueError(f"Run {i}: sample {sample} has conflicting condition/replicate.")
        owner = replicate_owner.setdefault(replicate, sample)
        if owner != sample:
            raise ValueError(f"Run {i}: replicate {replicate} belongs to both {owner} and {sample}. "
                             "Use globally unique biological replicate numbers.")
        raw_cv = str(row.get("faims_cv") or "").strip()
        if raw_cv:
            try:
                cv = float(raw_cv)
            except ValueError as exc:
                raise ValueError(f"Run {i}: FAIMS CV must be a number.") from exc
            if not math.isfinite(cv) or not -300 <= cv <= 300:
                raise ValueError(f"Run {i}: FAIMS CV must be finite and in -300..300 V.")
        runs.append(dict(file_path=source, sample_id=sample, condition=condition,
                         biological_replicate=replicate, faims_cv=raw_cv))
    conditions = {r["condition"] for r in runs}
    replicate_counts = {condition: len({r["biological_replicate"] for r in runs
                                        if r["condition"] == condition})
                        for condition in sorted(conditions)}
    contrasts = []
    used_contrasts = set()
    for i, row in enumerate(plan.get("contrasts") or [], 1):
        if not isinstance(row, dict):
            raise ValueError(f"Contrast {i}: invalid row.")
        cid = str(row.get("contrast_id") or "").strip()
        a = str(row.get("condition_a") or "").strip()
        b = str(row.get("condition_b") or "").strip()
        if not cid or not _SAFE_CONTRAST.fullmatch(cid):
            raise ValueError(f"Contrast {i}: use a unique ID containing letters, digits, _ or -.")
        if cid in used_contrasts:
            raise ValueError(f"Contrast {i}: duplicate ID {cid}.")
        if a not in conditions or b not in conditions or a == b:
            raise ValueError(f"Contrast {i}: choose two distinct conditions represented in the design.")
        if min(replicate_counts[a], replicate_counts[b]) < 2:
            raise ValueError(f"Contrast {i}: Welch testing requires at least two biological "
                             "replicates in both compared conditions.")
        used_contrasts.add(cid)
        contrasts.append(dict(contrast_id=cid, condition_a=a, condition_b=b))
    return {"runs": runs, "contrasts": contrasts}
