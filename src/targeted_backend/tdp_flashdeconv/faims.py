"""FAIMS CV routing for the FLASHDeconv workflow.

OpenMS IonMobilityBinning is used for fully annotated multi-CV files.
For partly annotated files pyOpenMS copies intact spectra so no MS1 scans
are lost (IonMobilityBinning otherwise skips unannotated MS1 spectra).
"""
from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal
import math
import os
from pathlib import Path
import shutil
import uuid


@dataclass(frozen=True)
class Scan:
    index: int
    ms_level: int
    native_id: str
    rt_seconds: float
    cv: float | None
    group_cv: float | None


@dataclass(frozen=True)
class CVGroup:
    name: str
    cv: float | None
    mzml: Path
    ms1_count: int
    spectra_count: int


def cv_name(cv: float | None) -> str:
    if cv is None:
        return "no_cv"
    if not math.isfinite(cv):
        raise ValueError("CV must be finite")
    value = format(Decimal(str(cv)), "f") if cv else "0"
    if "." in value:
        value = value.rstrip("0").rstrip(".")
    return "cv_" + ("m" if cv < 0 else "p") + value.lstrip("-").replace(".", "p")


def inventory(path: Path, *, oms=None) -> list[Scan]:
    """Read spectrum metadata only. Missing MS1 CV resets MS2 CV context."""
    if oms is None:
        import pyopenms as oms
    ondisk = oms.OnDiscMSExperiment()
    if not ondisk.openFile(str(path)):
        raise ValueError(f"Cannot open indexed mzML: {path}")
    metadata = ondisk.getMetaData()
    scans = []
    last_cv = None
    for i in range(ondisk.getNrSpectra()):
        spectrum = metadata.getSpectrum(i)
        level = int(spectrum.getMSLevel())
        cv = None
        if spectrum.getDriftTimeUnit() == oms.DriftTimeUnit.FAIMS_COMPENSATION_VOLTAGE:
            cv = float(spectrum.getDriftTime())
            if not math.isfinite(cv) or abs(cv) > 1e6:
                raise ValueError(f"Invalid FAIMS CV in spectrum {i}: {cv}")
        if level == 1:
            last_cv = cv
        elif cv is not None:
            last_cv = cv
        scans.append(Scan(i, level, str(spectrum.getNativeID()),
                          float(spectrum.getRT()), cv,
                          cv if cv is not None else last_cv))
    if not any(s.ms_level == 1 for s in scans):
        raise ValueError(f"No MS1 spectra in {path}")
    return scans


def grouped_scans(scans: list[Scan]) -> dict[float | None, list[Scan]]:
    groups = {}
    for s in scans:
        groups.setdefault(s.group_cv, []).append(s)
    return groups


def validate_mode(scans: list[Scan], mode: str) -> None:
    if mode not in ("auto", "require"):
        raise ValueError("--faims-mode must be auto or require")
    if mode == "require":
        missing = sum(s.ms_level == 1 and s.cv is None for s in scans)
        orphan = sum(s.ms_level != 1 and s.group_cv is None for s in scans)
        if missing or orphan:
            raise ValueError(f"FAIMS CV required: {missing} MS1 without CV, "
                             f"{orphan} MS2+ without CV context")
    ms1_cvs = {s.cv for s in scans if s.ms_level == 1}
    misplaced = {s.group_cv for s in scans if s.group_cv is not None} - ms1_cvs
    if misplaced:
        raise ValueError(f"CV found only in MS2+: {sorted(misplaced)}")
    names = [cv_name(c) for c in grouped_scans(scans)]
    if len(names) != len(set(names)):
        raise ValueError("Two CV values map to the same group name")


def _matches(expected: list[Scan], actual: list[Scan], cv: float | None) -> None:
    if len(actual) != len(expected):
        raise RuntimeError(f"Split {cv}: spectrum count mismatch")
    identity = lambda ss: [(s.ms_level, s.native_id, s.rt_seconds) for s in ss]
    if identity(actual) != identity(expected):
        raise RuntimeError(f"Split {cv} changed spectrum identity, level, order or RT")
    if any(s.ms_level == 1 and s.cv != cv for s in actual):
        raise RuntimeError(f"Split {cv} contains MS1 from another CV")


def _split_partial(source: Path, groups: dict, staging: Path, oms=None) -> dict:
    """Copy whole unmodified spectra with pyOpenMS, not a new peak algorithm."""
    if oms is None:
        import pyopenms as oms
    ondisk = oms.OnDiscMSExperiment()
    if not ondisk.openFile(str(source)):
        raise ValueError(f"Cannot open indexed mzML: {source}")
    paths = {}
    for cv, assigned in groups.items():
        output = oms.MSExperiment(ondisk.getMetaData())
        output.clear(False)  # keep experimental settings, discard header-only spectra
        for scan in assigned:
            output.addSpectrum(ondisk.getSpectrum(scan.index))
        output.updateRanges()
        target = staging / (cv_name(cv) + ".mzML")
        oms.MzMLFile().store(str(target), output)
        paths[cv] = target
    return paths


def split_spectra(source: Path, scans: list[Scan], directory: Path, *,
                  mode: str, run_tool, executable, log,
                  binning_tool: str = "IonMobilityBinning", oms=None) -> list[CVGroup]:
    """Split before peak picking; audit scan conservation before publishing."""
    validate_mode(scans, mode)
    groups = grouped_scans(scans)
    if len(groups) == 1:
        cv = next(iter(groups))
        return [CVGroup(cv_name(cv), cv, source,
                        sum(s.ms_level == 1 for s in scans), len(scans))]
    directory.mkdir(parents=True, exist_ok=True)
    staging = directory / (".staging-" + uuid.uuid4().hex)
    staging.mkdir(parents=True)
    try:
        if None in groups:
            log.event("FAIMS_PARTIAL", "Preserving missing-CV scans in no_cv",
                      missing_ms1=sum(s.ms_level == 1 and s.cv is None for s in scans))
            paths = _split_partial(source, groups, staging, oms=oms)
        else:
            prefix = staging / "faims"
            run_tool([executable(binning_tool), "-in", str(source),
                      "-out", str(prefix)], log, "FAIMS_BINNING")
            paths = {}
            for path in sorted(staging.glob("faims_part*of*_*.mzML")):
                observed = inventory(path, oms=oms)
                values = {s.cv for s in observed if s.ms_level == 1}
                if len(values) != 1:
                    raise RuntimeError(f"Mixed CV or no MS1 in binned file {path}")
                cv = values.pop()
                if cv not in groups or cv in paths:
                    raise RuntimeError(f"Unexpected/duplicate binned CV {cv}")
                paths[cv] = path
            if set(paths) != set(groups):
                raise RuntimeError("IonMobilityBinning did not generate every CV")
        ordered = sorted(groups, key=lambda cv: (cv is None, cv if cv is not None else 0))
        for cv in ordered:
            _matches(groups[cv], inventory(paths[cv], oms=oms), cv)
        result = []
        for cv in ordered:
            target = directory / (cv_name(cv) + ".mzML")
            os.replace(paths[cv], target)
            result.append(CVGroup(cv_name(cv), cv, target,
                                  sum(s.ms_level == 1 for s in groups[cv]), len(groups[cv])))
        if sum(g.spectra_count for g in result) != len(scans):
            raise RuntimeError("Spectrum conservation failed")
        return result
    finally:
        shutil.rmtree(staging, ignore_errors=True)
