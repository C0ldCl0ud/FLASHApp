"""Shared conversion cache -> centroided mzML -> FLASHDeconv."""
from __future__ import annotations

import csv
import hashlib
import json
import logging
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory
import uuid

from tdp_quick_inspect.processing import ensure_indexed_mzml
from .faims import CVGroup, cv_name, inventory, split_spectra, validate_mode, _matches

CV_COLUMNS = ("run_id", "cv_group", "cv_volts", "ms1_spectra_count", "spectra_count", "centroided_mzml", "features_path", "processing_status")


def run_tool(command: list[str], log, event: str) -> None:
    """Record the full command, stream output to DEBUG logs and fail on nonzero exit."""
    log.event(event + "_STARTED", "Starting OpenMS tool", command=command)
    with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, errors="replace") as proc:
        assert proc.stdout is not None
        for line in proc.stdout:
            log.event(event + "_OUTPUT", line.rstrip(), level=logging.DEBUG)
        code = proc.wait()
    if code:
        log.event(event + "_FAILED", "OpenMS tool failed", level=logging.ERROR,
                  exit_code=code, command=command)
        raise RuntimeError(f"{command[0]} failed with exit code {code}; see run log")


def executable(name: str) -> str:
    found = shutil.which(name)
    if not found:
        raise FileNotFoundError(f"OpenMS executable {name!r} not found on PATH")
    return str(Path(found).resolve())


def mass_charge_options(min_mass: float | None = None,
                        min_charge: int | None = None) -> list[str]:
    """Validate optional thresholds and return native FLASHDeconv SD flags.

    None or zero means *do not override* the installed FLASHDeconv defaults.
    This is different from passing -SD:min_mass 0, which would change native
    deconvolution behavior and potentially override its physical lower bound.
    """
    if min_mass is not None:
        if (isinstance(min_mass, bool) or not isinstance(min_mass, (float, int))
                or not math.isfinite(min_mass) or min_mass < 0):
            raise ValueError("min_mass must be a finite non-negative number (Da)")
    if min_charge is not None:
        if type(min_charge) is not int or min_charge < 0:
            raise ValueError("min_charge must be a non-negative integer")

    args = []
    if min_mass:
        args.extend(["-SD:min_mass", format(min_mass, ".12g")])
    if min_charge:
        args.extend(["-SD:min_charge", str(min_charge)])
    return args


def check_flashdeconv_options(tool: str, args: list[str]) -> None:
    """Fail early when a selected native build does not accept an override.

    OpenMS FLASHDeconv exposes SpectralDeconvolution's parameters through
    the "SD" subsection. Do not guess or silently post-filter if missing.
    """
    required = {args[i] for i in range(0, len(args), 2)}
    if not required:
        return
    try:
        result = subprocess.run(
            [tool, "--helphelp"], capture_output=True, text=True, timeout=30,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise RuntimeError(f"Could not inspect FLASHDeconv parameters: {exc}") from exc
    help_text = (result.stdout or "") + "\n" + (result.stderr or "")
    if result.returncode != 0:
        raise RuntimeError(
            f"FLASHDeconv option inspection failed (exit {result.returncode}): "
            f"{help_text[-500:]}"
        )
    supported = set(re.findall(r"(?m)^\s+(-[A-Za-z][A-Za-z0-9_:]*)\b", help_text))
    missing = required - supported
    if missing:
        raise RuntimeError(
            "This FLASHDeconv executable does not advertise required "
            f"spectral-deconvolution option(s): {', '.join(sorted(missing))}. "
            "Use a compatible FLASHDeconv build; no postprocessing fallback is applied."
        )


def _fingerprint(path: Path) -> dict:
    stat = path.stat()
    return {"path": str(path.resolve()), "size": stat.st_size, "mtime_ns": stat.st_mtime_ns}


def _metadata_matches(output: Path, sidecar: Path, provenance: dict) -> bool:
    if not output.is_file() or output.stat().st_size <= 0 or not sidecar.is_file():
        return False
    try:
        return json.loads(sidecar.read_text(encoding="utf-8"))["provenance"] == provenance
    except (OSError, ValueError, KeyError, TypeError):
        return False


def ensure_centroided(mzml: Path, input_path: Path, cache_dir: Path, log,
                      picker: str = "PeakPickerHiRes") -> Path:
    """Cache peak picking by source input, converted mzML and picker identity.

    A per-input hash avoids filename collisions for different RAW files with
    identical basenames. Never assumes the mzML is already centroided.
    """
    tool = executable(picker)
    source_id = hashlib.sha256(str(input_path.resolve()).encode()).hexdigest()[:12]
    folder = cache_dir / f"{input_path.stem}-{source_id}"
    folder.mkdir(parents=True, exist_ok=True)
    output = folder / f"{input_path.stem}_centroided.mzML"
    sidecar = folder / f"{input_path.stem}_centroided.json"
    provenance = {
        "source": _fingerprint(input_path),
        "mzml": _fingerprint(mzml),
        "picker": _fingerprint(Path(tool)),
        "parameters": ["-processOption", "lowmemory"],
    }
    if _metadata_matches(output, sidecar, provenance):
        log.event("CACHE_HIT", "Reusing centroided mzML", mzml=str(output))
        return output
    temp = folder / f".{input_path.stem}-{uuid.uuid4().hex}.mzML"
    try:
        run_tool([tool, "-in", str(mzml), "-out", str(temp),
                  "-processOption", "lowmemory"], log, "CENTROIDING")
        if not temp.is_file() or temp.stat().st_size == 0:
            raise RuntimeError("PeakPickerHiRes did not produce a nonempty mzML")
        os.replace(temp, output)
        # Write metadata last so interrupted runs never yield a valid cache hit.
        marker_temp = sidecar.with_name(sidecar.name + "." + uuid.uuid4().hex + ".tmp")
        try:
            marker_temp.write_text(json.dumps({"provenance": provenance}, indent=2),
                                   encoding="utf-8")
            os.replace(marker_temp, sidecar)
        finally:
            marker_temp.unlink(missing_ok=True)
        log.event("CENTROIDING_COMPLETE", "Centroided mzML cached",
                  mzml=str(output), bytes=output.stat().st_size)
        return output
    finally:
        temp.unlink(missing_ok=True)



def ensure_cv_groups(mzml: Path, cache_dir: Path, mode: str, log,
                     *, binning_tool: str = "IonMobilityBinning") -> list[CVGroup]:
    """Cache CV-specific profile mzML. Audit all spectra on cache hits."""
    scans = inventory(mzml)
    validate_mode(scans, mode)
    cvs = {s.group_cv for s in scans}
    log.event("FAIMS_INSPECTED", "Read spectrum-level FAIMS CVs",
              mzml=str(mzml), cv_values=sorted(x for x in cvs if x is not None),
              ms1_spectra=sum(s.ms_level == 1 for s in scans),
              missing_cv_ms1=sum(s.ms_level == 1 and s.cv is None for s in scans))
    if len(cvs) == 1:
        cv = next(iter(cvs))
        return [CVGroup(cv_name(cv), cv, mzml,
                        sum(s.ms_level == 1 for s in scans), len(scans))]
    import pyopenms as oms
    # In partially annotated files, pyOpenMS copies spectra without
    # IonMobilityBinning (which would otherwise skip unannotated MS1).
    tool = executable(binning_tool) if None not in cvs else None
    provenance = {
        "source": _fingerprint(mzml),
        "mode": mode,
        "strategy_version": 1,
        "binning_tool": _fingerprint(Path(tool)) if tool else None,
        "pyopenms_version": str(getattr(oms, "__version__", "unknown")),
    }
    digest = hashlib.sha256(json.dumps(provenance, sort_keys=True).encode()).hexdigest()[:20]
    folder = cache_dir / "faims" / (mzml.stem + "-" + digest)
    marker = folder / "groups.json"
    expected = {cv: [s for s in scans if s.group_cv == cv] for cv in cvs}
    if marker.is_file():
        try:
            recorded = json.loads(marker.read_text(encoding="utf-8"))
            if recorded["provenance"] == provenance:
                groups = [
                    CVGroup(v["name"], v["cv"], folder / v["file"],
                            v["ms1_count"], v["spectra_count"])
                    for v in recorded["groups"]
                ]
                if groups and {g.cv for g in groups} == cvs:
                    for group in groups:
                        if not group.mzml.is_file() or group.mzml.stat().st_size < 1:
                            raise RuntimeError("Missing cached mzML")
                        _matches(expected[group.cv], inventory(group.mzml), group.cv)
                    if sum(g.spectra_count for g in groups) == len(scans):
                        log.event("CACHE_HIT", "Reusing verified FAIMS split",
                                  folder=str(folder))
                        return groups
        except (OSError, ValueError, KeyError, TypeError, RuntimeError):
            pass
    folder.mkdir(parents=True, exist_ok=True)
    marker.unlink(missing_ok=True)
    groups = split_spectra(
        mzml, scans, folder, mode=mode, run_tool=run_tool,
        executable=executable, log=log, binning_tool=binning_tool, oms=oms
    )
    temporary = marker.with_name("." + marker.name + "-" + uuid.uuid4().hex + ".tmp")
    try:
        temporary.write_text(json.dumps({
            "provenance": provenance,
            "groups": [{"name": g.name, "cv": g.cv, "file": g.mzml.name,
                        "ms1_count": g.ms1_count, "spectra_count": g.spectra_count}
                       for g in groups]}, indent=2), encoding="utf-8")
        os.replace(temporary, marker)
    finally:
        temporary.unlink(missing_ok=True)
    log.event("FAIMS_SPLIT_COMPLETE", "CV-split profile mzML available",
              groups=[g.name for g in groups], output=str(folder))
    return groups


def deconvolve(input_path: Path, out_dir: Path, cache_dir: Path, log,
               fileconverter: str = "FileConverter",
               peakpicker: str = "PeakPickerHiRes",
               flashdeconv: str = "FLASHDeconv",
               faims_mode: str = "auto",
               ionmobilitybinning: str = "IonMobilityBinning",
               rt_min: float | None = None, rt_max: float | None = None,
               filefilter: str = "FileFilter",
               min_mass: float | None = None,
               min_charge: int | None = None) -> Path:
    """Split before centroiding and run FLASHDeconv independently per CV."""
    if faims_mode not in ("auto", "require"):
        raise ValueError("faims_mode must be auto or require")
    for label, value in (("rt_min", rt_min), ("rt_max", rt_max)):
        if value is not None and (not math.isfinite(value) or value < 0):
            raise ValueError(f"{label} must be finite and non-negative")
    if rt_min is not None and rt_max is not None and rt_min >= rt_max:
        raise ValueError("rt_min must be smaller than rt_max")
    rt_enabled = rt_min is not None or rt_max is not None
    sd_args = mass_charge_options(min_mass, min_charge)
    # Reject unsupported inputs independently of native executable availability.
    source = input_path.expanduser().resolve(strict=True)
    if source.suffix.lower() not in {".raw", ".mzml"}:
        raise ValueError("--input must be a .raw or .mzML file")
    # Inspect optional native parameters before expensive RAW conversion,
    # centroiding, or per-CV processing.
    tool = executable(flashdeconv)
    check_flashdeconv_options(tool, sd_args)
    root = out_dir.expanduser().resolve()
    cache = cache_dir.expanduser().resolve()
    output = root / source.stem
    log.event("INPUT_SELECTED", "Selected input and output",
              input=str(source), output_dir=str(output),
              input_bytes=source.stat().st_size, faims_mode=faims_mode,
              min_mass_da=min_mass, min_charge=min_charge)
    output.mkdir(parents=True, exist_ok=True)
    manifest = output / "cv_groups.tsv"
    # A failed rerun must not leave an authoritative manifest from earlier.
    manifest.unlink(missing_ok=True)
    mzml = ensure_indexed_mzml(source, cache, fileconverter, False, log)
    with TemporaryDirectory(prefix="deconv-rt-") as scratch:
        working_mzml = mzml
        processing_cache = cache
        if rt_enabled:
            scratch_path = Path(scratch)
            processing_cache = scratch_path / "processing"
            working_mzml = scratch_path / "filtered.mzML"
            low = "" if rt_min is None else format(rt_min * 60, ".12g")
            high = "" if rt_max is None else format(rt_max * 60, ".12g")
            run_tool([executable(filefilter), "-in", str(mzml), "-out", str(working_mzml),
                      "-rt", f"{low}:{high}", "-rt_block_mode", "as_is"], log, "RT_FILTER")
            if not working_mzml.is_file() or working_mzml.stat().st_size == 0:
                raise RuntimeError("FileFilter did not produce a nonempty mzML")
            log.event("RT_FILTER_COMPLETE", "RT window selected", rt_min=rt_min, rt_max=rt_max)
        groups = ensure_cv_groups(working_mzml, processing_cache, faims_mode, log,
                                  binning_tool=ionmobilitybinning)
        rows = []
        for group in groups:
            if group.ms1_count < 1:
                log.event("FAIMS_EMPTY_MS1_GROUP", "Skipping group without MS1",
                          cv_group=group.name)
                continue
            centroided = ensure_centroided(group.mzml, group.mzml, processing_cache, log,
                                          picker=peakpicker)
            folder = output / group.name
            folder.mkdir(parents=True, exist_ok=True)
            if rt_enabled:
                kept = folder / "centroided.mzML"
                shutil.copy2(centroided, kept)
                centroided = kept
            files = {
                "features": folder / "features.tsv",
                "ms1": folder / "ms1_spectra.tsv",
                "ms2": folder / "ms2_spectra.tsv",
            }
            for file in files.values():
                file.unlink(missing_ok=True)
            command = [tool, "-in", str(centroided), "-out", str(files["features"]),
                       "-out_spec1", str(files["ms1"]),
                       "-out_spec2", str(files["ms2"]), *sd_args]
            run_tool(command, log, "DECONV")
            if not files["features"].is_file():
                raise RuntimeError(f"FLASHDeconv returned no features.tsv for {group.name}")
            log.event("DECONV_COMPLETE", "CV-specific FLASHDeconv completed",
                      cv_group=group.name,
                      outputs=[str(p) for p in files.values() if p.is_file()],
                      centroided_mzml=str(centroided))
            relative = lambda path: Path(os.path.relpath(path, output)).as_posix()
            rows.append({
                "run_id": source.stem, "cv_group": group.name,
                "cv_volts": "" if group.cv is None else str(group.cv),
                "ms1_spectra_count": group.ms1_count,
                "spectra_count": group.spectra_count,
                "centroided_mzml": relative(centroided),
                "features_path": relative(files["features"]),
                "processing_status": "complete",
            })
    if not rows:
        raise RuntimeError("No FAIMS group contained MS1 spectra")
    temporary = manifest.with_name(".cv_groups-" + uuid.uuid4().hex + ".tsv")
    try:
        with temporary.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=CV_COLUMNS, delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
        os.replace(temporary, manifest)
    finally:
        temporary.unlink(missing_ok=True)
    log.event("FAIMS_MANIFEST_WRITTEN", "Authoritative CV-group manifest saved",
              manifest=str(manifest), groups=[r["cv_group"] for r in rows])
    return output
