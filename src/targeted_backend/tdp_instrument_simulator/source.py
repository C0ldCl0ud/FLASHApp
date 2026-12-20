"""Prepare one FAIMS-CV MS1 survey stream using the thesis project's existing cache."""
from __future__ import annotations

import logging
import math
from pathlib import Path

from .protocol import Scan, native_scan_number


class CacheLog:
    """Adapter to the event logger expected by the existing conversion helpers."""
    def event(self, code: str, message: str, *, level=logging.INFO, **details) -> None:
        logging.getLogger("tdp_instrument_simulator").log(
            level, "%s: %s %s", code, message, details if details else "")


def prepare_ms1(input_path: Path, cache_dir: Path, *, requested_cv: float | None = None,
                fileconverter: str = "FileConverter",
                peakpicker: str = "PeakPickerHiRes",
                ionmobilitybinning: str = "IonMobilityBinning",
                centroided_input: bool = False):
    """Return an indexed centroided mzML and its single selected FAIMS CV.

    Reuses the exact RAW conversion, CV split and centroiding cache used by deconv.
    Mixed-CV acquisition requires an explicit --cv in version 1. This returns
    ONLY one CV, so no attempt is made to merge independently centroided CV groups.
    """
    from tdp_quick_inspect.processing import ensure_indexed_mzml
    from tdp_flashdeconv.workflow import ensure_centroided, ensure_cv_groups

    source = Path(input_path).resolve(strict=True)
    cache_dir = Path(cache_dir).resolve()
    if source.suffix.lower() not in (".raw", ".mzml"):
        raise ValueError("Expected Thermo .raw or mzML input")
    if centroided_input and source.suffix.lower() != ".mzml":
        raise ValueError("--centroided-input requires mzML")
    if requested_cv is not None and not math.isfinite(requested_cv):
        raise ValueError("Selected CV must be finite")
    log = CacheLog()
    profile = ensure_indexed_mzml(source, cache_dir, fileconverter, False, log)
    groups = [group for group in ensure_cv_groups(
        profile, cache_dir, "auto", log, binning_tool=ionmobilitybinning)
        if group.ms1_count > 0]
    if requested_cv is not None:
        groups = [group for group in groups if group.cv is not None
                  and abs(group.cv - requested_cv) <= 0.01]
    if len(groups) != 1:
        raise ValueError("Version 1 needs exactly one MS1 CV group; select --cv explicitly "
                         "when the source contains multiple CVs")
    group = groups[0]
    data = (group.mzml if centroided_input else
            ensure_centroided(group.mzml, group.mzml, cache_dir, log, picker=peakpicker))
    return data, group.cv


def iter_ms1(mzml: Path, cv: float | None, max_scans: int | None = None):
    """Stream only MS1 scans in indexed file order without loading all peak arrays."""
    import pyopenms as oms

    if max_scans is not None and max_scans < 1:
        raise ValueError("--max-scans must be positive")
    reader = oms.OnDiscMSExperiment()
    if not reader.openFile(str(mzml)):
        raise ValueError(f"Cannot open indexed mzML: {mzml}")
    meta = reader.getMetaData()
    previous_rt = -math.inf
    count = 0
    for i in range(reader.getNrSpectra()):
        smeta = meta.getSpectrum(i)
        if int(smeta.getMSLevel()) != 1:
            continue
        rt = float(smeta.getRT())
        if not math.isfinite(rt) or rt < previous_rt:
            raise ValueError(f"Invalid or decreasing MS1 RT at spectrum index {i}")
        previous_rt = rt
        count += 1
        spectrum = reader.getSpectrum(i)
        mzs, intensities = spectrum.get_peaks()
        yield Scan(count, rt, 1, cv is not None, float(cv or 0.0),
                   native_scan_number(smeta.getNativeID()), mzs, intensities)
        if max_scans is not None and count >= max_scans:
            break
    if count == 0:
        raise ValueError("Input contains no MS1 survey spectra")


def prepare_replay(input_path: Path, cache_dir: Path, *, requested_cv=None,
                   fileconverter="FileConverter", peakpicker="PeakPickerHiRes",
                   ionmobilitybinning="IonMobilityBinning", centroided_input=False,
                   max_scans=None):
    """Prepare per-CV centroid caches and audit their MS1 identity against the source."""
    from tdp_quick_inspect.processing import ensure_indexed_mzml
    from tdp_flashdeconv.workflow import ensure_centroided, ensure_cv_groups
    from tdp_flashdeconv.faims import inventory

    source = Path(input_path).resolve(strict=True)
    if source.suffix.lower() not in (".raw", ".mzml"):
        raise ValueError("Expected Thermo .raw or mzML input")
    if centroided_input and source.suffix.lower() != ".mzml":
        raise ValueError("--centroided-input requires mzML")
    if requested_cv is not None and not math.isfinite(requested_cv):
        raise ValueError("Selected CV must be finite")
    if max_scans is not None and max_scans < 1:
        raise ValueError("--max-scans must be positive")
    log = CacheLog()
    cache_dir = Path(cache_dir).resolve()
    profile = ensure_indexed_mzml(source, cache_dir, fileconverter, False, log)
    all_scans = [s for s in inventory(profile) if s.ms_level == 1]
    groups = [g for g in ensure_cv_groups(profile, cache_dir, "auto", log,
                                         binning_tool=ionmobilitybinning) if g.ms1_count]
    if requested_cv is not None:
        groups = [g for g in groups if g.cv is not None and abs(g.cv-requested_cv) <= .01]
        if len(groups) != 1:
            raise ValueError("Selected CV must identify exactly one recorded MS1 group")
    if not groups:
        raise ValueError("No recorded MS1 CV groups")
    selected = {g.cv for g in groups}
    ordered = [s for s in all_scans if s.cv in selected]
    previous = -math.inf
    for s in ordered:
        if not math.isfinite(s.rt_seconds) or s.rt_seconds < previous:
            raise ValueError(f"Invalid/decreasing source MS1 RT at index {s.index}")
        previous = s.rt_seconds
    data = {}
    for g in groups:
        mzml = g.mzml if centroided_input else ensure_centroided(
            g.mzml, g.mzml, cache_dir, log, picker=peakpicker)
        expected = [s for s in ordered if s.cv == g.cv]
        actual = [s for s in inventory(mzml) if s.ms_level == 1]
        max_delta = audit_group(expected, actual, g.cv)
        log.event("REPLAY_METADATA_VERIFIED", "Verified source and centroided MS1 identity, CV and order",
                  cv=g.cv, ms1_count=len(actual), max_rt_delta_seconds=max_delta,
                  rt_tolerance_seconds=RT_ROUNDTRIP_TOL_SECONDS)
        data[g.cv] = (mzml, actual)
    return all_scans, ordered[:max_scans] if max_scans is not None else ordered, data


# mzML serialization can round retention times. Permit at most one
# millisecond of absolute round-trip error; never substitute scans or CVs.
# Replay still transmits the original source retention time.
RT_ROUNDTRIP_TOL_SECONDS = 0.001


def audit_group(expected, actual, cv):
    if len(expected) != len(actual):
        raise ValueError(f"Centroided group {cv} changed MS1 identity: "
                         f"source count={len(expected)}, centroided count={len(actual)}")
    max_delta = 0.0
    for position, (a, b) in enumerate(zip(expected, actual), 1):
        problems = []
        if a.ms_level != 1 or b.ms_level != 1:
            problems.append("MS level")
        if a.native_id != b.native_id:
            problems.append("native ID/order")
        if a.cv != cv or b.cv != cv:
            problems.append("FAIMS CV")
        delta = abs(a.rt_seconds - b.rt_seconds)
        if not (math.isfinite(a.rt_seconds) and math.isfinite(b.rt_seconds)
                and math.isclose(a.rt_seconds, b.rt_seconds, rel_tol=0.0,
                                 abs_tol=RT_ROUNDTRIP_TOL_SECONDS)):
            problems.append("retention time")
        if problems:
            raise ValueError(
                f"Centroided group {cv} changed MS1 identity at group position {position}: "
                f"{', '.join(problems)}; "
                f"source(index={a.index}, id={a.native_id!r}, RT={a.rt_seconds:.17g} s, "
                f"CV={a.cv!r}, level={a.ms_level}); "
                f"centroided(index={b.index}, id={b.native_id!r}, RT={b.rt_seconds:.17g} s, "
                f"CV={b.cv!r}, level={b.ms_level}); RT delta={delta:.9g} s")
        max_delta = max(max_delta, delta)
    return max_delta


def ordered_locations(ordered, data):
    """Map original order to indexed locations in independently centroided CV files."""
    offsets = dict.fromkeys(data, 0)
    for scan in ordered:
        path, meta = data[scan.cv]
        position = offsets[scan.cv]
        if position >= len(meta):
            raise ValueError(f"Missing centroided MS1 scan for CV {scan.cv}")
        actual = meta[position]
        audit_group([scan], [actual], scan.cv)
        offsets[scan.cv] += 1
        yield scan, path, actual.index


def iter_replay(ordered, data, *, oms=None):
    if oms is None:
        import pyopenms as oms
    readers = {}
    for cv, (path, _) in data.items():
        reader = oms.OnDiscMSExperiment()
        if not reader.openFile(str(path)):
            raise ValueError(f"Cannot open indexed mzML: {path}")
        readers[cv] = reader
    for sequence, (meta, _, index) in enumerate(ordered_locations(ordered, data), 1):
        mzs, intensities = readers[meta.cv].getSpectrum(index).get_peaks()
        yield Scan(sequence, meta.rt_seconds, 1, meta.cv is not None,
                   float(meta.cv if meta.cv is not None else 0.0),
                   native_scan_number(meta.native_id), mzs, intensities)


def replay_plan(all_scans, ordered, *, mode, requested_cv, max_scans):
    from collections import Counter
    if mode not in ("recorded-cv", "native-cycle"):
        raise ValueError("Unknown replay mode")
    counts = Counter(s.cv for s in all_scans)
    replayed = Counter(s.cv for s in ordered)
    if not replayed:
        raise ValueError("No MS1 spectra selected")
    def groups(values):
        return [{"cv": cv, "ms1_count": count} for cv, count in sorted(
            values.items(), key=lambda item: (item[0] is None, item[0] or 0))]
    if mode == "native-cycle" and None in replayed and len(replayed) > 1:
        raise ValueError("Native-cycle replay cannot mix annotated FAIMS and unannotated MS1")
    return {"schema_version": 1, "mode": mode, "requested_cv": requested_cv,
            "max_scans": max_scans, "source_groups": groups(counts),
            "replay_groups": groups(replayed), "scan_count": len(ordered),
            "all_source_ms1": len(all_scans) == len(ordered)}
