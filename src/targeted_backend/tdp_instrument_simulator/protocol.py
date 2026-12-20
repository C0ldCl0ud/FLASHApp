"""Version 1 FLASHIda simulation protocol and adaptive MS1 acquisition clock.

The consumer is authoritative for completion. The producer never treats a stale
"idle" status as permission to fast-forward: locally published scans must all be
acknowledged first. The transport is a fresh shared directory (WSL <-> Windows).
"""
from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime
import csv
import json
import math
import os
from pathlib import Path
import re
import time
from typing import Callable, Iterable


@dataclass(frozen=True)
class Scan:
    sequence: int
    rt_seconds: float
    ms_level: int
    faims_enabled: bool
    faims_cv: float
    instrument_scan_number: int
    mzs: object
    intensities: object


def encode_scan(scan: Scan) -> str:
    """Invariant decimal notation consumed by FlashIDA SimulationProtocol.ReadScan."""
    if scan.sequence < 1 or scan.instrument_scan_number < 0 or scan.ms_level not in (1, 2, 3):
        raise ValueError("Invalid scan identity or MS level")
    if not math.isfinite(scan.rt_seconds) or scan.rt_seconds < 0:
        raise ValueError("RT must be finite and nonnegative")
    if not math.isfinite(scan.faims_cv) or (not scan.faims_enabled and scan.faims_cv != 0):
        raise ValueError("Invalid FAIMS state")
    if len(scan.mzs) != len(scan.intensities):
        raise ValueError("m/z and intensity arrays differ in length")
    parts = [
        "#FLASHIDA_SIM_V1\t{}\t{:.17g}\t{}\t{}\t{:.17g}\t{}\n".format(
            scan.sequence, scan.rt_seconds, scan.ms_level,
            int(scan.faims_enabled), scan.faims_cv, scan.instrument_scan_number)
    ]
    for mz, intensity in zip(scan.mzs, scan.intensities):
        mz, intensity = float(mz), float(intensity)
        if not math.isfinite(mz) or mz <= 0 or not math.isfinite(intensity) or intensity < 0:
            raise ValueError("Invalid m/z or intensity")
        parts.append(f"{mz:.17g}\t{intensity:.17g}\n")
    return "".join(parts)


def publish_atomic(path: Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite published file: {path}")
    temporary = path.with_name(path.name + ".tmp")
    if temporary.exists():
        raise FileExistsError(f"Stale temporary publication: {temporary}")
    try:
        with temporary.open("x", encoding="utf-8", newline="\n") as handle:
            handle.write(content)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


class AdaptiveClock:
    """Experimental time tracks wall time when busy and jumps forward when idle."""
    def __init__(self, first_rt: float, now: Callable[[], float] = time.monotonic):
        if not math.isfinite(first_rt) or first_rt < 0:
            raise ValueError("Invalid first retention time")
        self.now = now
        self.virtual_seconds = first_rt
        self.last_wall_seconds = now()

    def tick(self, busy: bool, next_rt: float) -> float:
        wall = self.now()
        elapsed = wall - self.last_wall_seconds
        if elapsed < 0:
            raise ValueError("Monotonic time went backward")
        self.last_wall_seconds = wall
        if busy:
            self.virtual_seconds += elapsed
        else:
            self.virtual_seconds = max(self.virtual_seconds, next_rt)
        return self.virtual_seconds


class DirectoryProducer:
    """Writes scans and producer_complete.json; listens for atomic consumer status."""
    def __init__(self, directory: Path, *,
                 now: Callable[[], float] = time.monotonic,
                 sleep: Callable[[float], None] = time.sleep,
                 poll_seconds: float = 0.02):
        self.directory = Path(directory).resolve()
        self.now, self.sleep = now, sleep
        self.poll_seconds = poll_seconds
        if poll_seconds <= 0:
            raise ValueError("Polling interval must be positive")
        self.status_path = self.directory / "consumer_status.json"

    def status(self) -> dict | None:
        # File.Replace from the Windows consumer can be momentarily invisible
        # through WSL's NTFS mount. Do not perform an is_file() precheck:
        # that check itself races with the atomic replacement. Retry both a
        # missing path and transient sharing violations before giving up.
        # Parse errors and explicit consumer failures remain fatal.
        for attempt in range(10):
            try:
                raw = self.status_path.read_text(encoding="utf-8")
                break
            except FileNotFoundError:
                if attempt == 9:
                    return None
                self.sleep(min(self.poll_seconds, 0.01))
            except OSError:
                if attempt == 9:
                    raise
                self.sleep(min(self.poll_seconds, 0.01))
        data = json.loads(raw)
        if data.get("schema_version") != 1:
            raise RuntimeError("Incompatible FLASHIda simulation status version")
        if data.get("state") == "failed":
            raise RuntimeError(f"FLASHIda simulation failed: {data.get('error')}")
        # Windows writes a heartbeat at least once per second. Distinguish an idle
        # consumer from a crashed one rather than trusting a permanently stale idle bit.
        stamp = data.get("updated_utc")
        if stamp and data.get("state") != "complete":
            age = time.time() - datetime.fromisoformat(stamp).timestamp()
            if age > 30:
                raise TimeoutError(f"FLASHIda consumer heartbeat is {age:.0f}s stale")
        return data

    def wait_ready(self, timeout_seconds: float) -> dict:
        start = self.now()
        while True:
            state = self.status()
            if state is not None:
                if state.get("state") not in ("ready", "running"):
                    raise RuntimeError("Consumer is not accepting new scans")
                return state
            if self.now() - start > timeout_seconds:
                raise TimeoutError("FLASHIda did not publish a ready status")
            self.sleep(self.poll_seconds)

    def produce(self, scans: Iterable[Scan], *, ready_timeout: float = 300,
                completion_timeout: float = 900) -> dict:
        self.directory.mkdir(parents=True, exist_ok=True)
        scan_dir = self.directory / "scans"
        scan_dir.mkdir(exist_ok=True)
        if (self.directory / "producer_complete.json").exists() or any(scan_dir.iterdir()):
            raise FileExistsError("Use a fresh simulation directory; existing scans or completion marker")
        self.wait_ready(ready_timeout)
        started = self.now()
        clock: AdaptiveClock | None = None
        last_published = 0
        previous_rt = -math.inf
        status_missing_since: float | None = None
        log_path = self.directory / "replay_log.tsv"
        if log_path.exists():
            raise FileExistsError(log_path)

        with log_path.open("x", encoding="utf-8", newline="") as stream:
            log = csv.writer(stream, delimiter="\t")
            log.writerow(("sequence", "native_scan_number", "rt_seconds", "virtual_release_seconds",
                          "wall_elapsed_seconds", "backlog_before", "peak_count", "faims_enabled", "faims_cv"))
            for scan in scans:
                if scan.sequence != last_published + 1:
                    raise ValueError("Scans must have contiguous one-based sequence numbers")
                if scan.rt_seconds < previous_rt:
                    raise ValueError("Source retention times decrease; refusing to reorder")
                previous_rt = scan.rt_seconds
                if clock is None:
                    clock = AdaptiveClock(scan.rt_seconds, self.now)

                while True:
                    state = self.status()
                    if state is None:
                        # Never publish on missing status; allow a short
                        # Windows/WSL replacement gap, but fail if the consumer
                        # really vanished. Monotonic time measures the grace.
                        if status_missing_since is None:
                            status_missing_since = self.now()
                        if self.now() - status_missing_since > 5.0:
                            raise RuntimeError(
                                "FLASHIda consumer status disappeared for over 5 seconds; "
                                "check the Windows simulator and consumer_status.json"
                            )
                        self.sleep(self.poll_seconds)
                        continue
                    status_missing_since = None
                    if state.get("state") not in ("ready", "running"):
                        raise RuntimeError(
                            f"FLASHIda consumer unexpectedly entered {state.get('state')!r} "
                            f"before publishing scan {scan.sequence}"
                        )
                    completed = int(state["last_completed_sequence"])
                    if completed > last_published:
                        raise RuntimeError("Consumer acknowledged unpublished spectra")
                    # The local last_published value is essential: a previous 'idle' snapshot
                    # cannot authorize another fast-forward while a new scan is in transit.
                    outstanding = last_published - completed
                    busy = outstanding > 0 or int(state["queued_scans"]) > 0 or int(state["processing_scans"]) > 0
                    clock.tick(busy, scan.rt_seconds)
                    if clock.virtual_seconds >= scan.rt_seconds:
                        break
                    self.sleep(min(self.poll_seconds, scan.rt_seconds - clock.virtual_seconds))

                publish_atomic(scan_dir / f"scan_{scan.sequence:08d}.scan", encode_scan(scan))
                last_published = scan.sequence
                log.writerow((scan.sequence, scan.instrument_scan_number, f"{scan.rt_seconds:.9f}",
                              f"{clock.virtual_seconds:.9f}", f"{self.now()-started:.9f}",
                              outstanding, len(scan.mzs), int(scan.faims_enabled),
                              format(scan.faims_cv, ".17g") if scan.faims_enabled else ""))
                stream.flush()

        publish_atomic(self.directory / "producer_complete.json",
                       json.dumps({"schema_version": 1, "scan_count": last_published}) + "\n")
        finish_started = self.now()
        while True:
            state = self.status()
            if state is not None and state.get("state") == "complete":
                if int(state["last_completed_sequence"]) != last_published:
                    raise RuntimeError("Consumer completed without acknowledging all scans")
                return {"spectra_published": last_published,
                        "elapsed_wall_seconds": self.now()-started,
                        "last_completed_sequence": last_published}
            if self.now() - finish_started > completion_timeout:
                raise TimeoutError("FLASHIda did not finish processing all published scans")
            self.sleep(self.poll_seconds)


def native_scan_number(native_id: str) -> int:
    """0 explicitly means the original native scan number is unavailable."""
    if isinstance(native_id, bytes):
        native_id = native_id.decode("utf-8", errors="replace")
    match = re.search(r"(?:^|\s)scan=(\d+)(?:\s|$)", str(native_id))
    return int(match.group(1)) if match else 0
