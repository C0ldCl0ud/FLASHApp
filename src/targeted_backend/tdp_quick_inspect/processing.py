"""File conversion, memory-bounded MS1 processing, and an overview PNG."""
from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timezone
import hashlib
import json
import logging
import os
from pathlib import Path
import shutil
import subprocess
import uuid

import numpy as np

CONVERSION_FLAGS = ("-RawToMzML:no_peak_picking",)


@dataclass
class Overview:
    rt_minutes: np.ndarray
    tic: np.ndarray
    scatter_rt: np.ndarray
    scatter_mz: np.ndarray
    scatter_intensity: np.ndarray
    ms1_scans: int
    total_scans: int
    eligible_peaks: int


class UniformPeakSampler:
    """Uniform sample from qualifying peaks using reproducible random priorities.

    Independent U[0,1) priorities and the globally smallest k values produce a
    uniform subset without replacement. Keep only ~2k pending points at once;
    perform selection with vectorized NumPy rather than a Python per-peak loop.
    """

    def __init__(self, cap: int = 200_000, seed: int = 0):
        if cap < 1:
            raise ValueError("max_points must be >= 1")
        self.cap = cap
        self.rng = np.random.default_rng(seed)
        self._chunks: list[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = []
        self._buffered = 0
        self.eligible_peaks = 0

    def add_spectrum(self, rt_min: float, mz: np.ndarray, intensity: np.ndarray) -> None:
        mz = np.asarray(mz, dtype=np.float64)
        intensity = np.asarray(intensity, dtype=np.float64)
        if mz.shape != intensity.shape:
            raise ValueError("m/z and intensity arrays must have matching shapes")
        # Quantile uses all finite m/z-intensity pairs as acquired, including zeros.
        # Nonpositive intensities cannot be *displayed* with log-color normalization.
        valid = np.isfinite(mz) & np.isfinite(intensity)
        if not np.any(valid):
            return
        m = mz[valid]
        i = intensity[valid]
        threshold = np.percentile(i, 95.0)
        choose = (i >= threshold) & (i > 0)  # explicit ties, positive colors
        m = m[choose]
        i = i[choose]
        n = len(m)
        self.eligible_peaks += n
        if not n:
            return
        self._chunks.append((self.rng.random(n), np.full(n, rt_min), m, i))
        self._buffered += n
        if self._buffered >= 2 * self.cap:
            self._compact()

    def _compact(self) -> None:
        if not self._chunks:
            return
        arrays = [np.concatenate([chunk[j] for chunk in self._chunks]) for j in range(4)]
        n = len(arrays[0])
        if n > self.cap:
            selected = np.argpartition(arrays[0], self.cap - 1)[: self.cap]
            arrays = [a[selected] for a in arrays]
        self._chunks = [(arrays[0], arrays[1], arrays[2], arrays[3])]
        self._buffered = len(arrays[0])

    def finish(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        self._compact()
        if not self._chunks:
            empty = np.empty(0, dtype=np.float64)
            return empty, empty.copy(), empty.copy()
        priorities, rts, mzs, ints = self._chunks[0]
        order = np.argsort(priorities)  # stable, deterministic output ordering
        return rts[order], mzs[order], ints[order]


def ensure_indexed_mzml(
    input_path: Path, cache_dir: Path, fileconverter: str, reconvert: bool, log
) -> Path:
    """Reuse an indexed mzML or convert Thermo RAW without peak picking.

    Conversion artifacts are keyed by source path, size, modification time,
    converter location and modification time, plus conversion flags. The cache
    marker is only written after FileConverter finishes successfully.
    """
    source = input_path.resolve(strict=True)
    if source.suffix.lower() == ".mzml":
        log.event("MZML_INPUT", "Using existing indexed mzML", input=str(source))
        return source
    if source.suffix.lower() != ".raw":
        raise ValueError("Input must have a .raw or .mzML extension")

    converter = shutil.which(fileconverter)
    if converter is None:
        raise FileNotFoundError(
            f"FileConverter not found: {fileconverter!r}. Install OpenMS 3.6+ TOPP "
            "tools and add the bin directory to PATH, or set --fileconverter."
        )
    converter_path = Path(converter).resolve()
    st = source.stat()
    cv_stat = converter_path.stat()
    provenance = {
        "source": str(source),
        "size": st.st_size,
        "mtime_ns": st.st_mtime_ns,
        "converter": str(converter_path),
        "converter_size": cv_stat.st_size,
        "converter_mtime_ns": cv_stat.st_mtime_ns,
        "flags": list(CONVERSION_FLAGS),
    }
    signature = hashlib.sha256(json.dumps(provenance, sort_keys=True).encode()).hexdigest()[:20]
    cache_dir.mkdir(parents=True, exist_ok=True)
    output = cache_dir / f"{source.stem}-{signature}.mzML"
    marker = cache_dir / f"{source.stem}-{signature}.json"
    if not reconvert and output.is_file() and output.stat().st_size > 0 and marker.is_file():
        try:
            if json.loads(marker.read_text(encoding="utf-8"))["provenance"] == provenance:
                log.event("CACHE_HIT", "Reusing converted mzML", mzml=str(output))
                return output
        except (OSError, ValueError, KeyError, TypeError):
            pass

    # An .mzML suffix is essential for OpenMS output-type detection.
    temporary = cache_dir / f".{source.stem}-{uuid.uuid4().hex}.mzML"
    command = [str(converter_path), "-in", str(source), "-out", str(temporary), *CONVERSION_FLAGS]
    log.event("CONVERSION_STARTED", "Converting Thermo RAW with original peak representation",
              input=str(source), mzml=str(output), command=command)
    try:
        with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              text=True, errors="replace") as proc:
            assert proc.stdout is not None
            for line in proc.stdout:
                log.event("CONVERTER_OUTPUT", line.rstrip(), level=logging.DEBUG)
            code = proc.wait()
        if code != 0 or not temporary.is_file() or temporary.stat().st_size == 0:
            raise RuntimeError(f"FileConverter failed (exit {code}); check the conversion events in the log")
        os.replace(temporary, output)
        marker.write_text(json.dumps({
            "provenance": provenance,
            "converted_at_utc": datetime.now(timezone.utc).isoformat(),
            "output_size_bytes": output.stat().st_size,
        }, indent=2), encoding="utf-8")
        log.event("CONVERSION_COMPLETE", "Cached mzML created", mzml=str(output), bytes=output.stat().st_size)
        return output
    finally:
        temporary.unlink(missing_ok=True)


def inspect_mzml(mzml_path: Path, max_points: int, seed: int, log, oms_module=None) -> Overview:
    """Read one spectrum at a time using pyOpenMS OnDiscMSExperiment."""
    if oms_module is None:
        import pyopenms as oms_module
    experiment = oms_module.OnDiscMSExperiment()
    if not experiment.openFile(str(mzml_path)):
        raise ValueError(f"Cannot open {mzml_path} as *indexed* mzML with OnDiscMSExperiment")
    metadata = experiment.getMetaData()
    total = experiment.getNrSpectra()
    log.event("INPUT_OPENED", "Opened indexed mzML with pyOpenMS",
              mzml=str(mzml_path), total_scans=total,
              pyopenms_version=str(getattr(oms_module, "__version__", "unknown")))

    tic_rt: list[float] = []
    tic_values: list[float] = []
    sampler = UniformPeakSampler(max_points, seed)
    for index in range(total):
        header = metadata.getSpectrum(index)
        if header.getMSLevel() != 1:
            continue
        rt = float(header.getRT()) / 60.0
        spectrum = experiment.getSpectrum(index)
        mz, intensities = spectrum.get_peaks()
        values = np.asarray(intensities, dtype=np.float64)
        # TIC uses ALL finite MS1 intensities, independently of scatter filtering.
        tic_rt.append(rt)
        tic_values.append(float(np.sum(values[np.isfinite(values)], dtype=np.float64)))
        sampler.add_spectrum(rt, mz, intensities)
        if len(tic_rt) % 500 == 0:
            log.event("MS1_PROGRESS", "Processed MS1 spectra", level=logging.DEBUG,
                      processed_ms1=len(tic_rt), total_scans=total)

    if not tic_rt:
        raise ValueError("No MS1 spectra found in the input")
    scatter_rt, scatter_mz, scatter_intensity = sampler.finish()
    overview = Overview(
        rt_minutes=np.asarray(tic_rt), tic=np.asarray(tic_values),
        scatter_rt=scatter_rt, scatter_mz=scatter_mz,
        scatter_intensity=scatter_intensity, ms1_scans=len(tic_rt),
        total_scans=total, eligible_peaks=sampler.eligible_peaks,
    )
    log.event("SAMPLING_COMPLETE", "MS1 TIC and uniform scatter sample computed",
              ms1_scans=overview.ms1_scans, total_scans=total,
              qualifying_peaks=overview.eligible_peaks, displayed_points=len(scatter_rt),
              max_points=max_points, seed=seed, tic_max=float(overview.tic.max()),
              rt_min=float(overview.rt_minutes.min()), rt_max=float(overview.rt_minutes.max()))
    return overview


def save_overview(overview: Overview, out: Path, log) -> None:
    """Save stacked TIC/scatter image with log-intensity color normalization."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    out.parent.mkdir(parents=True, exist_ok=True)
    fig, (ax_tic, ax_map) = plt.subplots(2, 1, figsize=(12, 9), sharex=True,
                                        gridspec_kw={"height_ratios": [1, 2]}, layout="constrained")
    try:
        ax_tic.plot(overview.rt_minutes, overview.tic, linewidth=0.75)
        ax_tic.set(title="MS1 total ion chromatogram", ylabel="Summed MS1 intensity (a.u.)")
        ax_tic.grid(alpha=0.2)
        if len(overview.scatter_mz):
            lower = float(overview.scatter_intensity.min())
            upper = max(float(overview.scatter_intensity.max()), lower * (1 + 1e-6))
            artist = ax_map.scatter(overview.scatter_rt, overview.scatter_mz,
                                    c=overview.scatter_intensity, cmap="viridis",
                                    norm=LogNorm(vmin=lower, vmax=upper), s=1.2,
                                    linewidths=0, rasterized=True)
            fig.colorbar(artist, ax=ax_map, label="Peak intensity (a.u.; log scale)")
        else:
            ax_map.text(0.5, 0.5, "No positive finite MS1 peaks", transform=ax_map.transAxes,
                        ha="center", va="center")
        ax_map.set(title="RT vs m/z — per-scan top 5% intensity, uniform sample",
                   ylabel="m/z", xlabel="Retention time (min)")
        ax_map.grid(alpha=0.15)
        temp = out.with_name(f".{out.stem}-{uuid.uuid4().hex}.png")
        try:
            fig.savefig(temp, dpi=160)
            os.replace(temp, out)  # overwrite allowed; avoid partially written PNGs
        finally:
            temp.unlink(missing_ok=True)
    finally:
        plt.close(fig)
    log.event("PLOT_SAVED", "Overview PNG written", output=str(out),
              bytes=out.stat().st_size, points=len(overview.scatter_mz))
