"""Provenance-aware RAW conversion and mzML reuse."""
from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
import logging
import os
from pathlib import Path
import shutil
import subprocess
import uuid
import tempfile
from functools import lru_cache
import importlib.util

CONVERSION_FLAGS = ("-RawToMzML:no_peak_picking",)


# Load the template's Streamlit-independent reader helpers by file location.
# The standalone replay producer may run with only targeted_backend on sys.path.
def _reader_helpers():
    path = Path(__file__).resolve().parents[2] / "workflow" / "vendor_files.py"
    spec = importlib.util.spec_from_file_location("_targeted_vendor_files", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@lru_cache(maxsize=32)
def reader_options(converter, size, mtime_ns):
    """Probe the exact configured executable, not another FileConverter on PATH."""
    helpers = _reader_helpers()
    with tempfile.TemporaryDirectory() as tmp:
        ini = Path(tmp) / "FileConverter.ini"
        result = subprocess.run([converter, "-write_ini", str(ini)],
                                capture_output=True, timeout=30)
        if result.returncode or not ini.is_file():
            raise RuntimeError("Cannot determine FileConverter RAW reader capabilities")
        default = helpers.thermo_default_reader(ini)
        if helpers.thermo_reader_available(ini):
            return helpers.THERMO_READER, default
        return default, default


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
    preferred, default = reader_options(str(converter_path), cv_stat.st_size, cv_stat.st_mtime_ns)
    if preferred != "inprocess":
        log.event("RAW_READER_WARNING", "Built-in Thermo reader unavailable; using FileConverter default",
                  level=logging.WARNING, reader=preferred or "default")
    # Match the template's reader preference. For scientific runs, fail rather
    # than silently mix readers after a runtime failure on individual samples.
    flags = (*CONVERSION_FLAGS, "-RawToMzML:reader", preferred) if preferred else CONVERSION_FLAGS
    provenance = {
        "source": str(source),
        "size": st.st_size,
        "mtime_ns": st.st_mtime_ns,
        "converter": str(converter_path),
        "converter_size": cv_stat.st_size,
        "converter_mtime_ns": cv_stat.st_mtime_ns,
        "flags": list(flags),
        "reader": preferred or "default",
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
    command = [str(converter_path), "-in", str(source), "-out", str(temporary), *flags]
    log.event("CONVERSION_STARTED", "Converting Thermo RAW with original peak representation",
              input=str(source), mzml=str(output), reader=preferred or "default", command=command)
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
