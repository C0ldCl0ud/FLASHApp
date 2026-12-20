"""Local runtime checks for targeted acquisition; never contact the instrument."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

TOOLS = ("FileConverter", "FileFilter", "IonMobilityBinning", "PeakPickerHiRes", "FLASHDeconv", "FLASHQuantConsensus")
SOURCE_COMMIT = "13c724aa6e9f25f65f973db2584a942e89c0609d"
SIMULATOR_COMMIT = "e4910bfa3631d32c37dd2f6dcb41011af8f6660c"


def bundled_simulator():
    candidate = Path(__file__).resolve().parents[2] / "openms/bin/Flash.Simulator.exe"
    return str(candidate) if candidate.is_file() else ""


def sha256(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check_runtime(settings, *, simulation=False, simulator=""):
    """Capability checks, not proof of native ABI correctness or hardware readiness."""
    findings = []
    for tool, key in zip(TOOLS, ("fileconverter","filefilter","ionmobilitybinning","peakpicker","flashdeconv","consensus")):
        executable = shutil.which(settings.get(key+"-executable", tool))
        try:
            if not executable:
                raise ValueError("Executable not found")
            with tempfile.TemporaryDirectory() as tmp:
                ini = Path(tmp)/"tool.ini"
                result = subprocess.run([executable,"-write_ini",str(ini)], capture_output=True, timeout=30)
                if result.returncode or not ini.is_file() or not ini.stat().st_size:
                    raise ValueError(f"Cannot initialize tool (exit {result.returncode})")
                if tool == "FLASHQuantConsensus" and "out_membership" not in ini.read_text(encoding="utf-8"):
                    raise ValueError("Missing native membership export")
            findings.append({"component":tool,"ok":True,"detail":str(executable)})
        except (OSError,ValueError,subprocess.TimeoutExpired) as exc:
            findings.append({"component":tool,"ok":False,"detail":str(exc)})
    if simulation:
        candidate = Path(simulator or bundled_simulator())
        ok = candidate.is_file() and candidate.name.casefold() == "flash.simulator.exe"
        findings.append({"component":"FlashIDA simulator","ok":ok,"detail":str(candidate) if ok else "Select matching Flash.Simulator.exe"})
    return findings


def verify_bundled_runtime(payload):
    """Verify the pinned runtime manifest and staged file hashes."""
    payload = Path(payload)
    manifest = json.loads((payload/"targeted-runtime.json").read_text(encoding="utf-8"))
    if manifest["openms_source"] != SOURCE_COMMIT or manifest["simulator_source"] != SIMULATOR_COMMIT:
        raise ValueError("Unexpected targeted runtime source revision")
    for rel, expected in manifest["files"].items():
        target = (payload/rel).resolve()
        if not target.is_relative_to(payload.resolve()) or not target.is_file() or sha256(target) != expected:
            raise ValueError(f"Runtime integrity check failed: {rel}")
    return manifest
