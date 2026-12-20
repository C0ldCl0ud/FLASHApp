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
SIMULATOR_COMMIT = "4f3fef7379f4f03852851d81fdad79b4c3bf602e"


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
        candidate = Path(simulator or bundled_simulator()).expanduser()
        try:
            from .simulation import is_wsl, to_wsl_path
            if is_wsl() and simulator and not candidate.is_absolute():
                candidate = Path(to_wsl_path(simulator))
            candidate = candidate.resolve()
            if not candidate.is_file() or candidate.name.casefold() != "flash.simulator.exe":
                raise ValueError("Select matching Flash.Simulator.exe")
            if os.name != "nt" and not is_wsl():
                raise ValueError("Simulator requires Windows or WSL")
            result = subprocess.run([str(candidate), "--check-runtime"], cwd=candidate.parent,
                                    capture_output=True, text=True, errors="replace", timeout=60)
            if result.returncode or "Required exports present" not in result.stdout:
                raise ValueError("Simulator runtime check failed: " + (result.stderr or result.stdout)[-1500:])
            findings.append({"component":"FlashIDA simulator","ok":True,"detail":result.stdout.strip()})
        except (OSError,ValueError,subprocess.TimeoutExpired) as exc:
            findings.append({"component":"FlashIDA simulator","ok":False,"detail":str(exc)})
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
