"""Local runtime checks for targeted acquisition; never contact the instrument."""
import hashlib
import json
import os
import re
from pathlib import Path
import shutil
import subprocess
import tempfile

TOOLS = ("FileConverter", "FileFilter", "IonMobilityBinning", "PeakPickerHiRes", "FLASHDeconv", "FLASHQuantConsensus")
FULL_WINDOWS_TOOLS = (*TOOLS, "FLASHTnT", "FLASHAnnotator", "DecoyDatabase")
REQUIRED_DLLS = ("OpenMS.dll", "OpenMS_CLI.dll", "OpenSwathAlgo.dll")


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


def valid_revision(value):
    return isinstance(value, str) and re.fullmatch(r"[0-9a-f]{40}", value) is not None


def runtime_files(payload):
    payload = Path(payload)
    return {p.relative_to(payload).as_posix(): p for root in
            (payload/"openms/bin", payload/"share/OpenMS") for p in root.rglob("*") if p.is_file()}


def verify_bundled_runtime(payload):
    """Verify recorded provenance and complete staged file inventory."""
    payload = Path(payload)
    manifest = json.loads((payload/"targeted-runtime.json").read_text(encoding="utf-8"))
    if manifest.get("schema_version") != 1 or any(not valid_revision(manifest.get(key))
            for key in ("openms_source", "openms_build", "simulator_source")):
        raise ValueError("Invalid targeted runtime provenance")
    actual = runtime_files(payload)
    required = {"openms/bin/"+t+".exe" for t in FULL_WINDOWS_TOOLS}
    required.update("openms/bin/"+d for d in (*REQUIRED_DLLS, "Flash.Simulator.exe"))
    if not required <= actual.keys() or not any(p.startswith("share/OpenMS/") for p in actual):
        raise ValueError("Incomplete installed runtime")
    if set(manifest["files"]) != set(actual):
        raise ValueError("Runtime integrity inventory mismatch")
    for rel, target in actual.items():
        if not target.resolve().is_relative_to(payload.resolve()) or sha256(target) != manifest["files"][rel]:
            raise ValueError(f"Runtime integrity check failed: {rel}")
    return manifest
