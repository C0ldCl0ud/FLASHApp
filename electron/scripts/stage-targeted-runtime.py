"""Stage a coherent, explicitly selected native runtime into the Electron payload."""
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from src.targeted_acquisition.runtime import (
    FULL_WINDOWS_TOOLS, REQUIRED_DLLS, sha256, valid_revision, runtime_files, verify_bundled_runtime,
)


def stage(native, simulator, payload, *, openms_build, simulator_source, openms_run, simulator_run):
    native, simulator, payload = map(Path,(native, simulator, payload))
    source = (native/"source-parent-commit.txt").read_text(encoding="utf-8-sig").strip()
    build = (native/"openms-commit.txt").read_text(encoding="utf-8-sig").strip()
    if build != openms_build or not all(map(valid_revision,(source,build,simulator_source))):
        raise ValueError("Native artifact provenance does not match selected successful run")
    required = [native/"bin"/(t+".exe") for t in FULL_WINDOWS_TOOLS]
    required += [native/"bin"/d for d in REQUIRED_DLLS]
    missing = [p.name for p in required if not p.is_file()]
    if missing:
        raise ValueError("Full FLASHApp runtime missing tools or DLLs: "+", ".join(missing))
    if not (native/"share/OpenMS").is_dir():
        raise ValueError("Missing OpenMS shared data")
    expected = {}
    for line in (native/"SHA256SUMS.txt").read_text(encoding="utf-8-sig").splitlines():
        digest, rel = line.split("  ",1)
        if not re.fullmatch(r"[0-9a-f]{64}",digest) or rel in expected:
            raise ValueError("Invalid native artifact checksum inventory")
        expected[rel] = digest
    actual = {file.relative_to(native).as_posix():file for root in (native/"bin",native/"share")
              for file in root.rglob("*") if file.is_file()}
    if not expected or set(expected) != set(actual):
        raise ValueError("Native artifact checksum inventory mismatch")
    for rel,file in actual.items():
        if not file.resolve().is_relative_to(native.resolve()) or sha256(file) != expected[rel]:
            raise ValueError(f"Native artifact checksum mismatch: {rel}")
    dest, share = payload/"openms/bin", payload/"share/OpenMS"
    if dest.exists() or share.exists() or (payload/"targeted-runtime.json").exists():
        raise ValueError("Start with a clean native payload; mixing DLL versions is unsupported")
    if not simulator.is_file() or simulator.name.casefold() != "flash.simulator.exe":
        raise ValueError("Missing standalone simulator executable")
    if (native/"bin/Flash.Simulator.exe").exists():
        raise ValueError("Native artifact already contains a simulator; refuse mixed sources")
    shutil.copytree(native/"bin",dest)
    shutil.copytree(native/"share/OpenMS",share)
    shutil.copy2(simulator,dest/"Flash.Simulator.exe")
    system = Path(os.environ.get("SystemRoot","C:/Windows"))/"System32"
    for dll in ("vcruntime140.dll","vcruntime140_1.dll","msvcp140.dll","msvcp140_1.dll","msvcp140_2.dll","concrt140.dll","vcomp140.dll"):
        if not (dest/dll).exists() and (system/dll).is_file():
            shutil.copy2(system/dll,dest/dll)
    manifest = {"schema_version":1,"openms_source":source,"openms_build":build,
                "simulator_source":simulator_source,"openms_run":openms_run,"simulator_run":simulator_run,
                "files":{rel:sha256(file) for rel,file in runtime_files(payload).items()}}
    (payload/"targeted-runtime.json").write_text(json.dumps(manifest,indent=2),encoding="utf-8")
    verify_bundled_runtime(payload)


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("native"); p.add_argument("simulator"); p.add_argument("payload")
    for option in ("openms-build","simulator-source","openms-run","simulator-run"):
        p.add_argument("--"+option,required=True)
    a=p.parse_args()
    stage(a.native,a.simulator,a.payload,openms_build=a.openms_build,simulator_source=a.simulator_source,
          openms_run=a.openms_run,simulator_run=a.simulator_run)
