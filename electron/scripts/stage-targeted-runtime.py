"""Stage one coherent native artifact and managed simulator into official Electron payload."""
import argparse
import json
from pathlib import Path
import shutil
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from src.targeted_acquisition.runtime import SOURCE_COMMIT, SIMULATOR_COMMIT, sha256, TOOLS

def stage(native, simulator, payload, simulator_source):
    native, simulator, payload = map(Path,(native, simulator, payload))
    if (native/"source-parent-commit.txt").read_text(encoding="utf-8-sig").strip() != SOURCE_COMMIT:
        raise ValueError("Wrong OpenMS source revision")
    if simulator_source != SIMULATOR_COMMIT:
        raise ValueError("Wrong simulator source revision")
    for line in (native/"SHA256SUMS.txt").read_text(encoding="utf-8-sig").splitlines():
        expected, rel = line.split("  ",1)
        file = (native/rel).resolve()
        if not file.is_relative_to(native.resolve()) or sha256(file) != expected:
            raise ValueError(f"Native artifact checksum mismatch: {rel}")
    # Do not overlay a different OpenMS version on top of an existing payload.
    dest = payload/"openms/bin"
    share = payload/"share/OpenMS"
    if dest.exists() or share.exists():
        raise ValueError("Start with a clean native payload; mixing DLL versions is unsupported")
    required = (*TOOLS,"FLASHTnT","FLASHAnnotator","DecoyDatabase")
    missing = [t for t in required if not (native/"bin"/(t+".exe")).is_file()]
    if missing:
        raise ValueError("Full FLASHApp runtime missing tools: "+", ".join(missing))
    if not simulator.is_file() or simulator.name.casefold() != "flash.simulator.exe":
        raise ValueError("Missing standalone simulator executable")
    shutil.copytree(native/"bin",dest)
    shutil.copytree(native/"share/OpenMS",share)
    shutil.copy2(simulator,dest/"Flash.Simulator.exe")
    # Match the existing stage-openms.sh redistribution of the MSVC runtime.
    import os
    system = Path(os.environ.get("SystemRoot","C:/Windows"))/"System32"
    for dll in ("vcruntime140.dll","vcruntime140_1.dll","msvcp140.dll","msvcp140_1.dll","msvcp140_2.dll","concrt140.dll","vcomp140.dll"):
        if not (dest/dll).exists() and (system/dll).is_file():
            shutil.copy2(system/dll,dest/dll)
    files = {p.relative_to(payload).as_posix():sha256(p) for root in (dest,share) for p in root.rglob("*") if p.is_file()}
    manifest = {"openms_source":SOURCE_COMMIT,"openms_build":(native/"openms-commit.txt").read_text(encoding="utf-8-sig").strip(),
                "simulator_source":simulator_source,"files":files}
    (payload/"targeted-runtime.json").write_text(json.dumps(manifest,indent=2),encoding="utf-8")

if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("native"); p.add_argument("simulator"); p.add_argument("payload")
    p.add_argument("--simulator-source",required=True)
    a=p.parse_args()
    stage(a.native,a.simulator,a.payload,a.simulator_source)
