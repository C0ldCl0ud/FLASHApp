import importlib.util
import json
from pathlib import Path
from unittest.mock import patch
from types import SimpleNamespace
import pytest
from src.targeted_acquisition import runtime

def test_missing_tools_are_reported():
    with patch.object(runtime.shutil,"which",return_value=None):
        findings=runtime.check_runtime({})
    assert len(findings)==6
    assert not any(row["ok"] for row in findings)

def test_consensus_capability_is_required():
    def run(command, **kwargs):
        Path(command[-1]).write_text("<ini>old tool</ini>")
        return SimpleNamespace(returncode=0)
    with patch.object(runtime.shutil,"which",side_effect=lambda name:name), patch.object(runtime.subprocess,"run",side_effect=run):
        findings=runtime.check_runtime({})
    assert [r["component"] for r in findings if not r["ok"]]==["FLASHQuantConsensus"]

def test_runtime_manifest_detects_tampering(tmp_path):
    file=tmp_path/"OpenMS.dll"
    file.write_bytes(b"native")
    manifest={"openms_source":runtime.SOURCE_COMMIT,"simulator_source":runtime.SIMULATOR_COMMIT,"files":{"OpenMS.dll":runtime.sha256(file)}}
    (tmp_path/"targeted-runtime.json").write_text(json.dumps(manifest))
    assert runtime.verify_bundled_runtime(tmp_path)==manifest
    file.write_bytes(b"changed")
    with pytest.raises(ValueError,match="integrity"):
        runtime.verify_bundled_runtime(tmp_path)

def test_staging_rejects_incomplete_native_runtime(tmp_path):
    script=Path(__file__).resolve().parents[1]/"electron/scripts/stage-targeted-runtime.py"
    spec=importlib.util.spec_from_file_location("stage_targeted",script)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    native=tmp_path/"native"; native.mkdir()
    (native/"source-parent-commit.txt").write_text(runtime.SOURCE_COMMIT)
    (native/"SHA256SUMS.txt").write_text("")
    with pytest.raises(ValueError,match="missing tools"):
        module.stage(native,tmp_path/"Flash.Simulator.exe",tmp_path/"payload",runtime.SIMULATOR_COMMIT)


def test_simulator_rejects_old_executable(tmp_path):
    exe=tmp_path/"Flash.Simulator.exe"
    exe.write_bytes(b"stub")
    with patch.object(runtime.shutil,"which",return_value=None), \
         patch.object(runtime,"os",SimpleNamespace(name="nt")), \
         patch.object(runtime.subprocess,"run",return_value=SimpleNamespace(returncode=0,stdout="old help",stderr="")) as run:
        result=runtime.check_runtime({},simulation=True,simulator=str(exe))
    assert not result[-1]["ok"]
    assert run.call_args.args[0][-1]=="--check-runtime"

