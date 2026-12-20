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

def staging_module():
    script=Path(__file__).resolve().parents[1]/"electron/scripts/stage-targeted-runtime.py"
    spec=importlib.util.spec_from_file_location("stage_targeted",script)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def fixture_native(tmp_path):
    native=tmp_path/"native"
    for name in [*(t+".exe" for t in runtime.FULL_WINDOWS_TOOLS), *runtime.REQUIRED_DLLS]:
        file=native/"bin"/name
        file.parent.mkdir(parents=True,exist_ok=True)
        file.write_bytes(name.encode())
    data=native/"share/OpenMS/example"
    data.parent.mkdir(parents=True)
    data.write_bytes(b"data")
    (native/"source-parent-commit.txt").write_text("a"*40)
    (native/"openms-commit.txt").write_text("b"*40)
    (native/"SHA256SUMS.txt").write_text("\n".join(
        runtime.sha256(file)+"  "+file.relative_to(native).as_posix()
        for root in (native/"bin",native/"share") for file in root.rglob("*") if file.is_file()))
    simulator=tmp_path/"Flash.Simulator.exe"
    simulator.write_bytes(b"simulator")
    return native,simulator,tmp_path/"payload"


def stage_fixture(paths, **changes):
    kwargs=dict(openms_build="b"*40,simulator_source="c"*40,
                openms_run="example/native@123",simulator_run="example/simulator@456")
    kwargs.update(changes)
    staging_module().stage(*paths,**kwargs)


def test_runtime_manifest_detects_tampering(tmp_path):
    paths=fixture_native(tmp_path)
    stage_fixture(paths)
    payload=paths[2]
    manifest=runtime.verify_bundled_runtime(payload)
    assert manifest["simulator_source"]=="c"*40
    (payload/"openms/bin/OpenMS.dll").write_bytes(b"changed")
    with pytest.raises(ValueError,match="integrity"):
        runtime.verify_bundled_runtime(payload)


def test_staging_rejects_incomplete_native_runtime(tmp_path):
    paths=fixture_native(tmp_path)
    (paths[0]/"bin/FLASHTnT.exe").unlink()
    with pytest.raises(ValueError,match="missing tools"):
        stage_fixture(paths)


def test_staging_rejects_wrong_build(tmp_path):
    with pytest.raises(ValueError,match="provenance"):
        stage_fixture(fixture_native(tmp_path),openms_build="d"*40)


def test_staging_rejects_unlisted_file(tmp_path):
    paths=fixture_native(tmp_path)
    (paths[0]/"bin/foreign.dll").write_bytes(b"unexpected")
    with pytest.raises(ValueError,match="inventory"):
        stage_fixture(paths)


def test_staging_rejects_empty_checksums(tmp_path):
    paths=fixture_native(tmp_path)
    (paths[0]/"SHA256SUMS.txt").write_text("")
    with pytest.raises(ValueError,match="inventory"):
        stage_fixture(paths)


def test_installed_inventory_rejects_extra_files(tmp_path):
    paths=fixture_native(tmp_path)
    stage_fixture(paths)
    (paths[2]/"openms/bin/extra.dll").write_bytes(b"unexpected")
    with pytest.raises(ValueError,match="inventory"):
        runtime.verify_bundled_runtime(paths[2])


def test_simulator_rejects_old_executable(tmp_path):
    exe=tmp_path/"Flash.Simulator.exe"
    exe.write_bytes(b"stub")
    with patch.object(runtime.shutil,"which",return_value=None), \
         patch.object(runtime,"os",SimpleNamespace(name="nt")), \
         patch.object(runtime.subprocess,"run",return_value=SimpleNamespace(returncode=0,stdout="old help",stderr="")) as run:
        result=runtime.check_runtime({},simulation=True,simulator=str(exe))
    assert not result[-1]["ok"]
    assert run.call_args.args[0][-1]=="--check-runtime"

