"""Reader policy and cache provenance, without a vendor RAW runtime."""
import json
from pathlib import Path
import sys
from unittest.mock import Mock, patch
from types import SimpleNamespace
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src/targeted_backend"))
from tdp_quick_inspect import processing as p


@pytest.mark.parametrize("default,restrictions,wanted", [
    ("external","external,inprocess","inprocess"),
    ("inprocess","external,inprocess","inprocess"),
    ("external","external","external"),
    (None,None,None),
])
def test_reader_selection(tmp_path, default, restrictions, wanted):
    p.reader_options.cache_clear()
    def probe(command, **kwargs):
        item = "" if default is None else (
            f'<ITEM name="reader" value="{default}" restrictions="{restrictions}"/>')
        Path(command[-1]).write_text(f'<PARAMETERS><NODE name="RawToMzML">{item}</NODE></PARAMETERS>')
        return SimpleNamespace(returncode=0)
    with patch.object(p.subprocess,"run",side_effect=probe):
        assert p.reader_options(str(tmp_path/"FileConverter"),1,2)==(wanted,default)


def test_conversion_reader_and_cache_identity(tmp_path):
    source=tmp_path/"sample.raw"
    source.write_bytes(b"raw")
    converter=tmp_path/"FileConverter"
    converter.write_bytes(b"tool")
    cache=tmp_path/"cache"
    commands=[]
    class Process:
        stdout=[]
        def __enter__(self): return self
        def __exit__(self,*args): pass
        def wait(self): return 0
    def convert(command,**kwargs):
        commands.append(command)
        Path(command[command.index("-out")+1]).write_bytes(b"mzml")
        return Process()
    with patch.object(p.shutil,"which",return_value=str(converter)), patch.object(p.subprocess,"Popen",side_effect=convert):
        with patch.object(p,"reader_options",return_value=("inprocess","external")):
            first=p.ensure_indexed_mzml(source,cache,str(converter),False,Mock())
            assert first==p.ensure_indexed_mzml(source,cache,str(converter),False,Mock())
        with patch.object(p,"reader_options",return_value=("external","external")):
            second=p.ensure_indexed_mzml(source,cache,str(converter),False,Mock())
    assert first!=second
    assert len(commands)==2
    for cmd, reader in zip(commands,("inprocess","external")):
        assert cmd[cmd.index("-RawToMzML:reader")+1]==reader
        assert "-RawToMzML:no_peak_picking" in cmd
    assert json.loads(first.with_suffix(".json").read_text())["provenance"]["reader"]=="inprocess"


def test_existing_mzml_does_not_probe_converter(tmp_path):
    source=tmp_path/"sample.mzML"
    source.touch()
    with patch.object(p,"reader_options",side_effect=AssertionError("unexpected probe")):
        assert p.ensure_indexed_mzml(source,tmp_path/"cache","missing",False,Mock())==source
