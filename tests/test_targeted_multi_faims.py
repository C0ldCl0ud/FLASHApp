"""M3 producer/native audit and M2 actual replay scope tests."""
import csv
import json
from pathlib import Path
from unittest.mock import patch

import pytest

from src.targeted_acquisition.simulation import verified_replay, producer_command
from src.targeted_acquisition.comparison_experiment import measured_cvs
from src.targeted_acquisition.comparison import simulation_decisions


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value), encoding="utf-8")


def write_tsv(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(data[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(data)


def fixture(folder):
    folder.mkdir(parents=True, exist_ok=True)
    groups = [{"cv": -40, "ms1_count": 2}, {"cv": -60, "ms1_count": 1},
              {"cv": 0, "ms1_count": 1}, {"cv": None, "ms1_count": 1}]
    plan = {"schema_version": 1, "mode": "recorded-cv", "scan_count": 5,
            "source_groups": groups, "replay_groups": groups, "all_source_ms1": True,
            "requested_cv": None, "max_scans": None}
    write_json(folder / "replay-plan.json", plan)
    write_json(folder / "replay-consumer.json", {"schema_version": 1, "mode": "recorded-cv",
                                                "state": "complete", "scan_count": 5})
    write_json(folder / "producer_complete.json", {"schema_version": 1, "scan_count": 5})
    write_json(folder / "consumer_status.json", {"state": "complete", "last_received_sequence": 5,
                                                  "last_completed_sequence": 5})
    published, commands = [], []
    for i, cv in enumerate((-40, -60, -40, 0, None), 1):
        cv_text = str(cv) if cv is not None else ""
        published.append({"sequence": i, "rt_seconds": i*2, "native_scan_number": 100+i,
                          "faims_enabled": int(cv is not None), "faims_cv": cv_text})
        command = {"sequence": i, "rt_seconds": i*2, "tracking_id": f"cv_route_{cv}:S{i}",
                   "ms_level": "1", "disposition": "survey_echo", "faims_enabled": int(cv is not None),
                   "faims_cv": cv_text or "0", "source_faims_enabled": int(cv is not None),
                   "source_faims_cv": cv_text, "original_scan_number": 100+i,
                   "precursor_mz": "", "mono_mass": "", "charge": ""}
        commands.append(command)
        if i in (1, 2):
            commands.append(dict(command, ms_level="2", disposition="unfulfilled",
                                 tracking_id=f"cv_route_{cv}:R1", precursor_mz="1001",
                                 mono_mass="12000", charge="12"))
    write_tsv(folder / "replay_log.tsv", published)
    write_tsv(folder / "commands.tsv", commands)
    return plan, published, commands


def test_audit_actual_interleaved_cvs_and_commands(tmp_path):
    fixture(tmp_path)
    audit = verified_replay(tmp_path)
    assert audit["all_source_ms1"]
    assert audit["replayed_cv_groups"] == [
        {"cv": -40, "ms1_count": 2, "ms2_requests": 1},
        {"cv": -60, "ms1_count": 1, "ms2_requests": 1},
        {"cv": 0, "ms1_count": 1, "ms2_requests": 0},
        {"cv": None, "ms1_count": 1, "ms2_requests": 0}]
    decisions = simulation_decisions(tmp_path / "commands.tsv")
    assert len(decisions) == 2 and {d.cv for d in decisions} == {-40, -60}
    assert len({d.id for d in decisions}) == 2


@pytest.mark.parametrize("kind", ["wrong_cv", "wrong_source_id", "missing_survey", "wrong_count", "bad_scope"])
def test_audit_rejects_mismatches(tmp_path, kind):
    plan, published, commands = fixture(tmp_path)
    if kind == "wrong_cv":
        commands[0]["faims_cv"] = -60
    elif kind == "wrong_source_id":
        commands[0]["original_scan_number"] = 999
    elif kind == "missing_survey":
        commands.pop(0)
    elif kind == "wrong_count":
        write_json(tmp_path / "replay-consumer.json", {"schema_version": 1, "mode": "recorded-cv",
                                                        "state": "complete", "scan_count": 4})
    else:
        plan["all_source_ms1"] = False
        write_json(tmp_path / "replay-plan.json", plan)
    write_tsv(tmp_path / "commands.tsv", commands)
    with pytest.raises(ValueError):
        verified_replay(tmp_path)


def test_comparison_uses_audited_cvs_not_authored_template(tmp_path):
    folder = tmp_path / "run"
    fixture(folder)
    analysis = tmp_path / "analysis"
    write_tsv(analysis / "deconv" / "AA" / "cv_groups.tsv",
              [{"cv_volts": str(cv), "processing_status": "complete"} for cv in (-40, -60, -80, 0)])
    run = {"file_path": "/data/AA.raw", "directory": str(folder)}
    method = {"faims": {"cv_values": [-45]}}
    assert measured_cvs(analysis, run, method, "simulation") == {-40, -60, 0}


def test_command_defaults_to_all_cvs_and_allows_strict_mode(tmp_path):
    raw = tmp_path / "AA.raw"
    raw.touch()
    with patch("src.targeted_acquisition.simulation.to_wsl_path", side_effect=lambda p: "/mnt/c/" + Path(p).name):
        cmd = producer_command(project="/mnt/c/project", environment="test", input_file=str(raw), run_dir=str(tmp_path))
        assert "--replay-mode recorded-cv" in cmd[-1]
        assert " --cv " not in cmd[-1]
        cmd = producer_command(project="/mnt/c/project", environment="test", input_file=str(raw), run_dir=str(tmp_path),
                               replay_mode="native-cycle", cv="-60")
        assert "--replay-mode native-cycle" in cmd[-1] and "--cv -60.0" in cmd[-1]


def test_native_literal_quote_tracking_ids(tmp_path):
    from src.targeted_acquisition.simulation import summarize
    _, published, commands = fixture(tmp_path)
    for i, command in enumerate(commands):
        # The C# native logger writes String.Join with no CSV escaping.
        native_id = '"' + str(i) + 'S'
        command["tracking_id"] = "cv_route_1:" + native_id
        command["native_tracking_id"] = native_id
    fields = list(commands[0])
    with (tmp_path / "commands.tsv").open("w", encoding="utf-8", newline="") as stream:
        stream.write("\t".join(fields) + "\r\n")
        for command in commands:
            stream.write("\t".join(str(command[k]) for k in fields) + "\r\n")
    audit = summarize(tmp_path)
    assert audit["scans_completed"] == 5
    assert audit["commands_by_disposition"] == {"survey_echo": 5, "unfulfilled": 2}
    assert audit["ms2_requests_unfulfilled"] == 2
    assert [d.id for d in simulation_decisions(tmp_path / "commands.tsv")] == [
        command["tracking_id"] for command in commands if command["disposition"] == "unfulfilled"]
