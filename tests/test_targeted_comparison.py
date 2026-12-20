"""Synthetic comparison contracts; no instrument/native DLL required."""
import csv
import json
from pathlib import Path

import pytest

from src.targeted_acquisition.comparison import (
    PROTON, Decision, Target, compare, match, simulation_decisions, instrument_decisions, precursor_groups,
)
from src.targeted_acquisition.comparison_experiment import compare_experiment, log_folders


def tsv(path, data, fields=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields or list(data[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(data)


def js(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value), encoding="utf-8")


def target(id="t", mass=12000., cv=-40., charge=-1):
    return Target(id, mass, 9.5, 10.5, cv, charge, ("quality", "conditional"))


def decision(id="d", mass=12000., cv=-40., rt=10., charge=12, acquired=False, identified=False,
             basis="native_mass"):
    return Decision(id, "p1", mass, 1000 + PROTON, charge, rt, cv, acquired, identified,
                    "survey", basis)


def test_repeat_commands_do_not_inflate_target_count():
    summary, commands, targets = match([target(), target("other", 13000.)],
        [decision("d1"), decision("d2"), decision("d3", mass=14000.)])
    assert summary["matched_targets"] == 1
    assert summary["command_status"] == {"matched": 2, "ida_only_command": 1}
    assert summary["native_precursor_ids"] == 1
    assert summary["coverage"] == .5
    assert summary["acquired_ms2_commands"] == 0
    assert summary["by_reason"]["quality"] == {"matched": 1, "not_matched": 1}
    assert summary["by_reason"]["conditional"] == summary["by_reason"]["quality"]


def test_ppm_rt_cv_and_charge_constraints():
    summary, commands, _ = match([target(charge=12)],
        [decision("ok", mass=12000.11), decision("ppm", mass=12000.13),
         decision("rt", rt=10.6), decision("cv", cv=-50), decision("z", charge=11)],
        measured_cvs={-40.})
    assert [r["status"] for r in commands] == ["matched", "ida_only_command", "ida_only_command",
                                               "not_evaluable", "ida_only_command"]
    summary, _, _ = match([target()], [decision(rt=10.6)], rt_margin_seconds=6.01)
    assert summary["matched_targets"] == 1


def test_ambiguous_candidates_not_counted_as_confirmed():
    summary, commands, targets = match([target(), target("near", 12000.03)],
                                       [decision()])
    assert commands[0]["status"] == "ambiguous"
    assert summary["matched_targets"] == 0
    assert summary["target_status"] == {"ambiguous": 2}


def test_mz_only_is_tentative_and_never_ida_only():
    d = decision(mass=None, charge=None, basis="mz_only")
    summary, commands, targets = match([target(), target("other", 13000.)], [d])
    assert commands[0]["status"] == "tentative_mz"
    assert commands[0]["candidate_charges"] == "12;13"
    assert summary["matched_targets"] == 0
    assert summary["coverage"] is None
    assert summary["target_status"] == {"tentative_mz": 2}
    summary, commands, _ = match([target(mass=12010.)], [d])
    assert commands[0]["status"] == "mz_only_no_candidate"


def test_derived_mass_is_not_native_neutral_mass():
    summary, commands, _ = match([target()], [decision(basis="mass_from_logged_charge")])
    assert commands[0]["status"] == "tentative_mz"
    assert summary["matched_targets"] == 0


def test_unknown_cv_and_rt_range_excluded():
    summary, commands, targets = match([target(), target("unmeasured", cv=-50.), target("unknown", cv=None)],
                                        [decision(cv=None), decision("early", rt=4.)],
                                        measured_cvs={-40.}, rt_range=(5., 30.))
    assert summary["eligible_targets"] == 1
    assert summary["target_status"]["not_evaluable"] == 2
    assert [r["status"] for r in commands] == ["not_evaluable", "outside_analysis_rt_range"]


def test_native_simulation_schema_old_and_new(tmp_path):
    base = {"tracking_id": "a", "ms_level": "2", "disposition": "unfulfilled",
            "rt_seconds": "600", "precursor_mz": str(1000 + PROTON), "faims_cv": "-40"}
    file = tmp_path / "commands.tsv"
    tsv(file, [base, dict(base, tracking_id="agc", disposition="agc_empty_ack"),
               dict(base, tracking_id="ms3", ms_level="3")])
    old = simulation_decisions(file)
    assert len(old) == 1 and old[0].mass is None
    assert old[0].rt == 10 and old[0].acquired is False
    tsv(file, [dict(base, mono_mass="12000", charge="12", faims_enabled="1"),
               dict(base, tracking_id="off", mono_mass="12000", charge="12", faims_enabled="0")])
    new = simulation_decisions(file)
    assert new[0].mass == 12000 and new[0].charge == 12 and new[0].cv == -40
    assert new[1].cv is None


def test_instrument_uses_parent_survey_rt_and_real_result_evidence(tmp_path):
    base = {"tracking_id": "S1", "ms_level": "1", "scan_type": "survey", "parent_tracking_id": "",
            "precursor_id": "", "mono_mass": "", "precursor_mz": "", "charge": "",
            "faims_cv": "-40", "faims_enabled": "1"}
    ms2 = dict(base, tracking_id="R1", ms_level="2", scan_type="recording", parent_tracking_id="S1",
               precursor_id="p", mono_mass="12000", precursor_mz="1001", charge="12")
    tsv(tmp_path / "scan_commands.tsv", [base, ms2, dict(ms2, tracking_id="R2"),
                                        dict(ms2, tracking_id="AGC", scan_type="agc")])
    tsv(tmp_path / "scan_results.tsv", [{"tracking_id": "S1", "rt": "10", "ms_level": "1"},
                                       {"tracking_id": "R1", "rt": "10.8", "ms_level": "2"}])
    tsv(tmp_path / "identification.tsv", [{"tracking_id": "R1", "proteoform": "P", "ms_level": "2"}])
    decisions = instrument_decisions(tmp_path)
    assert len(decisions) == 2
    assert decisions[0].rt == 10 and decisions[0].rt_basis == "parent_survey"
    assert decisions[0].acquired and decisions[0].identified
    assert not decisions[1].acquired and not decisions[1].identified
    summary, _, _ = match([target()], decisions)
    assert summary["matched_targets"] == summary["matched_acquired_targets"] == summary["matched_logged_identified_targets"] == 1
    assert summary["acquired_ms2_commands"] == 1


def test_instrument_without_return_logs_does_not_invent_zero(tmp_path):
    tsv(tmp_path / "scan_commands.tsv", [{"tracking_id": "R1", "ms_level": "2", "scan_type": "recording",
        "parent_tracking_id": "", "precursor_id": "p", "mono_mass": "12000", "precursor_mz": "1001",
        "charge": "12", "faims_cv": "-40", "faims_enabled": "1"}])
    d = instrument_decisions(tmp_path)
    assert d[0].acquired is None and d[0].rt is None
    summary, _, _ = match([target()], d)
    assert summary["acquired_ms2_commands"] is None
    assert summary["matched_acquired_targets"] is None


def test_log_folder_association_excludes_other_names_and_old_folders(tmp_path):
    names = ["AA_2026-12-07-12-00-00", "AA_2026-12-07-12-00-00_2",
             "AAB_2026-12-07-12-00-00", "AA_backup"]
    for name in names:
        (tmp_path / name).mkdir()
    assert {p.name for p in log_folders(tmp_path, "AA.raw")} == set(names[:2])


def experiment_fixture(tmp_path):
    analysis = tmp_path / "analysis"
    js(analysis / "analysis-manifest.json", {"state": "complete", "experiment_id": "E",
                                               "settings": {"rt-filter-enabled": False}})
    inclusion = analysis / "inclusion_list" / "inclusion_list_details.tsv"
    base = {"mass": "12000", "rt_start": "9.5", "rt_end": "10.5", "charge": "-1",
            "reason": "quality;conditional", "cv": "-40", "cv_group": "cv_m40", "consensus_feature_id": "1"}
    tsv(inclusion, [base, dict(base, cv="-60", cv_group="cv_m60")])
    record = {"experiment_id": "E", "source": "simulation", "full_replay": True,
              "managed": True, "runs": {}}
    for name in ("AA", "GA"):
        folder = tmp_path / name
        source = tmp_path / (name + ".raw")
        js(folder / "simulation.json", {"experiment_id": "E", "state": "complete", "max_scans": "all",
                                        "source": str(source)})
        js(folder / "method.json", {"faims": {"cv_values": [-40]}, "precursor_selection": {"targeting": "none"}})
        tsv(folder / "commands.tsv", [{"tracking_id": "R1", "ms_level": "2", "disposition": "unfulfilled",
            "rt_seconds": "600", "precursor_mz": "1001", "mono_mass": "12000", "charge": "12",
            "faims_cv": "-40", "faims_enabled": "1"}])
        tsv(analysis / "deconv" / name / "cv_groups.tsv",
            [{"cv_volts": "-40", "processing_status": "complete"}, {"cv_volts": "-60", "processing_status": "complete"}])
        record["runs"][name.casefold()] = {"state": "complete", "directory": str(folder), "file_path": str(source)}
    return record, analysis


def test_experiment_union_only_measured_replay_cv(tmp_path):
    record, analysis = experiment_fixture(tmp_path)
    out, summary = compare_experiment(record, analysis)
    assert summary["state"] == "complete"
    assert summary["matched_targets"] == summary["eligible_targets"] == 1
    assert summary["target_status"] == {"matched": 1, "not_evaluable": 1}
    assert summary["command_status"]["matched"] == 2
    assert (out / "aa" / "command_matches.tsv").is_file()
    assert (out / "experiment_target_coverage.tsv").is_file()
    again, _ = compare_experiment(record, analysis, ppm=20)
    assert again != out


def test_wrong_experiment_or_targeted_log_is_unavailable(tmp_path):
    record, analysis = experiment_fixture(tmp_path)
    js(tmp_path / "AA" / "simulation.json", {"experiment_id": "OTHER", "state": "complete",
                                             "max_scans": "all", "source": str(tmp_path / "AA.raw")})
    js(tmp_path / "GA" / "method.json", {"faims": {"cv_values": [-40]}, "precursor_selection": {"targeting": "inclusion"}})
    _, summary = compare_experiment(record, analysis)
    assert summary["state"] == "partial"
    assert summary["eligible_targets"] == 0
    assert summary["confirmed_coverage_lower_bound"] is None
    assert all(r["state"] == "unavailable" for r in summary["acquisitions"])


def test_inferred_precursor_groups_are_anchored_and_not_chained():
    from dataclasses import replace
    ds = [replace(decision("a", rt=10.), precursor_id=""),
          replace(decision("b", rt=10.4), precursor_id=""),
          replace(decision("c", rt=10.8), precursor_id=""),
          replace(decision("legacy", mass=None, charge=None, basis="mz_only"), precursor_id="")]
    _, commands, _ = match([target()], ds)
    groups, unresolved = precursor_groups(ds, commands, ppm=10.)
    assert len(groups) == 2
    assert [g["ms2_commands"] for g in groups] == [2, 1]
    assert all(g["group_basis"] == "inferred" for g in groups)
    assert unresolved == 1


def test_native_precursor_groups_keep_native_ids_and_ambiguity():
    ds = [decision("a"), decision("b", rt=10.2), decision("c", mass=13000.)]
    _, commands, _ = match([target(), target("other", 13000.)], ds)
    groups, unresolved = precursor_groups(ds, commands, ppm=10.)
    assert len(groups) == 1
    assert groups[0]["group_basis"] == "native"
    assert groups[0]["status"] == "ambiguous"
    assert unresolved == 0
