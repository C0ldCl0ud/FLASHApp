"""M4 scientific-policy and instrument-handoff contracts; no hardware."""
import csv
import json
from pathlib import Path
from unittest.mock import patch
from types import SimpleNamespace

import pytest

from src import flashida_ms2 as m
from src.flashida_controller import ExperimentController
from src.flashida_acquisition import AcquisitionSession


def js(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value), encoding="utf-8")


def tsv(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(data[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(data)


def fixture(root):
    sample_ids = ["AA", "AB", "GA", "GB"]
    plan = {"runs": [{"file_path": str(root / (sample + ".raw")), "sample_id": sample,
                      "condition": "acetate" if sample.startswith("A") else "glucose",
                      "biological_replicate": str(i+1)} for i, sample in enumerate(sample_ids)],
            "contrasts": [{"contrast_id": "g_vs_a", "condition_a": "glucose", "condition_b": "acetate"}]}
    controller = ExperimentController(root / "ms1", "instrument", plan)
    for r in plan["runs"]:
        controller.update_run(r["file_path"], "running")
        controller.update_run(r["file_path"], "complete")
    controller.finish(True)
    record = controller.record
    analysis = root / "analysis"
    js(analysis / "analysis-manifest.json", {"state": "complete", "experiment_id": record["experiment_id"],
                                           "settings": {"rt-margin-seconds": 30}})
    js(analysis / "launch.json", {"state": "complete"})
    folder = analysis / "alignment" / "cv_m40"
    order = [{"run_id": s, "sample_id": s, "condition": "acetate" if s.startswith("A") else "glucose",
              "cv_group": "cv_m40", "cv_volts": "-40"} for s in sample_ids]
    tsv(folder / "run_order.tsv", order)
    members = []
    features = {s: [] for s in sample_ids}
    for fid, present in (("conditional", {"AA", "AB"}), ("differential", set(sample_ids)),
                         ("quality", {"AA", "GA"})):
        for s in sample_ids:
            yes = s in present
            members.append({"consensus_feature_id": fid, "sample_id": s, "run_id": s,
                            "detected": str(yes).lower(), "source_feature_index": fid if yes else ""})
            if yes:
                features[s].append({"FeatureIndex": fid, "OriginalApexRetentionTime": "12" if s == "AA" else "10"})
    tsv(folder / "feature_membership.tsv", members)
    for s, values in features.items():
        tsv(folder / "aligned_features" / (s + ".tsv"), values)
    base = {"mass": "12000", "charge": "-1", "rt_start": "9.5", "rt_end": "10.5", "priority": "2",
            "cv": "-40", "cv_group": "cv_m40", "consensus_feature_id": "conditional",
            "reason": "quality;conditional", "conditional_contrasts": "g_vs_a",
            "statistics": "[]", "original_apex_rt_min": "10"}
    targets = [base, dict(base, consensus_feature_id="differential", mass="13000", reason="diff_abundance",
                          conditional_contrasts="", statistics=json.dumps([{"contrast": "g_vs_a", "condition_a": "glucose",
                              "condition_b": "acetate", "log2_fold_change": 1.5}])),
                    dict(base, consensus_feature_id="quality", mass="14000", reason="quality", conditional_contrasts="")]
    # Singleton CV in only AA and an unannotated master candidate.
    tsv(analysis / "alignment" / "cv_m60" / "run_order.tsv", [dict(order[0], cv_group="cv_m60", cv_volts="-60")])
    targets.extend([dict(base, cv_group="cv_m60", cv="-60", consensus_feature_id="1", mass="15000", reason="quality",
                         conditional_contrasts=""), dict(base, cv_group="no_cv", cv="", consensus_feature_id="2",
                             mass="16000", reason="quality", conditional_contrasts="")])
    tsv(analysis / "inclusion_list" / "inclusion_list_details.tsv", targets)
    template = root / "template.json"
    js(template, {"global": {"duration": 30}, "deconvolution": {"tol": [10, 10, 10]},
                  "faims": {"cv_values": [-40, -60]},
                  "files": {"target_logs": ["old.log"], "inclusion_list": "old.tsv"},
                  "precursor_selection": {"targeting": "none", "max_precursors": 3},
                  "ms_settings": {"ms2": {"activation": "HCD", "resolution": 120000}}})
    return record, analysis, template


def ids(ctx, sample, policy=None, cv="cv_m40"):
    selected, _ = m.select_for_sample(ctx, sample, cv, policy or {})
    return {t["consensus_feature_id"] for t in selected}


def test_default_conditional_gate_and_da_both_conditions(tmp_path):
    record, analysis, _ = fixture(tmp_path)
    ctx = m.read_context(record, analysis)
    assert ids(ctx, "AA") == {"conditional", "differential", "quality"}
    assert ids(ctx, "GA") == {"differential", "quality"}
    assert ids(ctx, "GB", {"reasons": ["quality"]}) == {"quality"}
    assert ids(ctx, "GA", {"conditional": "all_measured"}) == {"conditional", "differential", "quality"}
    assert ids(ctx, "AB", {"differential": "higher_condition", "quality": "detected_sample"}) == {"conditional"}
    assert ids(ctx, "GA", {"differential": "higher_condition"}) == {"differential", "quality"}


def test_only_measured_sample_cv_and_original_apex_windows(tmp_path):
    record, analysis, _ = fixture(tmp_path)
    ctx = m.read_context(record, analysis)
    proposed = m.proposed_runs(ctx, {})
    assert len(proposed) == 5
    assert {r["sample_id"] for r in proposed if r["cv"] == -60} == {"AA"}
    with pytest.raises(ValueError, match="not measured"):
        ids(ctx, "GA", cv="cv_m60")
    selected, _ = m.select_for_sample(ctx, "AA", "cv_m40", {"rt": "sample_apex"})
    assert all(r["rt_start"] == "11.50000" and r["rt_end"] == "12.50000" for r in selected)
    selected, _ = m.select_for_sample(ctx, "GB", "cv_m40", {"rt": "sample_apex"})
    assert next(r for r in selected if r["consensus_feature_id"] == "quality")["rt_start"] == "9.5"


def test_bundle_exact_five_column_list_and_method_isolation(tmp_path):
    record, analysis, template = fixture(tmp_path)
    ctx = m.read_context(record, analysis)
    runs = m.proposed_runs(ctx, {})
    out, plan = m.make_bundle(ctx, {}, runs, template, excluded={("AA", "cv_m40"): ["quality"]})
    assert len(plan["runs"]) == 5
    run = next(r for r in plan["runs"] if r["sample_id"] == "AA" and r["cv"] == -40)
    assert run["targets"] == 2
    inclusion = out / run["inclusion"]
    assert inclusion.read_text().splitlines()[0] == "mass\tcharge\trt_start\trt_end\tpriority"
    method = m.read_json(out / run["method"])
    assert method["faims"]["cv_values"] == [-40]
    assert method["precursor_selection"]["targeting"] == "inclusion"
    assert method["precursor_selection"]["strict_inclusion"] is True
    assert method["files"]["target_logs"] == []
    assert method["files"]["inclusion_list"] == str(inclusion.resolve())
    assert method["ms_settings"]["ms2"]["activation"] == "HCD"
    assert m.read_json(template)["faims"]["cv_values"] == [-40, -60]
    assert m.validate_bundle(out)["bundle_id"] == out.name
    inclusion.write_text("changed")
    with pytest.raises(ValueError, match="changed"):
        m.validate_bundle(out)


def test_empty_manual_exclusion_duplicate_and_incompatible_template(tmp_path):
    record, analysis, template = fixture(tmp_path)
    ctx = m.read_context(record, analysis)
    queue = m.proposed_runs(ctx, {})
    one = [queue[0]]
    with pytest.raises(ValueError, match="No targets"):
        m.make_bundle(ctx, {}, one, template, excluded={("AA", "cv_m40"): list(ids(ctx, "AA"))})
    with pytest.raises(ValueError):
        m.make_bundle(ctx, {}, one+one, template)
    value = m.read_json(template)
    value["global"]["duration"] = 1
    js(template, value)
    with pytest.raises(ValueError, match="duration"):
        m.make_bundle(ctx, {}, one, template)


def write_sequence(raw, names):
    text = ",".join(json.dumps({"OriginalRawFileNameWithoutExtension": n, "DisplayRowNumber": i+1},
                               separators=(",", ":")) for i, n in enumerate(names))
    path = raw / "targeted.sld"
    path.write_bytes(text.encode("utf-16-le"))
    return path


def test_preflight_fresh_names_exact_sequence_and_recheck(tmp_path):
    record, analysis, template = fixture(tmp_path)
    ctx = m.read_context(record, analysis)
    out, plan = m.make_bundle(ctx, {}, m.proposed_runs(ctx, {}), template)
    raw = tmp_path / "raw"
    raw.mkdir()
    exe = tmp_path / "Flash.exe"
    exe.touch()
    params = {"raw-files": str(raw), "executable": str(exe)}
    names = [r["name"] for r in plan["runs"]]
    with patch("src.flashida_method.check", return_value=[]):
        write_sequence(raw, names[:-1])
        with pytest.raises(ValueError, match="exactly"):
            m.preflight(out, params, require_windows=False)
        sld = write_sequence(raw, names)
        request = m.preflight(out, params, require_windows=False)
        run = plan["runs"][0]
        m.verify_run(request, run["name"], out / run["method"])
        sld.write_bytes(sld.read_bytes() + b"\x00\x00")
        with pytest.raises(ValueError, match="sequence changed"):
            m.verify_run(request, run["name"], out / run["method"])
        write_sequence(raw, names)
        (raw / (names[0].lower()+".raw")).touch()
        with pytest.raises(ValueError, match="fresh"):
            m.preflight(out, params, require_windows=False)


def test_worker_uses_separate_controller_and_returns_only_native_evidence(tmp_path):
    record, analysis, template = fixture(tmp_path)
    ctx = m.read_context(record, analysis)
    out, plan = m.make_bundle(ctx, {}, [m.proposed_runs(ctx, {})[0]], template)
    raw = tmp_path / "raw"
    raw.mkdir()
    worker = SimpleNamespace(workflow_dir=tmp_path / "targeted")
    def acquire(params, runs, progress, managed, *, targeted):
        assert managed and targeted["folder"] == str(out)
        assert runs[0]["method"]["precursor_selection"]["strict_inclusion"]
        path = raw / (runs[0]["name"] + ".raw")
        path.write_text("fake raw")
        progress.update_run(path, "running")
        progress.update_run(path, "complete", raw_path=str(path), native_log_directory="")
        return True
    worker._acquire = acquire
    request = {"folder": str(out), "raw-files": str(raw)}
    with patch.object(m, "verify_launch", return_value=plan), patch.object(m, "wait_raw_stable", return_value={"size": 8, "mtime_ns": 1}):
        assert m.execute_targeted(worker, request)
    result = m.read_json(out / "acquisition-result.json")
    assert result["state"] == "complete"
    assert result["runs"][0]["evaluation"]["state"] == "unavailable"
    state = m.read_json(worker.workflow_dir / "experiment-state.json")
    assert state["parent_experiment_id"] == record["experiment_id"]
    assert state["phase"] == "targeted_ms2"
    assert m.read_json(tmp_path / "ms1" / "experiment-state.json")["state"] == "ms1_complete"


def test_shared_lock_disallows_other_work_while_targeted_running(tmp_path):
    def wf(name, running=False):
        return SimpleNamespace(workflow_dir=tmp_path / name, get_workflow_status=lambda: {"running": running})
    session = AcquisitionSession(wf("instrument"), wf("sim"), wf("analysis"), wf("ms2", True))
    with pytest.raises(ValueError, match="already running"):
        session._ensure_idle()


def test_cancelled_report_retains_injection_states_without_claiming_raw_closure(tmp_path):
    record, analysis, template = fixture(tmp_path)
    ctx = m.read_context(record, analysis)
    out, plan = m.make_bundle(ctx, {}, m.proposed_runs(ctx, {})[:3], template)
    js(out / "acquisition-result.json", {"state": "running", "runs": []})
    runs = {r["name"].casefold(): {"state": state} for r, state in
            zip(plan["runs"], ("complete", "running", "waiting"))}
    report = m.acquisition_report(out, {"bundle_id": out.name, "runs": runs}, stopped=True)
    assert report["state"] == "cancelled"
    assert [r["state"] for r in report["runs"]] == ["raw_unverified", "cancelled", "waiting"]


def test_priority_uses_enabled_reason_and_negative_fc_selects_condition_b(tmp_path):
    record, analysis, _ = fixture(tmp_path)
    ctx = m.read_context(record, analysis)
    ctx["manifest"]["settings"].update({"priority-quality": 2, "priority-conditional": 5,
                                       "priority-diff-abundance": 3})
    selected, _ = m.select_for_sample(ctx, "AA", "cv_m40", {"reasons": ["quality"]})
    assert next(r for r in selected if r["consensus_feature_id"] == "conditional")["priority"] == "2"
    diff = next(r for r in ctx["targets"] if r["consensus_feature_id"] == "differential")
    stats = json.loads(diff["statistics"])
    stats[0]["log2_fold_change"] = -2
    diff["statistics"] = json.dumps(stats)
    assert "differential" in ids(ctx, "AA", {"differential": "higher_condition"})
    assert "differential" not in ids(ctx, "GA", {"differential": "higher_condition"})


def test_native_log_evaluation_keeps_returned_ms2_and_identification_separate(tmp_path):
    record, analysis, template = fixture(tmp_path)
    ctx = m.read_context(record, analysis)
    out, plan = m.make_bundle(ctx, {}, m.proposed_runs(ctx, {})[:1], template)
    run = plan["runs"][0]
    native = tmp_path / "native"
    base = {"tracking_id": "S1", "ms_level": "1", "scan_type": "survey", "parent_tracking_id": "",
            "precursor_id": "", "mono_mass": "", "precursor_mz": "", "charge": "", "faims_cv": "-40",
            "faims_enabled": "1"}
    ms2 = dict(base, tracking_id="R1", ms_level="2", scan_type="recording", parent_tracking_id="S1",
               precursor_id="p", mono_mass="12000", precursor_mz="1001", charge="12")
    tsv(native / "scan_commands.tsv", [base, ms2])
    tsv(native / "scan_results.tsv", [{"tracking_id": "S1", "rt": "10", "ms_level": "1"},
                                     {"tracking_id": "R1", "rt": "10", "ms_level": "2"}])
    result = m.evaluate_run(out, run, {"native_log_directory": str(native)})
    assert result["state"] == "complete"
    assert result["summary"]["matched_acquired_targets"] == 1
    assert result["summary"]["matched_logged_identified_targets"] is None


def test_generated_method_passes_actual_bundled_schema(tmp_path):
    from src.flashida_method import check
    record, analysis, template = fixture(tmp_path)
    ctx = m.read_context(record, analysis)
    out, plan = m.make_bundle(ctx, {}, m.proposed_runs(ctx, {})[:1], template)
    assert check(m.read_json(out / plan["runs"][0]["method"])) == []
