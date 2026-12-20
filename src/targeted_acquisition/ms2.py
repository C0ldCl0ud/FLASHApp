"""M4 acquisition-policy adapter over immutable M1 scientific results.

No new statistical inference, alignment or mass matching is performed here.
Native five-column inclusion lists cannot express CV: one injection per CV.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from copy import deepcopy
import csv
import hashlib
import json
import math
from pathlib import Path
import re
from uuid import uuid4

from src.targeted_acquisition.controller import ready_for_analysis
from src.targeted_acquisition.simulation import write_json
from src.targeted_acquisition.comparison import rows, load_targets
from src.flashida_method import name_problem

REASONS = ("quality", "diff_abundance", "conditional")
NATIVE_FIELDS = ("mass", "charge", "rt_start", "rt_end", "priority")
DEFAULT_POLICY = {"reasons": list(REASONS), "conditional": "detected_condition",
                  "differential": "both_conditions", "quality": "all_measured",
                  "rt": "master", "strict": True}
REQUEST_FILE = "targeted-request.json"
BUNDLE_FILE = "targeted-plan.json"


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest() if hasattr(hashlib, "file_digest") else hashlib.sha256(stream.read()).hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def write_tsv(path, fields, data):
    with Path(path).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(data)


def policy_values(policy):
    p = dict(DEFAULT_POLICY, **policy)
    if not p["reasons"] or not set(p["reasons"]) <= set(REASONS) or len(set(p["reasons"])) != len(p["reasons"]):
        raise ValueError("Choose at least one valid selection reason")
    for key, allowed in {"conditional": {"detected_condition", "detected_sample", "all_measured"},
                         "differential": {"both_conditions", "higher_condition", "all_measured"},
                         "quality": {"all_measured", "detected_sample"},
                         "rt": {"master", "sample_apex"}}.items():
        if p[key] not in allowed:
            raise ValueError(f"Unknown {key} policy")
    if type(p["strict"]) is not bool:
        raise ValueError("Strict inclusion must be boolean")
    return p


def read_context(record, analysis):
    if not ready_for_analysis(record):
        raise ValueError("A completed full managed MS1 experiment is required")
    analysis = Path(analysis).resolve()
    manifest = read_json(analysis / "analysis-manifest.json")
    launch = read_json(analysis / "launch.json")
    if manifest.get("state") != "complete" or launch.get("state") != "complete" or manifest["experiment_id"] != record["experiment_id"]:
        raise ValueError("Select a successfully completed analysis of this experiment")
    sample_conditions = {}
    for run in record["plan"]["runs"]:
        sample = run["sample_id"]
        condition = run["condition"]
        if sample_conditions.setdefault(sample, condition) != condition:
            raise ValueError("Conflicting sample condition")
    contrasts = {r["contrast_id"]: (r["condition_a"], r["condition_b"]) for r in record["plan"]["contrasts"]}
    master = analysis / "inclusion_list" / "inclusion_list_details.tsv"
    files = [master, analysis / "analysis-manifest.json", analysis / "launch.json"]
    targets = list(rows(master, {*NATIVE_FIELDS, "cv", "cv_group", "reason",
                                "consensus_feature_id", "conditional_contrasts", "statistics"}))
    load_targets(master)  # validate all native target identities and numeric fields
    groups = {}
    for folder in sorted((analysis / "alignment").iterdir()):
        order_file = folder / "run_order.tsv"
        if not folder.is_dir() or not order_file.is_file():
            continue
        files.append(order_file)
        order = list(rows(order_file, {"run_id", "sample_id", "condition", "cv_group", "cv_volts"}))
        if not order:
            continue
        voltages = {r["cv_volts"] for r in order}
        if len(voltages) != 1 or any(r["cv_group"] != folder.name for r in order):
            raise ValueError("Inconsistent alignment CV group")
        if folder.name == "no_cv":
            continue
        cv = float(next(iter(voltages)))
        if not math.isfinite(cv):
            raise ValueError("Invalid CV")
        samples = {r["sample_id"]: r for r in order}
        if len(samples) != len(order) or any(sample_conditions.get(s) != r["condition"] for s, r in samples.items()):
            raise ValueError("Alignment sample mapping disagrees with experiment")
        by_feature = defaultdict(dict)
        rt_by_run = {}
        member_file = folder / "feature_membership.tsv"
        if member_file.is_file():
            files.append(member_file)
            for m in rows(member_file, {"consensus_feature_id", "sample_id", "run_id", "source_feature_index", "detected"}):
                sample, fid = m["sample_id"], m["consensus_feature_id"]
                if sample not in samples or samples[sample]["run_id"] != m["run_id"] or sample in by_feature[fid]:
                    raise ValueError("Invalid feature membership")
                if m["detected"] not in ("true", "false") or bool(m["source_feature_index"]) != (m["detected"] == "true"):
                    raise ValueError("Invalid feature detection evidence")
                by_feature[fid][sample] = m["source_feature_index"] or None
            for r in order:
                path = folder / "aligned_features" / (r["run_id"] + ".tsv")
                files.append(path)
                rt_by_run[r["sample_id"]] = {m["FeatureIndex"]: float(m["OriginalApexRetentionTime"])
                     for m in rows(path, {"FeatureIndex", "OriginalApexRetentionTime"})}
        elif len(order) == 1:
            # M1 singleton targets are original FLASHDeconv features.
            for target in targets:
                if target["cv_group"] == folder.name:
                    fid = target["consensus_feature_id"]
                    by_feature[fid][order[0]["sample_id"]] = fid
                    rt_by_run.setdefault(order[0]["sample_id"], {})[fid] = float(target["original_apex_rt_min"])
        else:
            raise ValueError(f"Missing partial-consensus membership for {folder.name}")
        groups[folder.name] = {"cv": cv, "samples": samples, "membership": by_feature, "rt": rt_by_run}
    for t in targets:
        group = groups.get(t["cv_group"])
        if t["cv_group"] == "no_cv" and not t["cv"]:
            continue
        if not group or float(t["cv"]) != group["cv"] or set(group["membership"].get(t["consensus_feature_id"], {})) != set(group["samples"]):
            raise ValueError("Master target lacks complete CV-specific membership")
        if not set(t["reason"].split(";")) <= set(REASONS):
            raise ValueError("Unknown master selection reason")
        priority = float(t["priority"])
        if not math.isfinite(priority) or priority < 0 or not priority.is_integer():
            raise ValueError("Invalid target priority")
    return {"record": record, "analysis": analysis, "manifest": manifest, "samples": sample_conditions,
            "contrasts": contrasts, "groups": groups, "targets": targets,
            "inputs": {str(path): digest(path) for path in files}}


def select_for_sample(ctx, sample, group_id, policy):
    p = policy_values(policy)
    group = ctx["groups"][group_id]
    if sample not in group["samples"]:
        raise ValueError("Sample was not measured at this CV")
    condition = ctx["samples"][sample]
    selected, decisions = [], []
    for target in ctx["targets"]:
        if target["cv_group"] != group_id:
            continue
        reasons = set(target["reason"].split(";"))
        enabled = reasons & set(p["reasons"])
        members = group["membership"][target["consensus_feature_id"]]
        detected = members[sample] is not None
        allowed = bool(enabled)
        why = []
        # Conditional restriction is a hard gate, including multiply-tagged
        # quality targets. Across contrasts, accept any detected condition.
        if "conditional" in reasons and p["conditional"] != "all_measured":
            present_conditions = set()
            names = [name for name in target["conditional_contrasts"].split(";") if name]
            if not names:
                raise ValueError("Conditional target has no contrast")
            for name in names:
                a, b = ctx["contrasts"][name]
                sa = [s for s, c in ctx["samples"].items() if c == a]
                sb = [s for s, c in ctx["samples"].items() if c == b]
                if not sa or not sb or not set(sa + sb) <= set(members):
                    raise ValueError("Conditional contrast lacks measured replicates")
                pa, pb = [members[s] is not None for s in sa], [members[s] is not None for s in sb]
                if all(pa) and not any(pb):
                    present_conditions.add(a)
                elif all(pb) and not any(pa):
                    present_conditions.add(b)
                else:
                    raise ValueError("Conditional evidence disagrees with membership")
            if condition not in present_conditions or (p["conditional"] == "detected_sample" and not detected):
                allowed = False
                why.append("conditional_scope")
        # A DA target can be requested in both contrasted conditions, or
        # only in the higher-abundance side; positive log2FC means A > B.
        if "diff_abundance" in reasons and p["differential"] != "all_measured":
            stats = json.loads(target["statistics"])
            eligible = set()
            if not stats:
                raise ValueError("DA target lacks significant contrast statistics")
            for hit in stats:
                a, b = ctx["contrasts"][hit["contrast"]]
                if (a, b) != (hit["condition_a"], hit["condition_b"]):
                    raise ValueError("DA contrast disagrees with experiment")
                fc = float(hit["log2_fold_change"])
                if not math.isfinite(fc):
                    raise ValueError("Nonfinite significant log2FC")
                if p["differential"] == "both_conditions":
                    eligible.update((a, b))
                elif fc > 0:
                    eligible.add(a)
                elif fc < 0:
                    eligible.add(b)
            if condition not in eligible:
                allowed = False
                why.append("differential_scope")
        if enabled == {"quality"} and p["quality"] == "detected_sample" and not detected:
            allowed = False
            why.append("quality_not_detected")
        if not enabled:
            why.append("reason_disabled")
        row = dict(target)
        # Preserve the M1 priority convention, but exclude disabled reasons
        # from the maximum. Older manifests lacking the setting retain the master priority.
        keys = {"quality": "priority-quality", "diff_abundance": "priority-diff-abundance",
                "conditional": "priority-conditional"}
        if allowed and enabled and all(keys[r] in ctx["manifest"]["settings"] for r in enabled):
            row["priority"] = str(max(ctx["manifest"]["settings"][keys[r]] for r in enabled))
        if allowed and p["rt"] == "sample_apex" and detected:
            apex = group["rt"][sample][members[sample]]
            if not math.isfinite(apex) or apex < 0:
                raise ValueError("Invalid original sample RT")
            margin = float(ctx["manifest"]["settings"]["rt-margin-seconds"]) / 60
            row.update(rt_start=f"{max(0, apex-margin):.5f}", rt_end=f"{apex+margin:.5f}")
        row.update(sample_id=sample, sample_condition=condition, sample_detected=str(detected).lower(),
                   included=str(allowed).lower(), decision=";".join(why) or "selected",
                   enabled_reasons=";".join(r for r in REASONS if r in enabled))
        decisions.append(row)
        if allowed:
            selected.append(row)
    return selected, decisions


def safe_name(sample, group):
    return re.sub(r"[^A-Za-z0-9_-]", "_", sample + "_MS2_" + group)


def proposed_runs(ctx, policy):
    result = []
    for group_id, group in ctx["groups"].items():
        for sample in sorted(group["samples"]):
            selected, _ = select_for_sample(ctx, sample, group_id, policy)
            result.append({"include": bool(selected), "sample_id": sample, "cv_group": group_id,
                           "cv": group["cv"], "name": safe_name(sample, group_id), "targets": len(selected)})
    return result


def make_method(template, cv, inclusion, log_dir, strict):
    method = deepcopy(template)
    if not isinstance(method, dict) or not isinstance(method.get("ms_settings", {}).get("ms2"), dict):
        raise ValueError("Choose an instrument-validated FLASHIda method with MS2 settings")
    max_precursors = method.get("precursor_selection", {}).get("max_precursors", 10)
    if type(max_precursors) is not int or max_precursors <= 0:
        raise ValueError("MS2 method must allow at least one selected precursor")
    method.setdefault("faims", {}).update(cv_values=[cv], max_cv_skip=0)
    method.setdefault("precursor_selection", {}).update(targeting="inclusion", strict_inclusion=strict)
    method.setdefault("files", {}).update(inclusion_list=str(Path(inclusion).resolve()), target_logs=[])
    method.setdefault("runtime", {})["log_dir"] = str(Path(log_dir).resolve())
    return method


def make_bundle(ctx, policy, runs, template_path, *, excluded=None):
    """Create immutable review artifact. Does not launch hardware."""
    p = policy_values(policy)
    template_path = Path(template_path).expanduser().resolve(strict=True)
    template = read_json(template_path)
    template_hash = digest(template_path)
    checked = []
    names = []
    pairs = set()
    for entry in runs:
        if not entry.get("include"):
            continue
        sample, group = entry["sample_id"], entry["cv_group"]
        name = str(entry["name"]).strip()
        problem = name_problem(name, names)
        if problem or name in (".", "..") or not re.fullmatch(r"[A-Za-z0-9_-]+", name):
            raise ValueError(f"Invalid fresh RAW name {name!r}: {problem}")
        if (sample, group) in pairs:
            raise ValueError("Duplicate sample/CV injection")
        pairs.add((sample, group))
        names.append(name)
        targets, decisions = select_for_sample(ctx, sample, group, p)
        banned = set((excluded or {}).get((sample, group), ()))
        if not banned <= {r["consensus_feature_id"] for r in targets}:
            raise ValueError("Manual exclusions contain unknown targets")
        targets = [r for r in targets if r["consensus_feature_id"] not in banned]
        for row in decisions:
            if row["consensus_feature_id"] in banned:
                row.update(included="false", decision="manual_exclusion")
        if not targets:
            raise ValueError(f"No targets remain for {name}; omit this injection")
        checked.append((name, sample, group, targets, decisions))
    if not checked:
        raise ValueError("Select at least one nonempty MS2 injection")
    if any(digest(path) != value for path, value in ctx["inputs"].items()):
        raise ValueError("MS1 analysis changed during preparation")
    out = ctx["analysis"] / "targeted_ms2" / uuid4().hex
    out.mkdir(parents=True)
    files = {}
    manifest = {"schema_version": 1, "state": "prepared", "bundle_id": out.name,
                "experiment_id": ctx["record"]["experiment_id"], "source": ctx["record"]["source"],
                "analysis": str(ctx["analysis"]), "policy": p, "inputs": ctx["inputs"],
                "template": {"path": str(template_path), "sha256": template_hash}, "runs": []}
    try:
        for name, sample, group, selected, decisions in checked:
            folder = out / name
            folder.mkdir()
            inclusion, detail, audit = [folder / x for x in ("inclusion.tsv", "selected_targets.tsv", "selection_audit.tsv")]
            fields = list(decisions[0])
            write_tsv(inclusion, NATIVE_FIELDS, selected)
            write_tsv(detail, fields, selected)
            write_tsv(audit, fields, decisions)
            method = make_method(template, ctx["groups"][group]["cv"], inclusion, folder / "native_logs", p["strict"])
            write_json(folder / "method.json", method)
            for path in (inclusion, detail, audit, folder / "method.json"):
                files[str(path.relative_to(out))] = digest(path)
            manifest["runs"].append({"name": name, "sample_id": sample, "condition": ctx["samples"][sample],
                "cv_group": group, "cv": ctx["groups"][group]["cv"], "targets": len(selected),
                "method": str((folder / "method.json").relative_to(out)), "inclusion": str(inclusion.relative_to(out)),
                "reason_counts": dict(Counter(r for t in selected for r in t["enabled_reasons"].split(";") if r))})
        manifest["files"] = files
        write_json(out / BUNDLE_FILE, manifest)
    except BaseException:
        # Incomplete folders never get a prepared manifest.
        raise
    try:
        validate_bundle(out)
    except BaseException:
        (out / BUNDLE_FILE).unlink(missing_ok=True)
        raise
    return out, manifest


def validate_bundle(folder):
    folder = Path(folder).resolve()
    manifest = read_json(folder / BUNDLE_FILE)
    if manifest.get("schema_version") != 1 or manifest.get("state") != "prepared" or manifest.get("bundle_id") != folder.name:
        raise ValueError("Invalid prepared MS2 bundle")
    for rel, expected in manifest["files"].items():
        path = (folder / rel).resolve()
        if folder not in path.parents or digest(path) != expected:
            raise ValueError(f"Prepared artifact changed: {rel}")
    for path, expected in manifest["inputs"].items():
        if digest(path) != expected:
            raise ValueError("Source analysis changed; regenerate MS2 bundle")
    if not manifest["runs"]:
        raise ValueError("Empty MS2 queue")
    seen = []
    for run in manifest["runs"]:
        name = run["name"]
        if name_problem(name, seen) or not re.fullmatch(r"[A-Za-z0-9_-]+", name):
            raise ValueError("Invalid MS2 run name")
        seen.append(name)
        if run["method"] not in manifest["files"] or run["inclusion"] not in manifest["files"]:
            raise ValueError("Untracked MS2 artifact")
        method = read_json(folder / run["method"])
        if (method["faims"]["cv_values"] != [run["cv"]] or method["precursor_selection"]["targeting"] != "inclusion"
                or method["precursor_selection"]["strict_inclusion"] != manifest["policy"]["strict"]
                or method["files"]["target_logs"] or Path(method["files"]["inclusion_list"]).resolve() != (folder / run["inclusion"]).resolve()):
            raise ValueError("Method/target/CV mismatch")
        native = list(rows(folder / run["inclusion"], set(NATIVE_FIELDS)))
        if not native or len(native) != run["targets"]:
            raise ValueError("Empty or changed target list")
        duration = float(method.get("global", {}).get("duration", 90))
        if not math.isfinite(duration) or duration <= 0 or any(float(row["rt_end"]) > duration for row in native):
            raise ValueError(f"{name}: target RT window extends beyond the authored method duration (minutes)")
        deconv = method.get("deconvolution", {})
        if any(float(row["mass"]) < float(deconv.get("min_mass", 0)) or
               float(row["mass"]) > float(deconv.get("max_mass", math.inf)) for row in native):
            raise ValueError(f"{name}: selected neutral masses exceed the method deconvolution mass bounds")
    return manifest


def preflight(folder, params, *, sequence=None, require_windows=True):
    """Validate a reviewed queue before arming the existing Xcalibur watcher."""
    import os
    from src import flashida, flashida_method
    if require_windows and os.name != "nt":
        raise ValueError("Real MS2 acquisition requires FLASHApp on the Windows instrument PC")
    folder = Path(folder).resolve()
    manifest = validate_bundle(folder)
    if (folder / "acquisition-result.json").exists():
        raise ValueError("This bundle has already been launched; prepare a new bundle with fresh names")
    exe = Path(str(params.get("executable") or ""))
    raw = Path(str(params.get("raw-files") or ""))
    if not exe.is_absolute() or exe.name.casefold() != "flash.exe" or not exe.is_file():
        raise ValueError("Select the instrument Flash.exe, not the standalone simulator")
    if not raw.is_absolute() or not raw.is_dir():
        raise ValueError("Set the existing absolute instrument RAW output folder")
    names = {r["name"].casefold() for r in manifest["runs"]}
    if names & {n.casefold() for n in flashida.raw_names(raw)}:
        raise ValueError("Targeted acquisitions require fresh RAW filenames; generate a new queue for retries")
    sld = flashida.newest_sequence(raw)
    if sld is None or (sequence is not None and sld.resolve() != Path(sequence).resolve()):
        raise ValueError("Save the dedicated MS2 Xcalibur sequence in the RAW output folder first")
    sequence_rows = flashida.sequence_rows(sld)
    actual = [r["name"].casefold() for r in sequence_rows]
    if len(actual) != len(names) or set(actual) != names:
        raise ValueError("Newest Xcalibur sequence must contain exactly the reviewed MS2 RAW names, once each")
    for run in manifest["runs"]:
        method = read_json(folder / run["method"])
        issues = flashida_method.check(method)
        if issues:
            raise ValueError(f"{run['name']}: generated method fails FLASHApp validation: {'; '.join(map(str, issues))}")
    return {"folder": str(folder), "bundle_sha256": digest(folder / BUNDLE_FILE),
            "executable": str(exe.resolve()), "raw-files": str(raw.resolve()),
            "sequence": str(sld.resolve()), "sequence_sha256": digest(sld)}


def verify_launch(request):
    folder = Path(request["folder"])
    if digest(folder / BUNDLE_FILE) != request["bundle_sha256"]:
        raise ValueError("Reviewed MS2 manifest changed")
    current = preflight(folder, request, sequence=request["sequence"])
    if current["sequence_sha256"] != request["sequence_sha256"]:
        raise ValueError("Xcalibur sequence changed after review")
    return validate_bundle(folder)


def verify_run(request, name, method_path):
    """Check selected run immediately before invoking Flash.exe (RAW now exists)."""
    folder = Path(request["folder"])
    if digest(folder / BUNDLE_FILE) != request["bundle_sha256"]:
        raise ValueError("MS2 manifest changed after approval")
    from src import flashida
    latest = flashida.newest_sequence(request["raw-files"])
    if latest is None or latest.resolve() != Path(request["sequence"]).resolve() or digest(latest) != request["sequence_sha256"]:
        raise ValueError("Xcalibur sequence changed after arming")
    manifest = read_json(folder / BUNDLE_FILE)
    run = next(r for r in manifest["runs"] if r["name"] == name)
    for rel in (run["method"], run["inclusion"]):
        if digest(folder / rel) != manifest["files"][rel]:
            raise ValueError("Reviewed method or inclusion list changed")
    if read_json(method_path) != read_json(folder / run["method"]):
        raise ValueError("Worker method does not match the reviewed method")


def wait_raw_stable(path, *, timeout=120, interval=2, consecutive=3):
    """File-size/mtime stability is a safeguard, NOT proof of vendor closure."""
    import time
    path = Path(path)
    deadline = time.monotonic() + timeout
    previous, quiet = None, 0
    while time.monotonic() < deadline:
        st = path.stat()
        current = (st.st_size, st.st_mtime_ns)
        quiet = quiet + 1 if st.st_size > 0 and current == previous else 0
        if quiet >= consecutive:
            return {"size": st.st_size, "mtime_ns": st.st_mtime_ns}
        previous = current
        time.sleep(interval)
    raise RuntimeError(f"RAW file did not become stable: {path}")


def evaluate_run(bundle, run, recorded):
    """Native scan-level evidence only, not a new FDR-controlled identification."""
    from src.targeted_acquisition.comparison import compare
    folder = Path(bundle) / run["name"]
    native = recorded.get("native_log_directory")
    if not native:
        return {"state": "unavailable", "reason": "No uniquely associated native log folder"}
    out = folder / "evaluation"
    try:
        summary, _ = compare(folder / "selected_targets.tsv", Path(native), out,
                             source="instrument", measured_cvs={run["cv"]})
        return {"state": "complete", "summary": summary}
    except (OSError, ValueError, KeyError, TypeError) as exc:
        return {"state": "unavailable", "reason": str(exc)}


def acquisition_report(folder, record=None, *, stopped=False):
    """Read partial progress after cancellation/interruption without inventing success."""
    from src.targeted_acquisition.controller import acquisition_id
    folder = Path(folder)
    report = read_json(folder / "acquisition-result.json")
    if report["state"] != "running" or record is None or record.get("bundle_id") != folder.name:
        return report
    manifest = read_json(folder / BUNDLE_FILE)
    existing = {r["name"]: r for r in report["runs"]}
    for run in manifest["runs"]:
        if run["name"] in existing:
            continue
        state = record["runs"].get(acquisition_id(run["name"] + ".raw"), {"state": "waiting"})
        entry = {"name": run["name"], "sample_id": run["sample_id"], "cv": run["cv"],
                 "planned_targets": run["targets"], **state}
        if entry["state"] == "complete":
            entry["state"] = "raw_unverified"
        elif entry["state"] == "running":
            entry["state"] = "cancelled" if stopped else "interrupted"
        existing[run["name"]] = entry
    report["runs"] = [existing[r["name"]] for r in manifest["runs"]]
    report["state"] = "cancelled" if stopped else "interrupted"
    return report


def execute_targeted(workflow, request):
    """Reuse the managed instrument watcher without re-running MS1 analysis."""
    from src.targeted_acquisition.controller import ExperimentController, acquisition_id
    folder = Path(request["folder"])
    manifest = verify_launch(request)
    plan = {"runs": [{"file_path": str(Path(request["raw-files"]) / (r["name"] + ".raw")),
                     "sample_id": r["sample_id"], "condition": r["condition"], "faims_cv": str(r["cv"])}
                    for r in manifest["runs"]], "contrasts": []}
    controller = ExperimentController(workflow.workflow_dir, "instrument", plan, managed=False)
    controller.record.update(phase="targeted_ms2", parent_experiment_id=manifest["experiment_id"],
                             bundle_id=manifest["bundle_id"], bundle=str(folder))
    controller._save()
    run_rows = [{"name": r["name"], "method": read_json(folder / r["method"])} for r in manifest["runs"]]
    result_file = folder / "acquisition-result.json"
    if result_file.exists():
        raise ValueError("This bundle has already been launched; prepare a new bundle with fresh names")
    report = {"state": "running", "experiment_id": manifest["experiment_id"], "bundle_id": manifest["bundle_id"],
              "runs": [], "request": request}
    write_json(result_file, report)
    try:
        ok = controller.execute(lambda progress: workflow._acquire(request, run_rows, progress, True,
                                                                     targeted=request))
        for run in manifest["runs"]:
            state = controller.record["runs"][acquisition_id(run["name"] + ".raw")]
            entry = {"name": run["name"], "sample_id": run["sample_id"], "cv": run["cv"],
                     "planned_targets": run["targets"], **state}
            if state["state"] == "complete":
                try:
                    entry["raw_fingerprint"] = wait_raw_stable(state["raw_path"])
                except (OSError, RuntimeError) as exc:
                    entry["state"] = "raw_unverified"
                    entry["error"] = str(exc)
                    ok = False
                else:
                    entry["evaluation"] = evaluate_run(folder, run, state)
            report["runs"].append(entry)
            write_json(result_file, report)
        report["state"] = "complete" if ok else "failed"
        write_json(result_file, report)
        return ok
    except BaseException as exc:
        report = acquisition_report(folder, controller.record)
        report.update(state="failed", error=str(exc) or type(exc).__name__)
        write_json(result_file, report)
        raise
