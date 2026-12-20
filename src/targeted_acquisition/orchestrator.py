"""Shared experiment handoff between acquisition and scientific template stages."""
import json
import os
from pathlib import Path
from uuid import uuid4

from . import simulation, ms2
from .experiment import validated_plan
from .controller import ExperimentController, ready_for_analysis, STATE_FILE
from .comparison_experiment import compare_experiment


def plan_from_workflow(workflow):
    p = workflow.params
    mode = p.get("acquisition-mode", "simulation")
    runs, queue, contrasts = [], [], []
    if mode == "simulation":
        selected = p.get("mzML-files") or []
        if isinstance(selected, str):
            selected = [selected]
        paths = [str(Path(x).resolve()) for x in workflow.file_manager.get_files(selected)]
        from .sample_design import simulation_runs
        runs = simulation_runs(p.get("simulation-samples", []), paths)
    elif mode == "instrument":
        if os.name != "nt":
            raise ValueError("Instrument acquisition requires FLASHApp on the Windows instrument PC")
        raw = Path(p.get("raw-files", ""))
        if not raw.is_absolute() or not raw.is_dir():
            raise ValueError("Choose an existing absolute instrument RAW folder")
        method = json.loads(Path(p["instrument-ms1-method"]).read_text(encoding="utf-8-sig"))
        if method.get("precursor_selection", {}).get("targeting", "none") != "none":
            raise ValueError("Initial MS1 method must be untargeted")
        from .sample_design import instrument_runs
        runs, names = instrument_runs(p.get("instrument-samples", []), raw)
        queue = [dict(name=name, method=method) for name in names]
    else:
        raise ValueError("Choose instrument or simulation")
    for line in p.get("tdp-contrasts", "").splitlines():
        if line.strip():
            a,b = [x.strip() for x in line.split(",")]
            contrasts.append(dict(contrast_id=f"contrast_{len(contrasts)+1}",condition_a=a,condition_b=b))
    return mode, validated_plan(dict(runs=runs,contrasts=contrasts),check_files=mode=="simulation"), queue


def execute_experiment(workflow):
    import sys
    backend = str(Path(__file__).resolve().parents[1] / "targeted_backend")
    if backend not in sys.path:
        sys.path.insert(0, backend)
    from tdp_ms1_workflow import effective_settings
    mode, plan, queue = plan_from_workflow(workflow)
    p = dict(workflow.params)
    settings = effective_settings(p)
    from .runtime import check_runtime, bundled_simulator
    if mode == "simulation" and not p.get("simulator-executable"):
        p["simulator-executable"] = bundled_simulator()
    findings = check_runtime(settings, simulation=mode=="simulation", simulator=p.get("simulator-executable",""))
    if any(not item["ok"] for item in findings):
        raise ValueError("Runtime preflight failed: " + "; ".join(item["component"]+": "+item["detail"] for item in findings if not item["ok"]))
    cache = Path(workflow.workflow_dir).resolve()/"tdp-cache"
    p.update(settings)
    p["_targeted_cache"] = str(cache)
    p["_targeted_pid_dir"] = str(workflow.executor.pid_dir)
    root = Path(workflow.results_dir).resolve() / ("targeted-" + uuid4().hex)
    root.mkdir(parents=True)
    controller = ExperimentController(root, mode, plan)
    # Scope the reused watcher to this experiment, not the original FLASHIda workspace.
    if mode == "simulation":
        p["scan-limit"] = ""
        if not controller.execute(lambda progress: simulation._execute_batch(p,root,workflow.logger,plan,progress)):
            return False
    else:
        from .instrument import InstrumentAcquisition
        watcher = InstrumentAcquisition()
        watcher.workflow_dir, watcher.logger, watcher.executor = root, workflow.logger, workflow.executor
        if not controller.execute(lambda progress: watcher._acquire(p,queue,progress,True)):
            return False
        for row in plan["runs"]:
            ms2.wait_raw_stable(row["file_path"])
    record = controller.record
    if not ready_for_analysis(record):
        return False
    job = root / "job.json"
    simulation.write_json(job,dict(experiment_id=record["experiment_id"],plan=plan,
        settings=settings,
        cache_dir=str(cache)))
    launch = root / "launch.json"
    simulation.write_json(launch,{"state":"running","experiment_id":record["experiment_id"]})
    stages = ["prepare","deconvolve","consensus"] + (["statistics"] if plan["contrasts"] else []) + ["inclusion"]
    for stage in stages:
        try:
            ok = workflow.executor.run_python("targeted_stage",{"job":str(job),"out":str(root),"stage":stage})
        except BaseException as exc:
            simulation.write_json(launch,{"state":"failed","stage":stage,"experiment_id":record["experiment_id"],"error":str(exc)})
            raise
        if not ok:
            simulation.write_json(launch,{"state":"failed","stage":stage,"experiment_id":record["experiment_id"]})
            return False
    simulation.write_json(launch,{"state":"complete","experiment_id":record["experiment_id"]})
    try:
        compare_experiment(record,root)
    except (ValueError,OSError,KeyError) as exc:
        workflow.logger.log(f"Comparison unavailable: {exc}")
    policy = {k:p.get("ms2-"+k,v) for k,v in ms2.DEFAULT_POLICY.items() if k != "reasons"}
    simulation.write_json(root/"ms2-settings.json",{"policy":policy,"template":p.get("ms2-method",""),
        "executable":p.get("executable",""),"raw-files":p.get("raw-files","")})
    if p.get("ms2-method"):
        try:
            ctx = ms2.read_context(record,root)
            proposed = ms2.proposed_runs(ctx,policy)
            if any(r["include"] for r in proposed):
                ms2.make_bundle(ctx,policy,proposed,p["ms2-method"])
        except (ValueError,OSError,KeyError) as exc:
            workflow.logger.log(f"MS2 preparation requires review: {exc}")
    (root/"complete").touch()
    return True
