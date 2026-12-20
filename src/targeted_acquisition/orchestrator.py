"""Shared experiment handoff between acquisition and scientific template stages."""
import csv
import json
import os
from pathlib import Path
from uuid import uuid4

from . import simulation, ms2
from .experiment import validated_plan
from .controller import ExperimentController, ready_for_analysis, STATE_FILE
from .comparison_experiment import compare_experiment
from src.workflow.ExperimentalDesign import load_design


def plan_from_workflow(workflow):
    p = workflow.params
    mode = p.get("acquisition-mode", "simulation")
    runs, queue, contrasts = [], [], []
    if mode == "simulation":
        selected = p.get("mzML-files") or []
        if isinstance(selected, str):
            selected = [selected]
        paths = [str(Path(x).resolve()) for x in workflow.file_manager.get_files(selected)]
        design = load_design(workflow.workflow_dir, paths)
        seen = set()
        for path, row in zip(paths, design.to_dict("records"), strict=True):
            key = (row["condition"], row["replicate"])
            if not key[0] or key in seen or row["fraction"] != 1:
                raise ValueError("Assign distinct biological samples; fractions and technical replicates are unsupported")
            seen.add(key)
            runs.append(dict(file_path=path, sample_id=f"sample_{len(runs)+1}", condition=key[0],
                             biological_replicate=len(runs)+1))
    elif mode == "instrument":
        if os.name != "nt":
            raise ValueError("Instrument acquisition requires FLASHApp on the Windows instrument PC")
        raw = Path(p.get("raw-files", ""))
        if not raw.is_absolute() or not raw.is_dir():
            raise ValueError("Choose an existing absolute instrument RAW folder")
        method = json.loads(Path(p["instrument-ms1-method"]).read_text(encoding="utf-8-sig"))
        if method.get("precursor_selection", {}).get("targeting", "none") != "none":
            raise ValueError("Initial MS1 method must be untargeted")
        from src.flashida_method import name_problem
        names = []
        for line in csv.reader(p.get("instrument-samples", "").splitlines()):
            if not line or not any(line):
                continue
            name, sample, condition, replicate = [x.strip() for x in line]
            problem = name_problem(name, names)
            if problem or Path(name).name != name or "." in name:
                raise ValueError(f"Invalid fresh RAW name: {name}")
            names.append(name)
            runs.append(dict(file_path=str(raw / (name+".raw")), sample_id=sample,
                             condition=condition, biological_replicate=replicate))
            queue.append(dict(name=name, method=method))
    else:
        raise ValueError("Choose instrument or simulation")
    for line in p.get("tdp-contrasts", "").splitlines():
        if line.strip():
            a,b = [x.strip() for x in line.split(",")]
            contrasts.append(dict(contrast_id=f"contrast_{len(contrasts)+1}",condition_a=a,condition_b=b))
    return mode, validated_plan(dict(runs=runs,contrasts=contrasts),check_files=mode=="simulation"), queue


def execute_experiment(workflow):
    from src.TargetedAcquisitionWorkflow import SCIENTIFIC_KEYS
    mode, plan, queue = plan_from_workflow(workflow)
    p = dict(workflow.params)
    root = Path(workflow.results_dir).resolve() / ("targeted-" + uuid4().hex)
    root.mkdir(parents=True)
    controller = ExperimentController(root, mode, plan)
    # Scope the reused watcher to this experiment, not the original FLASHIda workspace.
    if mode == "simulation":
        p["scan-limit"] = ""
        if not controller.execute(lambda progress: simulation._execute_batch(p,root,workflow.logger,plan,progress)):
            return False
    else:
        from types import SimpleNamespace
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
        settings={k:p[k] for k in SCIENTIFIC_KEYS if k in p},
        cache_dir=str(Path(workflow.workflow_dir).resolve()/"tdp-cache")))
    launch = root / "launch.json"
    simulation.write_json(launch,{"state":"running","experiment_id":record["experiment_id"]})
    stages = ["prepare","deconvolve","consensus"] + (["statistics"] if plan["contrasts"] else []) + ["inclusion"]
    for stage in stages:
        if not workflow.executor.run_python("targeted_stage",{"job":str(job),"out":str(root),"stage":stage}):
            simulation.write_json(launch,{"state":"failed","stage":stage})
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
