"""Local Windows/WSL MS1 replay for the hidden developer FLASHIda interface."""
from __future__ import annotations

import csv
from collections import Counter
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import re
import signal
import shlex
import subprocess
import threading
import time
from uuid import uuid4


def is_wsl() -> bool:
    """True in WSL2, not on ordinary Linux hosts (where Windows interop is unavailable)."""
    if os.name != "posix":
        return False
    if os.environ.get("WSL_DISTRO_NAME"):
        return True
    try:
        return "microsoft" in Path("/proc/sys/kernel/osrelease").read_text().lower()
    except OSError:
        return False


def supported_host() -> bool:
    return os.name == "nt" or is_wsl()


def to_windows_path(path: str | Path) -> str:
    """Translate a default /mnt/<drive> WSL path for a Windows .NET executable."""
    value = str(path)
    match = re.fullmatch(r"/mnt/([A-Za-z])(?:/(.*))?", value)
    if not match:
        raise ValueError("Simulation output must be on a Windows-mounted drive, e.g. /mnt/c/flashida_sim.")
    tail = (match.group(2) or "").replace("/", "\\")
    return match.group(1).upper() + ":\\" + tail


def run_root(workflow_dir: Path, params: dict | None = None) -> Path:
    """Preserve run data on NTFS for WSL + Windows producer/consumer sharing."""
    configured = str((params or {}).get("simulation-output-root") or "").strip()
    if is_wsl():
        try:
            path = Path(to_wsl_path(configured) if configured
                        else "/mnt/c/flashida_sim/flashapp_runs")
        except ValueError as exc:
            raise ValueError("Simulation output must use a Windows-mounted drive such as "
                             "/mnt/c/flashida_sim/flashapp_runs.") from exc
        # Never use the WSL ext4 workspace: Windows status updates need
        # the same shared local NTFS drive as the Python producer.
        to_windows_path(path)
        return path.resolve()
    return Path(configured).resolve() if configured else Path(workflow_dir) / "runs"


def consumer_command(exe: Path, folder: Path) -> list[str]:
    """The Windows .NET process must receive Windows paths, even from WSL."""
    if is_wsl():
        return [str(exe), "--simulate-directory", to_windows_path(folder),
                to_windows_path(folder / "method.json")]
    return [str(exe), "--simulate-directory", str(folder), str(folder / "method.json")]


def to_wsl_path(path: str | Path) -> str:
    value = str(path)
    if value.startswith("/mnt/"):
        return value
    match = re.fullmatch(r"([A-Za-z]):[\\/](.*)", value)
    if not match:
        raise ValueError("Select an absolute Windows drive path accessible through /mnt in WSL.")
    return "/mnt/" + match.group(1).lower() + "/" + match.group(2).replace("\\", "/")


def wsl_python(project: str, environment: str) -> str:
    if not project.startswith("/") or not environment.strip():
        raise ValueError("Specify an absolute WSL bundled backend path and conda environment.")
    prefix = ('CONDA="$HOME/miniconda3/bin/conda"; '
              'if [ -n "$CONDA_EXE" ]; then CONDA="$CONDA_EXE"; fi; '
              'test -x "$CONDA" || { echo "WSL conda executable not found" >&2; exit 2; }; ')
    return (prefix + "cd " + shlex.quote(project) + " && "
            '"$CONDA" run --no-capture-output -n '
            + shlex.quote(environment) + " python -u")


def producer_command(*, project: str, environment: str, input_file: str,
                     run_dir: str, cv: str = "", max_scans: str = "",
                     replay_mode: str = "recorded-cv", cache_dir=None, tools=None) -> list[str]:
    source = Path(input_file)
    if source.suffix.lower() not in (".raw", ".mzml") or not source.is_file():
        raise ValueError("Choose an existing MS1 .raw or .mzML file.")
    script = wsl_python(project, environment)
    script += (" -m tdp_instrument_simulator --input " +
               shlex.quote(str(source.resolve()) if is_wsl() else to_wsl_path(source.resolve())) +
               " --output-dir " + shlex.quote(to_wsl_path(run_dir)) +
               " --cache-dir " + shlex.quote(str(cache_dir) if cache_dir else ".cache/data"))
    for key, value in (tools or {}).items():
        if key not in ("fileconverter", "peakpicker", "ionmobilitybinning"):
            raise ValueError(f"Unknown replay tool: {key}")
        script += " --" + key + " " + shlex.quote(str(value))
    if replay_mode not in ("recorded-cv", "native-cycle"):
        raise ValueError("Invalid FAIMS replay mode.")
    script += " --replay-mode " + shlex.quote(replay_mode)
    if cv.strip():
        if not -300 <= float(cv) <= 300:
            raise ValueError("Invalid FAIMS CV.")
        script += " --cv " + shlex.quote(str(float(cv)))
    if max_scans.strip():
        if int(max_scans) <= 0:
            raise ValueError("Scan limit must be positive.")
        script += " --max-scans " + shlex.quote(str(int(max_scans)))
    return ["bash", "-lc", script] if is_wsl() else ["wsl.exe", "--exec", "/bin/bash", "-lc", script]


def design_command(*, project: str, environment: str, raw_dir: str,
                   design_dir: str) -> list[str]:
    if not Path(raw_dir).is_dir():
        raise ValueError("Experimental input folder does not exist.")
    root = Path(design_dir)
    if any((root / f).exists() for f in ("design.tsv", "run_metadata.tsv", "contrast.tsv")):
        raise FileExistsError("Design files already exist; refusing to overwrite.")
    script = (wsl_python(project, environment) +
              " -m tdp_experiment_design init --input-dir " +
              shlex.quote(to_wsl_path(Path(raw_dir).resolve())) +
              " --out " + shlex.quote(to_wsl_path(root.resolve())) +
              " --preset ecoli-aa-gd")
    return ["bash", "-lc", script] if is_wsl() else ["wsl.exe", "--exec", "/bin/bash", "-lc", script]


def create_experiment_design(*, project: str, environment: str, raw_dir: str,
                             design_dir: str) -> dict:
    command = design_command(project=project, environment=environment,
                             raw_dir=raw_dir, design_dir=design_dir)
    if not supported_host():
        raise RuntimeError("The design action requires local FLASHApp on Windows or WSL.")
    result = subprocess.run(command, capture_output=True, text=True,
                            errors="replace", timeout=180, check=False)
    if result.returncode:
        raise RuntimeError((result.stdout + "\n" + result.stderr)[-3500:])
    root = Path(design_dir)
    if not (root / "design.tsv").is_file() or not (root / "run_metadata.tsv").is_file():
        raise RuntimeError("Design tool completed without its two expected output files.")
    with (root / "design.tsv").open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    replicate_ids: dict[str, set[str]] = {}
    for row in rows:
        condition = row.get("MSstats_Condition", "")
        replicate = row.get("MSstats_BioReplicate", "")
        if condition and replicate:
            replicate_ids.setdefault(condition, set()).add(replicate)
    contrast = root / "contrast.tsv"
    # The Welch test requires at least two biological replicates on each side.
    # A partially discovered design remains useful as a draft, but must not
    # silently create a contrast which the analysis cannot test.
    if all(len(replicate_ids.get(name, ())) >= 2 for name in ("acetate", "glucose")):
        with contrast.open("x", encoding="utf-8", newline="") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(["contrast_id", "condition_a", "condition_b"])
            writer.writerow(["glucose_vs_acetate", "glucose", "acetate"])
    return {"runs": len(rows), "conditions": sorted(replicate_ids),
            "replicates_by_condition": {name: len(replicates) for name, replicates
                                         in sorted(replicate_ids.items())},
            "contrast_created": contrast.exists(), "directory": str(root),
            "output": result.stdout[-4000:]}


def write_json(path: Path, data: dict) -> None:
    temp = path.with_name(path.name + ".tmp")
    temp.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    os.replace(temp, path)


def read_display_bytes(path: Path) -> bytes | None:
    """Best-effort UI snapshot of a replay file on shared Windows/WSL storage.

    Windows can replace a status file between any existence check and read,
    or the NTFS mount can temporarily report ENODATA. The next UI refresh can
    try again. Never use this tolerant reader for replay-completion validation.
    """
    try:
        return Path(path).read_bytes()
    except OSError:
        return None


def read_run(folder: Path) -> dict:
    try:
        return json.loads((folder / "simulation.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def list_runs(workflow_dir: Path, params: dict | None = None) -> list[Path]:
    directory = run_root(workflow_dir, params)
    return sorted((p for p in directory.iterdir() if p.is_dir()), reverse=True) if directory.is_dir() else []


def verified_replay(folder: Path) -> dict:
    """Verify producer, actual published scans and native survey acknowledgements.

    CV 0 is annotated FAIMS; blank is unannotated, never conflated. The recorded
    source CV and native requested CV are kept separate in the command stream.
    """
    folder = Path(folder)
    plan = json.loads((folder / "replay-plan.json").read_text(encoding="utf-8"))
    consumer = json.loads((folder / "replay-consumer.json").read_text(encoding="utf-8"))
    status = json.loads((folder / "consumer_status.json").read_text(encoding="utf-8"))
    done = json.loads((folder / "producer_complete.json").read_text(encoding="utf-8"))
    count = plan["scan_count"]
    if (plan.get("schema_version") != 1 or consumer.get("schema_version") != 1
            or plan.get("mode") not in ("recorded-cv", "native-cycle")
            or consumer.get("mode") != plan["mode"] or consumer.get("state") != "complete"
            or type(count) is not int or count < 1 or consumer.get("scan_count") != count
            or done.get("schema_version") != 1 or done.get("scan_count") != count
            or status.get("state") != "complete"
            or status.get("last_completed_sequence") != count
            or status.get("last_received_sequence") != count):
        raise ValueError("Replay plan, producer and native completion disagree; update simulator if necessary")
    def group_counts(groups):
        result = {}
        for item in groups:
            cv, n = item["cv"], item["ms1_count"]
            if (cv in result or type(n) is not int or n <= 0
                    or (cv is not None and (isinstance(cv, bool) or not isinstance(cv, (int, float))
                                            or not math.isfinite(cv)))):
                raise ValueError("Invalid replay CV group")
            result[cv] = n
        return result

    expected = group_counts(plan["replay_groups"])
    source_counts = group_counts(plan["source_groups"])
    if (sum(expected.values()) != count
            or any(n > source_counts.get(cv, 0) for cv, n in expected.items())
            or plan.get("all_source_ms1") is not (source_counts == expected)):
        raise ValueError("Replay plan group counts disagree")
    limit, requested = plan.get("max_scans"), plan.get("requested_cv")
    if limit is not None and (type(limit) is not int or limit <= 0 or count > limit):
        raise ValueError("Replay scan limit disagrees with observed count")
    selected = source_counts
    if requested is not None:
        selected = {cv: n for cv, n in source_counts.items() if cv is not None and abs(cv-requested) <= .01}
        if len(selected) != 1 or not set(expected) <= set(selected):
            raise ValueError("Replay did not obey the selected CV filter")
    if count != min(sum(selected.values()), limit if limit is not None else sum(selected.values())):
        raise ValueError("Replay did not cover the expected number of selected source scans")

    def voltage(row, enabled_key, cv_key):
        enabled = row[enabled_key]
        if enabled == "0":
            return None
        if enabled != "1":
            raise ValueError("Invalid replay FAIMS enablement")
        cv = float(row[cv_key])
        if not math.isfinite(cv):
            raise ValueError("Invalid replay CV")
        return cv

    observed, commands = Counter(), Counter()
    # Read the producer and consumer rows in lockstep; only survey_echo rows
    # attest a spectrum was passed to the native engine, not AGC/MS2 commands.
    with (folder / "replay_log.tsv").open(encoding="utf-8-sig", newline="") as src, \
         (folder / "commands.tsv").open(encoding="utf-8-sig", newline="") as dst:
        producer_rows = csv.DictReader(src, delimiter="\t")
        # Native FLASHIda writes literal TSV, including quotes in tracking IDs.
        command_rows = csv.DictReader(dst, delimiter="\t", quoting=csv.QUOTE_NONE)
        def surveys():
            for row in command_rows:
                if row["disposition"] == "survey_echo":
                    yield row
                elif row["disposition"] == "unfulfilled" and row["ms_level"] == "2":
                    cv = voltage(row, "faims_enabled", "faims_cv")
                    commands[cv] += 1
        from itertools import zip_longest
        previous_rt = -math.inf
        for seq, (a, b) in enumerate(zip_longest(producer_rows, surveys()), 1):
            if a is None or b is None or int(a["sequence"]) != seq or int(b["sequence"]) != seq:
                raise ValueError(f"Missing or reordered replay survey at expected sequence {seq}: "
                                 f"producer={a.get('sequence') if a else None}, "
                                 f"consumer={b.get('sequence') if b else None}")
            cv = voltage(a, "faims_enabled", "faims_cv")
            native_source = voltage(b, "source_faims_enabled", "source_faims_cv")
            native_command = voltage(b, "faims_enabled", "faims_cv")
            rt = float(a["rt_seconds"])
            native_rt = float(b["rt_seconds"])
            if (not math.isfinite(rt) or not math.isfinite(native_rt) or rt < previous_rt
                    or abs(rt-native_rt) > 1e-6
                    or a["native_scan_number"] != b["original_scan_number"]
                    or cv != native_source or (cv is None) != (native_command is None)
                    or (cv is not None and abs(cv-native_command) > .15)):
                raise ValueError(f"Native survey disagrees with source spectrum {seq}")
            previous_rt = rt
            observed[cv] += 1
    if dict(observed) != expected:
        raise ValueError("Acknowledged CV scan counts differ from replay plan")
    if plan["mode"] == "recorded-cv" and any(cv not in expected for cv in commands):
        raise ValueError("An isolated native engine requested an undeclared CV")
    return {"replay_mode": plan["mode"], "all_source_ms1": plan["all_source_ms1"],
            "replayed_cv_groups": [
                {"cv": cv, "ms1_count": n, "ms2_requests": commands[cv]}
                for cv, n in expected.items()],
            "source_cv_groups": plan["source_groups"]}


def summarize(folder: Path) -> dict:
    status = json.loads((folder / "consumer_status.json").read_text(encoding="utf-8"))
    counts: dict[str, int] = {}
    ms2_count = 0
    with (folder / "commands.tsv").open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
            kind = row["disposition"]
            counts[kind] = counts.get(kind, 0) + 1
            if kind == "unfulfilled" and row.get("ms_level", "2") == "2":
                ms2_count += 1
    result = {"consumer_state": status.get("state"),
            "scans_received": int(status.get("last_received_sequence", 0)),
            "scans_completed": int(status.get("last_completed_sequence", 0)),
            "commands_by_disposition": counts,
            "ms2_requests_unfulfilled": ms2_count}
    if (folder / "replay-plan.json").is_file():
        result.update(verified_replay(folder))
    return result


def _capture(proc: subprocess.Popen, log: Path,
             ready: threading.Event | None = None) -> None:
    def reader():
        with log.open("w", encoding="utf-8") as out:
            for line in proc.stdout:
                out.write(line)
                out.flush()
                if ready is not None and "waiting for FLASHIda consumer" in line:
                    ready.set()
    threading.Thread(target=reader, daemon=True).start()


def _kill(proc: subprocess.Popen | None) -> None:
    if proc is None or proc.poll() is not None:
        return
    if os.name == "nt":
        subprocess.run(["taskkill", "/PID", str(proc.pid), "/T", "/F"],
                       capture_output=True, timeout=10, check=False)
    elif is_wsl():
        try:
            os.killpg(proc.pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
    else:
        proc.terminate()
    try:
        proc.wait(timeout=10)
    except subprocess.TimeoutExpired:
        proc.kill()


def native_producer_command(source, folder, cache, tools, replay_mode, cv="", limit=""):
    """Run the bundled producer in the same Windows Python environment as analysis."""
    import sys
    backend = Path(__file__).resolve().parents[1] / "targeted_backend"
    # Use -m with an explicit bundled package path instead of requiring a checkout.
    command = [sys.executable, "-u", "-c",
        "import sys,runpy;sys.path.insert(0,sys.argv.pop(1));runpy.run_module('tdp_instrument_simulator',run_name='__main__')",
        str(backend), "--input", str(source), "--output-dir", str(folder),
        "--cache-dir", str(cache), "--replay-mode", replay_mode]
    for key, value in tools.items():
        command.extend(["--" + key, str(value)])
    if cv: command.extend(["--cv", cv])
    if limit: command.extend(["--max-scans", limit])
    return command


def tracked_spawn(command, pid_dir=None, **kwargs):
    """Use the template's birth-time markers for both replay subprocesses."""
    proc = subprocess.Popen(command, **kwargs)
    if pid_dir is not None:
        from src.workflow.process_state import register_process_marker
        marker = Path(pid_dir) / str(proc.pid)
        try:
            marker.parent.mkdir(parents=True, exist_ok=True)
            register_process_marker(marker, proc.pid)
        except BaseException:
            _kill(proc)
            raise
    return proc


def execute(params: dict, workflow_dir: Path, logger) -> bool:
    if not supported_host():
        raise RuntimeError("FLASHIda MS1 simulation requires Windows or WSL with Windows interop.")
    source = Path(str(params.get("ms1-source") or "").strip()).resolve()
    exe = Path(str(params.get("simulator-executable") or "").strip()).resolve()
    method = Path(str(params.get("simulation-method") or "").strip()).resolve()
    env = str(params.get("wsl-environment") or "openms-experiments").strip()
    cv = str(params.get("faims-cv") or "").strip()
    limit = str(params.get("scan-limit") or "").strip()
    replay_mode = str(params.get("faims-replay-mode") or "recorded-cv")
    if not exe.is_file() or exe.name.lower() != "flash.simulator.exe":
        raise ValueError("Select Flash.Simulator.exe (not instrument Flash.exe).")
    if not method.is_file():
        raise ValueError("Select a FLASHIda method JSON.")
    parsed = json.loads(method.read_text(encoding="utf-8-sig"))
    targeting = (parsed.get("precursor_selection") or {}).get("targeting", "none")
    if targeting != "none":
        raise ValueError("Only baseline targeting=none is supported in this milestone.")
    backend = Path(__file__).resolve().parents[1] / "targeted_backend"
    project = str(backend)
    cache = Path(params.get("_targeted_cache") or Path(workflow_dir)/"tdp-cache").resolve()
    tools = {k: params[k+"-executable"] for k in ("fileconverter","peakpicker","ionmobilitybinning") if k+"-executable" in params}
    pid_dir = params.get("_targeted_pid_dir")
    root = run_root(workflow_dir, params)
    root.mkdir(parents=True, exist_ok=True)
    folder = root / (datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
                     + "_" + uuid4().hex[:8])
    folder.mkdir()
    (folder / "method.json").write_bytes(method.read_bytes())
    command = (native_producer_command(source, folder, cache, tools, replay_mode, cv, limit)
               if os.name == "nt" else producer_command(project=project, environment=env,
                   input_file=str(source), run_dir=str(folder), cv=cv, max_scans=limit,
                   replay_mode=replay_mode, cache_dir=cache, tools=tools))
    meta = {"state": "preparing", "source": str(source), "method": str(method),
            "cv": cv, "requested_replay_mode": replay_mode, "max_scans": limit or "all", "run_directory": str(folder),
            "sample_id": str(params.get("sample-id") or ""),
            "condition": str(params.get("condition") or ""),
            "biological_replicate": str(params.get("biological-replicate") or ""),
            "experimental_design": str(params.get("experimental-design") or ""),
            "experiment_id": str(params.get("experiment-id") or ""),
            "started_utc": datetime.now(timezone.utc).isoformat()}
    write_json(folder / "simulation.json", meta)
    producer = consumer = None
    try:
        logger.log("Preparing centroided MS1 input in WSL...")
        producer = tracked_spawn(command, pid_dir, stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT, text=True,
                                    errors="replace", bufsize=1,
                                    **({"start_new_session": True} if is_wsl() else {}))
        meta["producer_pid"] = producer.pid
        write_json(folder / "simulation.json", meta)
        ready = threading.Event()
        _capture(producer, folder / "producer.log", ready)
        deadline = time.monotonic() + 1800
        while not ready.wait(0.2):
            if producer.poll() is not None:
                raise RuntimeError("MS1 preparation failed; inspect producer.log.")
            if time.monotonic() > deadline:
                raise TimeoutError("MS1 preparation exceeded 30 minutes.")
        if not (folder / "replay-plan.json").is_file():
            raise RuntimeError("Producer did not publish the M3 replay plan; update the bundled simulator producer.")
        logger.log("Starting FLASHIda standalone native acquisition simulator...")
        meta["state"] = "running"
        consumer = tracked_spawn(consumer_command(exe, folder), pid_dir,
                                    cwd=str(exe.parent), stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT, text=True,
                                    errors="replace", bufsize=1,
                                    **({"start_new_session": True} if is_wsl() else {}))
        meta["consumer_pid"] = consumer.pid
        write_json(folder / "simulation.json", meta)
        _capture(consumer, folder / "consumer.log")
        while producer.poll() is None or consumer.poll() is None:
            if producer.poll() not in (None, 0):
                raise RuntimeError("MS1 producer failed; inspect producer.log.")
            if consumer.poll() not in (None, 0):
                raise RuntimeError("FLASHIda simulator failed; inspect consumer.log.")
            time.sleep(0.2)
        if producer.returncode or consumer.returncode:
            raise RuntimeError(f"Simulation exited: producer={producer.returncode}, "
                               f"consumer={consumer.returncode}")
        if not (folder / "replay-consumer.json").is_file():
            raise RuntimeError("Simulator did not publish M3 completion; install the updated Flash.Simulator.exe.")
        stats = summarize(folder)
        if stats["consumer_state"] != "complete" or (
                stats["scans_completed"] != stats["scans_received"]):
            raise RuntimeError(f"Consumer has incomplete acknowledgements: {stats}")
        meta.update(stats)
        meta["state"] = "complete"
        logger.log(f"Completed MS1 replay: {stats}")
        return True
    except Exception as error:
        meta["state"] = "failed"
        meta["error"] = str(error)
        logger.log(f"MS1 replay failed: {error}")
        return False
    finally:
        _kill(producer)
        _kill(consumer)
        if pid_dir is not None:
            from src.workflow.process_state import prune_exited_marker
            for child in (producer, consumer):
                if child is not None:
                    prune_exited_marker(Path(pid_dir) / str(child.pid))
        meta["ended_utc"] = datetime.now(timezone.utc).isoformat()
        write_json(folder / "simulation.json", meta)


def stop_children(folder: Path) -> None:
    """Terminate only the processes recorded for this run; reject reused PIDs."""
    if not supported_host():
        return
    import psutil

    data = read_run(folder)
    for key, needle in (("producer_pid", "tdp_instrument_simulator"),
                        ("consumer_pid", "flash.simulator.exe")):
        pid = data.get(key)
        if not isinstance(pid, int):
            continue
        try:
            p = psutil.Process(pid)
            command = " ".join(p.cmdline()).lower()
            run_marker = (to_windows_path(folder) if is_wsl() and
                          key == "consumer_pid" else to_wsl_path(folder)
                          if os.name == "nt" and key == "producer_pid"
                          else str(folder)).lower()
            if needle not in command or run_marker not in command:
                continue
            if is_wsl():
                os.killpg(pid, signal.SIGTERM)
            else:
                subprocess.run(["taskkill", "/PID", str(pid), "/T", "/F"],
                               capture_output=True, timeout=10, check=False)
        except (psutil.NoSuchProcess, psutil.AccessDenied, ProcessLookupError):
            continue



def execute_batch(params: dict, workflow_dir: Path, logger) -> bool:
    """Replay exactly the per-file plan that also generates the OpenMS design.

    A failed file stops the batch; successful files and acquisition logs remain
    available. No MS2 commands are converted into spectra or identifications.
    """
    from src.targeted_acquisition.experiment import load_plan, validated_plan
    from src.targeted_acquisition.controller import ExperimentController
    plan = validated_plan(load_plan(workflow_dir))
    controller = ExperimentController(workflow_dir, "simulation", plan,
                                      full_replay=not str(params.get("scan-limit") or "").strip())
    return controller.execute(lambda progress: _execute_batch(params, workflow_dir, logger, plan, progress))


def _execute_batch(params, workflow_dir, logger, plan, progress):
    design_dir = Path(workflow_dir) / "experimental_design"
    design_dir.mkdir(parents=True, exist_ok=True)
    root = run_root(workflow_dir, params)
    root.mkdir(parents=True, exist_ok=True)
    batch = root / ("batch_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
                    + "_" + uuid4().hex[:8] + ".json")
    record = {"state": "running", "design": str(design_dir),
              "files": plan["runs"], "contrasts": plan["contrasts"],
              "outcomes": []}
    write_json(batch, record)
    try:
        for i, row in enumerate(plan["runs"], 1):
            logger.log(f"FLASHIda baseline MS1 replay {i}/{len(plan['runs'])}: {row['file_path']}")
            per_run = dict(params, **{
                "ms1-source": row["file_path"],
                "faims-cv": row["faims_cv"],
                "sample-id": row["sample_id"],
                "condition": row["condition"],
                "biological-replicate": row["biological_replicate"],
                "experimental-design": str(design_dir),
                "experiment-id": progress.record["experiment_id"],
            })
            progress.update_run(row["file_path"], "running")
            before = set(list_runs(workflow_dir, params))
            success = execute(per_run, workflow_dir, logger)
            created = [p for p in list_runs(workflow_dir, params) if p not in before
                       and read_run(p).get("experiment_id") == progress.record["experiment_id"]]
            success = bool(success and len(created) == 1 and read_run(created[0]).get("all_source_ms1") is True)
            record["outcomes"].append({
                "file_path": row["file_path"], "sample_id": row["sample_id"],
                "condition": row["condition"],
                "biological_replicate": row["biological_replicate"],
                "directory": str(created[0]) if created else "",
                "success": success,
            })
            write_json(batch, record)
            provenance = {}
            if len(created) == 1:
                meta = read_run(created[0])
                provenance = {k: meta[k] for k in ("replay_mode", "all_source_ms1", "replayed_cv_groups") if k in meta}
            progress.update_run(row["file_path"], "complete" if success else "failed",
                                directory=str(created[0]) if len(created) == 1 else "", **provenance)
            if not success:
                record["state"] = "failed"
                write_json(batch, record)
                return False
        record["state"] = "complete"
        write_json(batch, record)
        return True
    except BaseException:
        record["state"] = "interrupted"
        write_json(batch, record)
        raise
