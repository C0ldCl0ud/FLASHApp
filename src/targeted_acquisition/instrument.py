"""Managed instrument watcher recovered from the thesis acquisition branch."""
import json
from pathlib import Path
import time
from src import flashida


class InstrumentAcquisition:
    poll_interval = 1.0

    def _acquire(self, params, runs, progress, managed, *, targeted=None) -> bool:
        from src.instrument_ownership import instrument_ownership
        with instrument_ownership():
            return self._acquire_owned(params, runs, progress, managed, targeted=targeted)

    def _acquire_owned(self, params, runs, progress, managed, *, targeted=None) -> bool:
        from src import flashida_folder, flashida_method

        folder = str(params.get('method-folder') or '').strip()

        exe = Path(str(params.get('executable') or '').strip())
        if str(exe) in ('', '.'):
            self.logger.log('Enter the path to the FLASHIda executable.')
            return False
        if exe.suffix.lower() != '.exe' or not exe.is_file():
            self.logger.log(f"The FLASHIda executable '{exe}' is not an existing .exe file.")
            return False
        raw_dir = Path(str(params.get('raw-files') or '').strip())
        if str(raw_dir) in ('', '.') or not raw_dir.is_dir():
            self.logger.log(f"Raw file folder '{raw_dir}' is not a folder.")
            return False

        if not runs:
            self.logger.log('Add the runs to acquire to the table first.')
            return False
        # Each run's method as FLASHIda reads it, checked before anything waits.
        method_dir = Path(self.workflow_dir, 'methods')
        method_dir.mkdir(exist_ok=True)
        methods, names, ok = {}, [], True
        for run in runs:
            name = str(run.get('name') or '').strip()
            problem = flashida_method.name_problem(name, names)
            if problem:
                self.logger.log(f"Run '{name}': {problem}")
                ok = False
                continue
            names.append(name)
            # The method file as it is now (a table saved before the method
            # folder keeps the method in the run)
            if run.get('method_file'):
                try:
                    method = flashida_folder.read(folder, run['method_file']) \
                        if flashida_folder.usable(folder) else None
                except ValueError as e:
                    self.logger.log(f"Run '{name}': {e}")
                    ok = False
                    continue
                if method is None:
                    self.logger.log(f"Run '{name}': the method folder '{folder}' is not a folder.")
                    ok = False
                    continue
            else:
                method = run.get('method')
            if not isinstance(method, dict):
                self.logger.log(f"Run '{name}': pick a method.")
                ok = False
                continue
            run = dict(run, method=method)
            problems = flashida_method.check(run['method'])
            if problems and managed:
                raise ValueError(f'Invalid method for {name}: {problems}')
            if problems:
                # Not a reason to stop: the user started despite the warning on
                # the page (Run anyway), and FLASHIda checks the method itself.
                self.logger.log(f"WARNING: the method of run '{name}' fails FLASHApp's check "
                                '(started anyway; FLASHIda checks it):')
                for line in problems:
                    self.logger.log(f'  {line}')
            unknown = flashida_method.unknown_keys(run['method'])
            if unknown:
                self.logger.log(f"The method of run '{name}' has keys this FLASHApp does not know; "
                                f"FLASHIda checks them: {', '.join(unknown)}")
            path = Path(method_dir, flashida_method.method_file_name(name))
            path.write_text(json.dumps(run['method'], indent=2), encoding='utf-8')
            methods[name.casefold()] = (name, path, run.get('method_file'))
        if not ok:
            return False

        status = {'raw_dir': str(raw_dir), 'started': time.time(), 'runs': {},
                  'sequence': None, 'scheduled': {}, 'extra': []}
        state = status['runs']
        for name in names:
            state[name] = {'state': 'waiting'}

        seen = flashida.raw_names(raw_dir)
        for name in sorted(seen):
            if name.casefold() in methods:
                self.logger.log(f"'{name}.raw' is already in the folder: FLASHIda is not started for it.")
                state[methods[name.casefold()][0]] = {'state': 'skipped'}
                progress.update_run(name + '.raw', 'skipped', reason='RAW file existed before start')
        if managed and any(row['state'] == 'skipped' for row in state.values()):
            flashida.write_status(self.workflow_dir, status)
            self.logger.log('ERROR: Managed experiments require fresh RAW filenames; existing files were skipped.')
            return False

        sequence_key = None
        self.logger.log(f"Watching '{raw_dir}' for the newest sequence and new raw files...")
        while True:
            sld = flashida.newest_sequence(raw_dir)
            try:
                key = (str(sld), sld.stat().st_mtime) if sld else None
            except OSError:  # replaced while it was looked at
                sld, key = None, sequence_key
            if sld is not None and key != sequence_key:
                sequence_key = key
                rows = []
                if sld is not None:
                    try:
                        rows = flashida.sequence_rows(sld)
                    except OSError as e:
                        self.logger.log(f"Could not read the sequence '{sld.name}': {e}")
                planned = flashida.scheduled(rows, names)
                status['sequence'] = {'name': sld.name, 'modified': key[1],
                                      'read': time.time(), 'rows': len(rows)} if sld else None
                status['scheduled'] = planned
                status['extra'] = [r for r in rows if r['name'].casefold() not in methods]
                if sld is not None:
                    missing = [n for n in names if n not in planned]
                    self.logger.log(
                        f"Sequence '{sld.name}': {len(planned)} of {len(names)} runs scheduled"
                        + (f", not in it: {', '.join(missing)}" if missing else '') + '.'
                    )
            flashida.write_status(self.workflow_dir, status)

            for name in sorted(flashida.raw_names(raw_dir) - seen):
                seen.add(name)
                if name.casefold() not in methods:
                    self.logger.log(f"New raw file '{name}.raw' is not in the runs table: left alone.")
                    continue
                run_name, method_path, method_file = methods[name.casefold()]
                if method_file:
                    # The method file as it is now: an edit made while waiting counts
                    try:
                        method_path.write_text(json.dumps(flashida_folder.read(folder, method_file), indent=2),
                                               encoding='utf-8')
                    except (ValueError, OSError) as e:
                        self.logger.log(f"WARNING: {e} Run '{run_name}' gets the method as it was at the start.")
                if targeted is not None:
                    from src.targeted_acquisition.ms2 import verify_run
                    verify_run(targeted, run_name, method_path)
                    if run_name not in status['scheduled']:
                        raise ValueError(f'Targeted run {run_name} is not in the approved sequence')
                elif managed and run_name not in status['scheduled']:
                    raise ValueError(f'Managed run {run_name} is not in the Xcalibur sequence')
                elif run_name not in status['scheduled']:
                    self.logger.log(f"'{name}.raw' is not in the newest sequence; starting FLASHIda anyway.")
                log_dir = flashida.method_log_dir(method_path, exe.parent)
                flashida.remember_log_folder(self.workflow_dir, log_dir)
                self.logger.log(
                    f"New raw file '{name}.raw': starting FLASHIda with the method of run "
                    f"'{run_name}' (logs in '{log_dir}')..."
                )
                from src.targeted_acquisition.comparison_experiment import log_folders
                try:
                    prior_logs = log_folders(log_dir, name + '.raw')
                except OSError:
                    prior_logs = None
                progress.update_run(run_name + '.raw', 'running', method_path=str(method_path))
                state[run_name] = {'state': 'running', 'since': time.time()}
                flashida.write_status(self.workflow_dir, status)
                done = self.executor.run_command(
                    [exe, '-m', method_path, '-r', Path(raw_dir, name + '.raw')],
                    cwd=exe.parent,
                )
                state[run_name] = {'state': 'done' if done else 'failed',
                                   'since': state[run_name]['since'], 'ended': time.time()}
                flashida.write_status(self.workflow_dir, status)
                native_log = ""
                try:
                    new_logs = log_folders(log_dir, name + '.raw') - prior_logs if prior_logs is not None else set()
                    if len(new_logs) == 1:
                        native_log = str(next(iter(new_logs)))
                except OSError:
                    pass
                if not native_log:
                    self.logger.log(f"WARNING: No unique new native log folder for {name}; M2 comparison unavailable.")
                progress.update_run(run_name + '.raw', 'complete' if done else 'failed',
                                    raw_path=str(Path(raw_dir, name + '.raw')), log_directory=str(log_dir),
                                    native_log_directory=native_log)
                self.logger.log(f"FLASHIda {'finished' if done else 'failed'} for '{name}.raw'.")
                if managed and not done:
                    return False
            if managed and progress.all_terminal:
                return all(row['state'] == 'done' for row in state.values())
            time.sleep(self.poll_interval)
