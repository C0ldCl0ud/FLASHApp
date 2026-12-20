"""Run-scoped structured logging for thesis command-line experiments.

Files: $PWD/logs/<process>/<UTC timestamp>_<PID>.log
First line: COMMAND: ... ; following lines: JSON Lines events.
Standard library only. Avoid putting secrets in command-line arguments.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from datetime import datetime, timezone
import json
import logging
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import time
from typing import Any, Sequence

_PROCESS_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_-]{0,63}$")
_EVENT_RE = re.compile(r"^[A-Z][A-Z0-9_]*$")


def _command_text(argv: Sequence[str]) -> str:
    parts = [str(arg) for arg in argv]
    return subprocess.list2cmdline(parts) if os.name == "nt" else shlex.join(parts)


class _JSONFormatter(logging.Formatter):
    def __init__(self, process: str, run_id: str) -> None:
        super().__init__()
        self.process = process
        self.run_id = run_id

    def format(self, record: logging.LogRecord) -> str:
        result: dict[str, Any] = {
            "timestamp_utc": datetime.fromtimestamp(record.created, timezone.utc).isoformat(timespec="milliseconds"),
            "level": record.levelname,
            "process": self.process,
            "run_id": self.run_id,
            "event": getattr(record, "event", "UNCLASSIFIED"),
            "message": record.getMessage(),
            "fields": getattr(record, "fields", {}),
        }
        if record.exc_info:
            result["exception"] = self.formatException(record.exc_info)
        return json.dumps(result, sort_keys=True, ensure_ascii=False, default=str)


class _ConsoleFormatter(logging.Formatter):
    def format(self, record: logging.LogRecord) -> str:
        line = f"{record.levelname:<7} [{getattr(record, 'event', 'UNCLASSIFIED')}] {record.getMessage()}"
        if record.exc_info:
            line += "\n" + self.formatException(record.exc_info)
        return line


@dataclass
class RunLog:
    process: str
    run_id: str
    log_path: Path
    command: tuple[str, ...]
    _logger: logging.Logger = field(repr=False)
    _started: float = field(default_factory=time.perf_counter, repr=False)
    _closed: bool = field(default=False, repr=False)

    def event(self, tag: str, message: str, *, level: int = logging.INFO, **fields: Any) -> None:
        if self._closed:
            raise RuntimeError("Run logger is closed")
        if not _EVENT_RE.fullmatch(tag):
            raise ValueError("Event tag must be UPPER_SNAKE_CASE")
        self._logger.log(level, message, extra={"event": tag, "fields": fields})

    def exception(self, tag: str, message: str, **fields: Any) -> None:
        if self._closed:
            raise RuntimeError("Run logger is closed")
        if not _EVENT_RE.fullmatch(tag):
            raise ValueError("Event tag must be UPPER_SNAKE_CASE")
        self._logger.error(message, exc_info=True, extra={"event": tag, "fields": fields})

    def close(self, *, failed: bool = False) -> None:
        if self._closed:
            return
        self.event(
            "RUN_FAILED" if failed else "RUN_COMPLETE", "Run finished",
            level=logging.ERROR if failed else logging.INFO,
            elapsed_seconds=round(time.perf_counter() - self._started, 3),
        )
        for handler in list(self._logger.handlers):
            handler.flush()
            handler.close()
            self._logger.removeHandler(handler)
        self._closed = True

    def __enter__(self) -> RunLog:
        return self

    def __exit__(self, exc_type, exc_value, traceback) -> bool:
        if exc_type is not None:
            self.exception("UNHANDLED_EXCEPTION", "Uncaught exception in run", error_type=exc_type.__name__)
        self.close(failed=exc_type is not None)
        return False


def start_run_logging(
    process: str, *, command: Sequence[str] | None = None,
    cwd: str | Path | None = None, console_level: int = logging.INFO,
) -> RunLog:
    """Create a unique per-run log under the current working directory."""
    if not _PROCESS_RE.fullmatch(process):
        raise ValueError("process must contain only letters, digits, underscores or dashes")
    argv = tuple(str(arg) for arg in (
        command if command is not None else getattr(sys, "orig_argv", [sys.executable, *sys.argv])
    ))
    if not argv:
        raise ValueError("command must not be empty")

    directory = (Path(cwd) if cwd is not None else Path.cwd()) / "logs" / process
    directory.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S_%fZ")
    run_id = f"{stamp}_{os.getpid()}"
    for index in range(1000):
        suffix = f"_{index}" if index else ""
        path = directory / f"{run_id}{suffix}.log"
        try:
            with path.open("x", encoding="utf-8", newline="\n") as stream:
                stream.write("COMMAND: " + _command_text(argv) + "\n")
            break
        except FileExistsError:
            continue
    else:
        raise RuntimeError("Could not create a unique run log")

    print("COMMAND: " + _command_text(argv), flush=True)
    logger = logging.getLogger(f"tdp.{process}.{run_id}{suffix}")
    logger.setLevel(logging.DEBUG)
    logger.propagate = False

    file_handler = logging.FileHandler(path, encoding="utf-8")
    file_handler.setLevel(logging.DEBUG)
    file_handler.setFormatter(_JSONFormatter(process, run_id))
    logger.addHandler(file_handler)
    terminal = logging.StreamHandler(sys.stdout)
    terminal.setLevel(console_level)
    terminal.setFormatter(_ConsoleFormatter())
    logger.addHandler(terminal)

    run = RunLog(process, run_id, path, argv, logger)
    run.event(
        "RUN_START", "Run initialized", cwd=str(Path.cwd()), log_path=str(path),
        python_version=sys.version.split()[0], pid=os.getpid(), command_argv=list(argv),
    )
    return run
