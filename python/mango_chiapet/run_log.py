"""Append one JSON record per event to the sample's run history."""

from collections import deque
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from datetime import UTC, datetime
import fcntl
from importlib.metadata import version
import json
import math
import os
from pathlib import Path
import re
import stat
import subprocess
import sys
from threading import Lock
from time import monotonic
from typing import TextIO
from uuid import uuid4
import warnings


def error_message(error):
    if isinstance(error, subprocess.CalledProcessError) and error.stderr:
        return f"{error}\n{error.stderr}"
    return str(error) or type(error).__name__


class RunLog:
    def __init__(self, stream, stage):
        self.stream = stream
        self.stage = stage
        self.run_id = uuid4().hex
        self.operation = "check inputs"
        self.tools = set()
        self.lock = Lock()
        self.counts = {}
        self.written = []
        self.removed = []

    def record(self, event, **details):
        row = dict(
            time=datetime.now(UTC).isoformat(),
            run_id=self.run_id,
            stage=self.stage,
            event=event,
            **details,
        )
        line = json.dumps(row, default=str, allow_nan=False) + "\n"
        with self.lock:
            fcntl.flock(self.stream, fcntl.LOCK_EX)
            try:
                self.stream.write(line)
                self.stream.flush()
            finally:
                fcntl.flock(self.stream, fcntl.LOCK_UN)

    def warning(self, message):
        print(message, file=sys.stderr)
        self.record("warning", message=message)

    @contextmanager
    def tool_stderr(self, program, operation, mate=None):
        """Tee diagnostics while the child runs, including both sides of a BEDTools pipe."""
        self.operation = operation
        if program not in self.tools:
            self.tools.add(program)
            try:
                probe = subprocess.run(
                    [program, "--version"],
                    capture_output=True,
                    timeout=10,
                    text=True,
                    errors="replace",
                )
                lines = (probe.stdout.strip() or probe.stderr.strip()).splitlines()
                tool_version = lines[0] if probe.returncode == 0 and lines else None
            except (OSError, subprocess.TimeoutExpired):
                tool_version = None
            self.record("tool", program=program, version=tool_version)
        tail = deque(maxlen=4)
        read_fd, write_fd = os.pipe()

        def relay():
            with os.fdopen(read_fd, "rb") as reader:
                for raw in reader:
                    message = raw.decode(errors="replace")
                    sys.stderr.write(message)
                    sys.stderr.flush()
                    message = message.rstrip("\r\n")
                    self.record(
                        "tool_stderr",
                        program=program,
                        operation=operation,
                        message=message,
                    )
                    if message:
                        tail.append(message)
                    if mate:
                        count = re.match(r"# (reads [^:]+): (\d+)", message)
                        if count:
                            self.counts[f"{mate} {count[1]}"] = int(count[2])

        try:
            with ThreadPoolExecutor(max_workers=1) as pool:
                pending = pool.submit(relay)
                with os.fdopen(write_fd, "wb") as writer:
                    yield writer
                pending.result()
        except subprocess.CalledProcessError as exc:
            exc.stderr = "\n".join(tail)
            raise

    def run(self, command, *, operation=None, mate=None, **kwargs):
        with self.tool_stderr(
            command[0], operation or f"{command[0]} {command[1]}", mate
        ) as stderr:
            return subprocess.run(command, stderr=stderr, **kwargs)


@contextmanager
def run_log(args, inputs):
    path = args.outdir / f"{args.prefix}.mango.log"
    if path.absolute() in (p.absolute() for p in inputs):
        raise ValueError(f"log would overwrite an input: {path}")
    args.outdir.mkdir(parents=True, exist_ok=True)
    flags = os.O_WRONLY | os.O_APPEND | os.O_CREAT | os.O_NOFOLLOW | os.O_NONBLOCK
    with os.fdopen(os.open(path, flags, 0o666), "a", encoding="utf-8") as stream:
        log_stat = os.fstat(stream.fileno())
        if not stat.S_ISREG(log_stat.st_mode):
            raise ValueError(f"expected regular log file: {path}")
        for source in inputs:
            try:
                input_stat = source.stat()
            except OSError:
                continue  # The stage reports unreadable inputs after the start record.
            if os.path.samestat(input_stat, log_stat):
                raise ValueError(f"log would overwrite an input: {source}")
        log = RunLog(stream, args.command)
        started = monotonic()
        params = {
            k: str(v) if isinstance(v, float) and not math.isfinite(v) else v
            for k, v in vars(args).items()
            if k not in {"command", "stage", "run"}
        }
        log.record(
            "start",
            version=version("mango-chiapet"),
            parameters=params,
            cwd=Path.cwd(),
            inputs=[p.absolute() for p in inputs],
        )
        result = {"status": "success"}
        try:
            with warnings.catch_warnings():
                previous = warnings.showwarning

                def showwarning(
                    message: Warning | str,
                    category: type[Warning],
                    filename: str,
                    lineno: int,
                    file: TextIO | None = None,
                    line: str | None = None,
                ) -> None:
                    log.record("warning", message=f"{category.__name__}: {message}")
                    previous(message, category, filename, lineno, file, line)

                setattr(warnings, "showwarning", showwarning)
                yield log
        except BaseException as exc:
            result = dict(
                status="failed", operation=log.operation, error=error_message(exc)
            )
            raise
        finally:
            log.record(
                "end",
                **result,
                elapsed_seconds=round(monotonic() - started, 6),
                counts=log.counts,
                written=log.written,
                removed=log.removed,
            )
