import os
from pathlib import Path
import stat
import subprocess
from tempfile import TemporaryDirectory

from .run_log import error_message


SUFFIXES = (
    "_1.same.fastq",
    "_2.same.fastq",
    "_1.chim.fastq",
    "_2.chim.fastq",
    "_1.same.sam",
    "_2.same.sam",
    ".bedpe",
    ".tagAlign",
)


def archive_file(source: Path, log=None) -> str:
    archive = source.with_suffix(source.suffix + ".gz")
    run = subprocess.run if log is None else log.run
    try:
        before = source.stat()
    except FileNotFoundError:
        if not archive.exists():
            return f"source not found, skipping: {source}"
        if not archive.is_file():
            raise ValueError(f"expected regular archive: {archive}")
        run(["gzip", "-t", "--", archive], check=True)
        return f"already archived: {archive}"

    if not stat.S_ISREG(before.st_mode):
        raise ValueError(f"expected regular input: {source}")
    if before.st_size == 0:
        return f"source is empty, skipping: {source}"

    with TemporaryDirectory(dir=source.parent, prefix=".mango-stage6-") as temporary:
        staged = Path(temporary) / archive.name
        with staged.open("wb") as output:
            run(["gzip", "-c", "--", source], stdout=output, check=True)
        run(["gzip", "-t", "--", staged], check=True)
        if log is not None:
            log.operation = f"publish archive {archive}"
        current = source.stat()
        if (
            not os.path.samestat(before, current)
            or before.st_size != current.st_size
            or before.st_mtime_ns != current.st_mtime_ns
            or before.st_ctime_ns != current.st_ctime_ns
        ):
            raise ValueError(f"input changed during compression: {source}")
        staged.replace(archive)
        if log is not None:
            log.written.append(archive)
            log.operation = f"remove source {source}"
        source.unlink()
        if log is not None:
            log.removed.append(source)
    return f"archived and removed source: {archive}"


def archive_intermediates(sources, log):
    failures = []
    for path in sources:
        source = path.with_suffix("") if path.suffix == ".gz" else path
        try:
            log.operation = f"archive {source}"
            status = archive_file(source, log)
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            failures.append(f"{source}: {error_message(error)}")
            log.record(
                "archive_error",
                source=source,
                operation=log.operation,
                error=error_message(error),
            )
        else:
            print(f"Stage 6 {status}")
            log.record("archive", source=source, message=status)
    log.counts.update(
        {"archives written": len(log.written), "sources removed": len(log.removed)}
    )
    if failures:
        log.operation = "archive intermediate files"
        raise ValueError("\n".join(failures))
