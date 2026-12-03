import os
from pathlib import Path
import stat
import subprocess
from tempfile import TemporaryDirectory


SUFFIXES = ("_1.same.fastq", "_2.same.fastq", "_1.chim.fastq", "_2.chim.fastq",
            "_1.same.sam", "_2.same.sam", ".bedpe", ".tagAlign")


def archive_file(source: Path) -> str:
    archive = source.with_suffix(source.suffix + ".gz")
    try:
        before = source.stat()
    except FileNotFoundError:
        if not archive.exists():
            return f"source not found, skipping: {source}"
        if not archive.is_file():
            raise ValueError(f"expected regular archive: {archive}")
        subprocess.run(["gzip", "-t", "--", archive], check=True)
        return f"already archived: {archive}"

    if not stat.S_ISREG(before.st_mode):
        raise ValueError(f"expected regular input: {source}")
    if before.st_size == 0:
        return f"source is empty, skipping: {source}"

    with TemporaryDirectory(dir=source.parent, prefix=".mango-stage6-") as temporary:
        staged = Path(temporary) / archive.name
        with staged.open("wb") as output:
            subprocess.run(["gzip", "-c", "--", source], stdout=output, check=True)
        subprocess.run(["gzip", "-t", "--", staged], check=True)
        current = source.stat()
        if (not os.path.samestat(before, current) or before.st_size != current.st_size
                or before.st_mtime_ns != current.st_mtime_ns or before.st_ctime_ns != current.st_ctime_ns):
            raise ValueError(f"input changed during compression: {source}")
        staged.replace(archive)
        source.unlink()
    return f"archived and removed source: {archive}"


def archive_intermediates(outdir: Path, prefix: str):
    failures = []
    for suffix in SUFFIXES:
        source = outdir / (prefix + suffix)
        try:
            status = archive_file(source)
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            failures.append(f"{source}: {error}")
        else:
            print(f"Stage 6 {status}")
    if failures:
        raise ValueError("\n".join(failures))
