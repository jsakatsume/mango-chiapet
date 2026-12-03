import argparse
import fcntl
import os
from pathlib import Path
from tempfile import TemporaryDirectory

from . import _core


def boolean(value: str) -> bool:
    if value.lower() not in {"true", "false"}:
        raise argparse.ArgumentTypeError("expected TRUE or FALSE")
    return value.lower() == "true"


def input_pairs(args):
    if args.fastqdir is None:
        if args.fastq2 is None:
            raise ValueError("--fastq1 requires --fastq2")
        return [(args.fastq1, args.fastq2)]
    if args.fastq2 is not None:
        raise ValueError("--fastq2 cannot be combined with --fastqdir")

    names = {p.name for p in args.fastqdir.iterdir() if not p.name.startswith(".") and p.is_file()}
    pairs = []
    for suffix1, suffix2 in (("_1.fastq.gz", "_2.fastq.gz"), ("_R1.fastq.gz", "_R2.fastq.gz")):
        left = {n.removesuffix(suffix1) for n in names if n.endswith(suffix1)}
        right = {n.removesuffix(suffix2) for n in names if n.endswith(suffix2)}
        if left != right:
            raise ValueError(f"unmatched mate filename in {args.fastqdir}")
        if left and pairs:
            raise ValueError(f"mixed FASTQ naming conventions in {args.fastqdir}")
        pairs.extend((args.fastqdir / (n + suffix1), args.fastqdir / (n + suffix2)) for n in sorted(left))
    if not pairs:
        raise ValueError(f"no paired *.fastq.gz files in {args.fastqdir}")
    return pairs


def publish(files, outdir, inputs):
    # Serialize publication by cooperating CLI processes. Keep old files until
    # the complete set, including the counts, has been installed successfully.
    fd = os.open(outdir, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        backups = {}
        replaced = []
        for source, dest in files:
            if dest.resolve() in inputs:
                raise ValueError(f"output would overwrite an input: {dest}")
            if dest.is_symlink() or (dest.exists() and not dest.is_file()):
                raise ValueError(f"expected regular output file: {dest}")
            if dest.exists():
                backup = source.with_suffix(".backup")
                os.link(dest, backup)
                backups[dest] = backup
        try:
            for source, dest in files:
                source.replace(dest)
                replaced.append(dest)
        except OSError:
            for dest in reversed(replaced):
                if dest in backups:
                    backups[dest].replace(dest)
                else:
                    dest.unlink()
            raise
    finally:
        os.close(fd)


def stage1(args):
    if not args.prefix or Path(args.prefix).name != args.prefix or args.prefix in {".", ".."}:
        raise ValueError("--prefix must be a filename")
    if not 0 <= args.minlength <= args.maxlength:
        raise ValueError("expected 0 <= --minlength <= --maxlength")
    if not args.linkerA or (not args.singlelinker and not args.linkerB):
        raise ValueError("expected a non-empty sequence for each enabled linker")
    pairs = input_pairs(args)
    inputs = {path.resolve(strict=True) for pair in pairs for path in pair}
    args.outdir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.outdir, prefix=".mango-stage1-") as temporary:
        directory = Path(temporary)
        total, same, chim, ambi = _core.parse_fastq(
            pairs, directory, args.linkerA, None if args.singlelinker else args.linkerB,
            (args.minlength, args.maxlength), args.keepempty,
        )
        # Preserve the spelling and order of Mango's Results section.
        counts = (f"ambigious PETs : {ambi}\nchimeric PETs : {chim}\n"
                  f"same PETs : {same}\ntotal PETs : {total}\n")
        stats = directory / "stats.txt"
        stats.write_text("Results:\n" + counts, encoding="ascii")
        files = [(p, args.outdir / f"{args.prefix}_{p.name}") for p in sorted(directory.glob("*.fastq"))]
        files.append((stats, args.outdir / f"{args.prefix}.stats.txt"))
        publish(files, args.outdir, inputs)
    print(counts, end="")


def main() -> None:
    parser = argparse.ArgumentParser(
        prog="mango-chiapet",
        description="Mango ChIA-PET analysis",
    )
    commands = parser.add_subparsers(dest="command")
    first = commands.add_parser("stage1", help="classify paired reads and trim linkers")
    inputs = first.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--fastq1", type=Path, help="R1 FASTQ or FASTQ.gz")
    inputs.add_argument("--fastqdir", type=Path, help="directory of paired *_1/_2 or *_R1/_R2.fastq.gz")
    first.add_argument("--fastq2", type=Path, help="R2 FASTQ or FASTQ.gz")
    first.add_argument("--outdir", type=Path, default=Path("."), help="output directory")
    first.add_argument("--prefix", default="mango", help="output filename prefix")
    first.add_argument("--linkerA", default="GTTGGATAAG")
    first.add_argument("--linkerB", default="GTTGGAATGT")
    first.add_argument("--singlelinker", type=boolean, nargs="?", const=True, default=False,
                       help="search only for linker A")
    first.add_argument("--keepempty", type=boolean, nargs="?", const=True, default=False,
                       help="classify one-sided linker matches as same")
    first.add_argument("--minlength", type=int, default=15)
    first.add_argument("--maxlength", type=int, default=25)
    args = parser.parse_args()
    if args.command is None:
        parser.print_help()
        return
    try:
        stage1(args)
    except (OSError, ValueError, OverflowError) as error:
        parser.exit(1, f"Stage 1 failed: {error}\n")
