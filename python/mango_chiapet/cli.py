import argparse
import fcntl
import math
import os
import subprocess
from contextlib import contextmanager
from itertools import islice
from pathlib import Path
from tempfile import TemporaryDirectory

from . import _core, candidates
from .archive import SUFFIXES, archive_intermediates
from .peaks import (
    build_tagalign,
    call_peaks,
    count_supplied_peaks,
    extend_and_merge_peaks,
)
from .run_log import run_log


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

    names = {
        p.name
        for p in args.fastqdir.iterdir()
        if not p.name.startswith(".") and p.is_file()
    }
    pairs = []
    for suffix1, suffix2 in (
        ("_1.fastq.gz", "_2.fastq.gz"),
        ("_R1.fastq.gz", "_R2.fastq.gz"),
    ):
        left = {n.removesuffix(suffix1) for n in names if n.endswith(suffix1)}
        right = {n.removesuffix(suffix2) for n in names if n.endswith(suffix2)}
        if left != right:
            raise ValueError(f"unmatched mate filename in {args.fastqdir}")
        if left and pairs:
            raise ValueError(f"mixed FASTQ naming conventions in {args.fastqdir}")
        pairs.extend(
            (args.fastqdir / (n + suffix1), args.fastqdir / (n + suffix2))
            for n in sorted(left)
        )
    if not pairs:
        raise ValueError(f"no paired *.fastq.gz files in {args.fastqdir}")
    return pairs


def merge_result_counts(staged_stats, published_stats, counts):
    text = published_stats.read_text() if published_stats.exists() else "Results:\n"
    header, marker, body = text.partition("Results:\n")
    if not marker:
        raise ValueError(f"missing Results section in {published_stats}")
    previous, separator, footer = body.partition("\n\n")
    merged = {}
    for line in previous.splitlines():
        key, value = line.split(" : ", 1)
        merged[key] = value
    merged.update(counts)
    rows = "\n".join(f"{key} : {merged[key]}" for key in sorted(merged))
    staged_stats.write_text(
        header + marker + rows + (separator + footer if separator else "\n")
    )


@contextmanager
def locked_output_directory(outdir):
    fd = os.open(outdir, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        yield
    finally:
        os.close(fd)


def publish(files, outdir, inputs, log, *, stats=None, remove=()):
    log.operation = "publish outputs"
    with locked_output_directory(outdir):
        input_paths = set()
        for path, previous in inputs.items():
            current = path.stat()
            if (
                not os.path.samestat(previous, current)
                or previous.st_mtime_ns != current.st_mtime_ns
            ):
                raise ValueError(f"input changed during processing: {path}")
            input_paths.add(path.resolve())
        backups = {}
        replaced = []
        staged_files = list(files)
        if stats is not None:
            staged_stats, published_stats, counts = stats
            staged_files.append((staged_stats, published_stats))
        files = [
            *staged_files,
            *((None, path) for path in remove if os.path.lexists(path)),
        ]
        for source, dest in files:
            if dest.resolve() in input_paths:
                raise ValueError(f"output would overwrite an input: {dest}")
            if dest.is_symlink() or (dest.exists() and not dest.is_file()):
                raise ValueError(f"expected regular output file: {dest}")
            if dest.exists():
                backup = staged_files[0][0].parent / f"backup-{len(backups)}"
                os.link(dest, backup)
                backups[dest] = backup
        if stats is not None:
            merge_result_counts(staged_stats, published_stats, counts)
        try:
            for source, dest in files:
                if source is None:
                    dest.unlink()
                else:
                    source.replace(dest)
                replaced.append(dest)
        except OSError:
            for dest in reversed(replaced):
                if dest in backups:
                    backups[dest].replace(dest)
                else:
                    dest.unlink()
            raise
        log.written.extend(
            dest.absolute() for source, dest in files if source is not None
        )
        log.removed.extend(dest.absolute() for source, dest in files if source is None)


def stage_inputs(args):
    outdir = args.outdir.absolute()
    if args.stage == 1:
        try:
            return [path for pair in input_pairs(args) for path in pair]
        except (OSError, ValueError):
            # Discovery failed before we could record the individual FASTQ paths.
            with run_log(
                args,
                [p for p in (args.fastqdir, args.fastq1, args.fastq2) if p is not None],
            ):
                raise
    if args.stage in (2, 3):
        extension = "fastq" if args.stage == 2 else "sam"
        return [outdir / f"{args.prefix}_{mate}.same.{extension}" for mate in (1, 2)]
    bedpe = outdir / f"{args.prefix}.rmdup.bedpe"
    if args.stage == 4:
        paths = [args.bedtoolsgenome, args.peakinput or bedpe]
        return paths if args.blacklist is None else [*paths, args.blacklist]
    if args.stage == 5:
        return [
            bedpe,
            outdir / f"{args.prefix}.tagAlign",
            outdir / f"{args.prefix}_peaks.slopPeak",
            args.bedtoolsgenome,
        ]
    if not outdir.exists():
        return []
    paths = []
    for suffix in SUFFIXES:
        source = outdir / (args.prefix + suffix)
        archive = source.with_suffix(source.suffix + ".gz")
        paths.append(archive if not source.exists() and archive.exists() else source)
    return paths


def stage1(args, paths):
    if not 0 <= args.minlength <= args.maxlength:
        raise ValueError("expected 0 <= --minlength <= --maxlength")
    if not args.linkerA or (not args.singlelinker and not args.linkerB):
        raise ValueError("expected a non-empty sequence for each enabled linker")
    pairs = list(zip(paths[::2], paths[1::2], strict=True))
    inputs = {path: path.stat() for path in paths}
    args.log.operation = "classify paired FASTQ reads"
    with TemporaryDirectory(dir=args.outdir, prefix=".mango-stage1-") as temporary:
        directory = Path(temporary)
        total, same, chim, ambi = _core.classify_and_trim_fastq(
            pairs,
            directory,
            args.linkerA,
            None if args.singlelinker else args.linkerB,
            (args.minlength, args.maxlength),
            args.keepempty,
        )
        # Preserve the spelling and order of Mango's Results section.
        counts = {
            "ambigious PETs": ambi,
            "chimeric PETs": chim,
            "same PETs": same,
            "total PETs": total,
        }
        args.log.counts.update(counts)
        summary = "".join(f"{key} : {value}\n" for key, value in counts.items())
        stats = directory / "stats.txt"
        stats.write_text("Results:\n" + summary, encoding="ascii")
        files = [
            (p, args.outdir / f"{args.prefix}_{p.name}")
            for p in sorted(directory.glob("*.fastq"))
        ]
        files.append((stats, args.outdir / f"{args.prefix}.stats.txt"))
        publish(files, args.outdir, inputs, args.log)
    print(summary, end="")


def bowtie_quality_option(path: Path, encoding: str) -> str:
    with path.open("rb") as fastq:
        first = fastq.read(1)
        if not first:
            raise ValueError(f"empty Stage 1 FASTQ: {path}")
        if first != b"@":
            raise ValueError(f"Stage 1 FASTQ does not start with '@': {path}")
        if encoding != "legacy":
            return f"--{encoding}-quals"
        # Legacy findScore examines FASTQ headers, including mate comments.
        fastq.seek(0)
        has_a = has_equals = False
        for header in islice(fastq, 0, 40_000, 4):
            if b"0" in header:
                return "--phred33-quals"
            has_a |= b"A" in header
            has_equals |= b"=" in header
    return "--solexa-quals" if has_equals and not has_a else "--phred64-quals"


def stage2(args, fastqs):
    if args.threads < 1:
        raise ValueError("--threads must be positive")
    outdir = args.outdir.absolute()
    inputs = {path: path.stat() for path in fastqs}
    args.log.operation = "determine FASTQ quality encoding"
    encodings = []
    for mate, path in enumerate(fastqs, 1):
        option = bowtie_quality_option(path, args.quality_encoding)
        encodings.append(option)
        args.log.record(
            "quality_encoding",
            mate=f"R{mate}",
            requested=args.quality_encoding,
            resolved=option.removeprefix("--").removesuffix("-quals"),
        )
    mode = ["-v", "0"] if args.shortreads else ["-n", "2", "-l", "50", "--best"]
    options = [
        "-S",
        *mode,
        "-k",
        "1",
        "--chunkmbs",
        "500",
        "--sam-nohead",
        "--mapq",
        "40",
        "-m",
        "1",
        "--threads",
        str(args.threads),
    ]
    with TemporaryDirectory(dir=outdir, prefix=".mango-stage2-") as temporary:
        files = []
        for mate, (fastq, encoding) in enumerate(
            zip(fastqs, encodings, strict=True), 1
        ):
            dest = fastq.with_suffix(".sam")
            sam = Path(temporary) / dest.name
            args.log.run(
                [args.bowtiepath, *options, encoding, "-x", args.bowtieref, fastq, sam],
                operation=f"map R{mate} with Bowtie",
                mate=f"R{mate}",
                check=True,
            )
            args.log.run(
                [
                    "sort",
                    "-t",
                    ".",
                    "-k",
                    "2",
                    "-n",
                    f"--parallel={args.threads}",
                    "-o",
                    sam,
                    sam,
                ],
                operation=f"sort R{mate} SAM",
                env={**os.environ, "LC_ALL": "C"},
                check=True,
            )
            files.append((sam, dest))
        publish(files, outdir, inputs, args.log)


def stage3(args, sams):
    from .diagnostics import plot_pet_distances

    if args.npets4dist < -1:
        raise ValueError("--npets4dist must be nonnegative or -1 for all PETs")
    outdir = args.outdir.absolute()
    inputs = {path: path.stat() for path in sams}
    with TemporaryDirectory(dir=outdir, prefix=".mango-stage3-") as temporary:
        directory = Path(temporary)
        args.log.operation = "pair SAM reads and remove duplicate PETs"
        values = _core.build_and_deduplicate_bedpe(*sams, directory)
        keys = (
            "aligned PETs",
            "duplicate PETs",
            "interchromosomal PETs",
            "intrachromosomal PETs",
            "nonduplicate PETs",
        )
        counts = dict(zip(keys, values, strict=True))
        args.log.counts.update(counts)
        files = [
            (directory / "raw.bedpe", outdir / f"{args.prefix}.bedpe"),
            (directory / "unique.bedpe", outdir / f"{args.prefix}.rmdup.bedpe"),
        ]
        pdf = directory / "PET.distances.pdf"
        dest = outdir / f"{args.prefix}.{pdf.name}"
        args.log.operation = "plot PET distances"
        plotted = plot_pet_distances(directory / "unique.bedpe", pdf, args.npets4dist)
        if plotted:
            files.append((pdf, dest))
        else:
            args.log.warning(
                "Skipping PET distance PDF: density requires at least two positive distances."
            )
        publish(
            files,
            outdir,
            inputs,
            args.log,
            remove=() if plotted else (dest,),
            stats=(
                directory / "stats.txt",
                outdir / f"{args.prefix}.stats.txt",
                counts,
            ),
        )
    for key, value in counts.items():
        print(f"{key} : {value}")


def stage4(args, paths):
    outdir = args.outdir.absolute()
    inputs = {path: path.stat() for path in paths}
    with TemporaryDirectory(dir=outdir, prefix=".mango-stage4-") as temporary:
        directory = Path(temporary)
        files = []
        peaks = args.peakinput
        if peaks is None:
            tags = directory / "reads.tagAlign"
            peaks = directory / "called.narrowPeak"
            args.log.operation = "build tagAlign from BEDPE"
            build_tagalign(paths[1], tags)
            peak_count = call_peaks(args, tags, peaks)
            files = [
                (tags, outdir / f"{args.prefix}.tagAlign"),
                (peaks, outdir / f"{args.prefix}_peaks.narrowPeak"),
            ]
        else:
            args.log.operation = "read supplied peaks"
            peak_count = count_supplied_peaks(peaks)
        if peak_count == 0:
            raise ValueError(
                "MACS2 called no peaks"
                if args.peakinput is None
                else f"no peaks in {peaks}"
            )
        slop = directory / "merged.slopPeak"
        merged_count = extend_and_merge_peaks(args, peaks, slop)
        files.append((slop, outdir / f"{args.prefix}_peaks.slopPeak"))
        counts = {"mergedpeaks": merged_count, "peaks": peak_count}
        args.log.counts.update(counts)
        publish(
            files,
            outdir,
            inputs,
            args.log,
            stats=(
                directory / "stats.txt",
                outdir / f"{args.prefix}.stats.txt",
                counts,
            ),
        )
    for key, value in counts.items():
        print(f"{key} : {value}")


def optional_path(value: str):
    return None if value == "NULL" else Path(value)


def stage5(args, paths):
    from .diagnostics import plot_distance_bias

    outdir = args.outdir.absolute()
    bedpe, tags, peaks, _ = paths
    inputs = {path: path.stat() for path in paths}
    args.log.operation = "select chromosomes"
    chromosomes = candidates.selected_chromosomes(args)
    with TemporaryDirectory(dir=outdir, prefix=".mango-stage5-") as temporary:
        directory = Path(temporary)
        cutoff, number = candidates.prepare(
            args, bedpe, tags, peaks, directory, chromosomes
        )
        args.log.counts["putative interactions"] = number
        args.log.record(
            "self_ligation_cutoff", bp=None if math.isnan(cutoff) else cutoff
        )
        files = [
            (directory / "peaks.depth", outdir / f"{peaks.name}.depth"),
            (directory / "distance.txt", outdir / f"{args.prefix}.distance.txt"),
            (directory / "distance.pdf", outdir / f"{args.prefix}.distance.pdf"),
        ]
        stats = None
        remove = []
        if args.command in ("stage5-preprocess", "stage5-model"):
            files.append(
                (directory / "candidates.tsv", outdir / f"{args.prefix}.candidates.tsv")
            )
        if args.command == "stage5-model":
            from .background_model import fit_models, write_predictions

            args.log.operation = "fit background models"
            predictions, _, _ = fit_models(args, directory, cutoff, number, chromosomes)
            write_predictions(directory / "model-predictions.tsv", predictions)
            for path in [
                *sorted(directory.glob("*_model.*.text")),
                directory / "model-predictions.tsv",
            ]:
                files.append((path, outdir / f"{args.prefix}.{path.name}"))
        elif args.command == "stage5":
            from .interaction_scoring import score_and_write_interactions

            args.log.operation = "score interactions"
            significant = score_and_write_interactions(
                args, directory, cutoff, number, chromosomes
            )
            args.log.counts["significant interactions"] = significant
            for path in directory.glob("interactions.*.mango"):
                files.append((path, outdir / f"{args.prefix}.{path.name}"))
            if not args.reportallpairs:
                remove.append(outdir / f"{args.prefix}.interactions.all.mango")
            counts = {
                "putative interactions": number,
                "significant interactions": significant,
            }
            stats = (
                directory / "stats.txt",
                outdir / f"{args.prefix}.stats.txt",
                counts,
            )
        args.log.operation = "plot distance bias"
        plot_distance_bias(
            directory / "distance.txt", directory / "distance.pdf", cutoff, args.biascut
        )
        if args.command != "stage5-preprocess":
            pdf = directory / "models.pdf"
            dest = outdir / f"{args.prefix}.{pdf.name}"
            if pdf.exists():
                files.append((pdf, dest))
            else:
                remove.append(dest)
        publish(files, outdir, inputs, args.log, stats=stats, remove=remove)
    print(f"self-ligation cutoff = {'NA' if math.isnan(cutoff) else cutoff}")
    print(f"putative interactions : {number}")
    if args.command == "stage5":
        print(f"significant interactions : {significant}")


def stage6(args, paths):
    if not paths:
        message = f"Stage 6 source directory not found, skipping: {args.outdir}"
        print(message)
        args.log.record("skip", message=message)
        return
    with locked_output_directory(args.outdir):
        archive_intermediates(paths, args.log)


def main() -> None:
    parser = argparse.ArgumentParser(
        prog="mango-chiapet",
        description="Mango ChIA-PET analysis",
    )
    commands = parser.add_subparsers(dest="command")
    first = commands.add_parser(
        "stage1",
        help="classify paired reads and trim linkers",
        description="Read plain or gzip FASTQ with LF or CRLF line endings. "
        "Write trimmed FASTQ with LF line endings.",
    )
    inputs = first.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--fastq1", type=Path, help="R1 FASTQ or FASTQ.gz")
    inputs.add_argument(
        "--fastqdir", type=Path, help="directory of paired *_1/_2 or *_R1/_R2.fastq.gz"
    )
    first.add_argument("--fastq2", type=Path, help="R2 FASTQ or FASTQ.gz")
    first.add_argument("--linkerA", default="GTTGGATAAG")
    first.add_argument("--linkerB", default="GTTGGAATGT")
    first.add_argument(
        "--singlelinker",
        type=boolean,
        nargs="?",
        const=True,
        default=False,
        help="search only for linker A",
    )
    first.add_argument(
        "--keepempty",
        type=boolean,
        nargs="?",
        const=True,
        default=False,
        help="classify one-sided linker matches as same",
    )
    first.add_argument("--minlength", type=int, default=15)
    first.add_argument("--maxlength", type=int, default=25)
    second = commands.add_parser(
        "stage2", help="map same-linker reads with Bowtie 1 and sort SAM"
    )
    second.add_argument("--bowtieref", required=True, help="Bowtie 1 index basename")
    second.add_argument("--bowtiepath", default="bowtie", help="Bowtie 1 executable")
    second.add_argument(
        "--quality-encoding",
        choices=("phred33", "phred64", "solexa", "legacy"),
        default="phred33",
        help="FASTQ quality encoding for both mates (default: phred33). "
        "Use legacy to reproduce the per-mate FASTQ header heuristic.",
    )
    second.add_argument(
        "--shortreads",
        type=boolean,
        nargs="?",
        const=True,
        default=True,
        help="use exact alignments for short reads (default TRUE)",
    )
    second.add_argument(
        "--threads", type=int, default=1, help="threads for Bowtie and GNU sort"
    )
    third = commands.add_parser(
        "stage3",
        help="pair SAM records, write BEDPE and remove PCR duplicates",
        description="Pair records by normalised read name. Names must be unique within each SAM.",
    )
    third.add_argument(
        "--npets4dist",
        type=int,
        default=1_000_000,
        help="first N deduplicated PETs for the distance plot (-1 for all)",
    )
    fourth = commands.add_parser("stage4", help="call, extend and merge peaks")
    fifth = commands.add_parser(
        "stage5-preprocess",
        help="estimate the self-ligation cutoff and group candidate pairs",
    )
    model = commands.add_parser(
        "stage5-model",
        help="preprocess candidate pairs and fit the two background models",
    )
    score = commands.add_parser(
        "stage5", help="score peak pairs and report significant interactions"
    )
    score.add_argument(
        "--MHT",
        choices=("all", "found"),
        default="all",
        help="which peak pairs to count as tests",
    )
    score.add_argument(
        "--corrMethod",
        choices=("BH", "fdr", "BY", "bonferroni", "holm", "hochberg", "hommel", "none"),
        default="BH",
        help="multiple-testing correction (default BH)",
    )
    score.add_argument(
        "--FDR", type=float, default=0.05, help="exclusive Q-value cutoff"
    )
    score.add_argument(
        "--minPETS", type=float, default=2, help="minimum observed PET count"
    )
    score.add_argument(
        "--reportallpairs",
        type=boolean,
        nargs="?",
        const=True,
        default=False,
        help="write the table of all scored pairs (default FALSE). With FALSE, a successful "
        "rerun removes the previous all-pairs table for this prefix",
    )
    score.add_argument(
        "--verboseoutput",
        type=boolean,
        nargs="?",
        const=True,
        default=False,
        help="write 18 columns with a header",
    )
    for command in (model, score):
        command.add_argument(
            "--numofbins",
            type=int,
            default=50,
            help="number of bins for the model (default 50)",
        )
    for command in (fourth, fifth, model, score):
        command.add_argument(
            "--bedtoolsgenome",
            type=Path,
            required=True,
            help="chromosome sizes for BEDTools",
        )
        command.add_argument(
            "--bedtoolspath",
            default="NULL",
            help="BEDTools executable (default: bedtools)",
        )
    fourth.add_argument(
        "--macs2path", default="NULL", help="MACS2 executable (default: macs2)"
    )
    fourth.add_argument(
        "--gsize", default="hs", help="effective genome size for MACS2 (default hs)"
    )
    fourth.add_argument(
        "--MACS_qvalue", default="0.05", help="MACS2 q-value cutoff (default 0.05)"
    )
    fourth.add_argument(
        "--MACS_shiftsize",
        default="NULL",
        help="fixed MACS2 extension size (default: fit model)",
    )
    fourth.add_argument(
        "--peakslop",
        type=int,
        default=500,
        help="bp to extend peaks on each side (default 500)",
    )
    fourth.add_argument(
        "--peakinput",
        type=optional_path,
        help="use supplied BED peaks with at least four columns",
    )
    fourth.add_argument(
        "--blacklist",
        type=optional_path,
        help="exclude merged intervals overlapping this BED",
    )
    for command in (fifth, model, score):
        command.epilog = (
            "Each BEDPE row is a separate PET, including rows with the same read name."
        )
        command.add_argument(
            "--extendreads",
            type=int,
            default=120,
            help="strand-aware read extension in bp",
        )
        command.add_argument(
            "--distcutrangemin",
            type=float,
            default=1000,
            help="lower PET distance for cutoff estimation",
        )
        command.add_argument(
            "--distcutrangemax",
            type=float,
            default=100000,
            help="upper PET distance for cutoff estimation",
        )
        command.add_argument(
            "--biascut", type=float, default=0.05, help="self-ligation bias threshold"
        )
        command.add_argument(
            "--maxinteractingdist",
            type=float,
            default=1000000,
            help="exclusive upper peak-pair distance",
        )
        command.add_argument(
            "--chrominclude",
            default="NULL",
            help="comma-separated reference chromosomes for candidate and background pairs, in order",
        )
        command.add_argument(
            "--chromexclude",
            default="NULL",
            help="comma-separated chromosomes to remove from the selection (warn on unmatched names)",
        )
    sixth = commands.add_parser(
        "stage6", help="gzip and verify intermediate files, then remove the originals"
    )
    for command in (first, second, third, fourth, fifth, model, score, sixth):
        command.add_argument(
            "--outdir", type=Path, default=Path("."), help="output directory"
        )
        command.add_argument(
            "--prefix",
            default="mango",
            help="output filename prefix, also used for <prefix>.mango.log",
        )
    first.set_defaults(run=stage1, stage=1)
    second.set_defaults(run=stage2, stage=2)
    third.set_defaults(run=stage3, stage=3)
    fourth.set_defaults(run=stage4, stage=4)
    fifth.set_defaults(run=stage5, stage=5)
    model.set_defaults(run=stage5, stage=5)
    score.set_defaults(run=stage5, stage=5)
    sixth.set_defaults(run=stage6, stage=6)
    args = parser.parse_args()
    if args.command is None:
        parser.print_help()
        return
    try:
        if (
            not args.prefix
            or Path(args.prefix).name != args.prefix
            or args.prefix in {".", ".."}
        ):
            raise ValueError("--prefix must be a filename")
        paths = stage_inputs(args)
        with run_log(args, paths) as args.log:
            args.run(args, paths)
    except (OSError, ValueError, OverflowError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"Stage {args.stage} failed: {error}\n")
