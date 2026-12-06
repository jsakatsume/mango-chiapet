import gzip
from pathlib import Path

from . import legacy_format


def build_tagalign(bedpe: Path, tags: Path):
    with bedpe.open("rb") as source, tags.open("wb") as output:
        for number, line in enumerate(source, 1):
            fields = line.rstrip(b"\r\n").split(b"\t")
            if len(fields) < 10:
                raise ValueError(f"{bedpe}, line {number}: expected 10 BEDPE columns")
            for start, strand in ((0, 8), (3, 9)):
                if fields[start] != b"*":
                    flipped = b"+" if fields[strand] == b"-" else b"-"
                    output.write(
                        b"\t".join(
                            (*fields[start : start + 3], fields[6], b"0", flipped)
                        )
                        + b"\n"
                    )


def call_peaks(args, tags: Path, peaks: Path) -> int:
    model = (
        []
        if args.MACS_shiftsize == "NULL"
        else ["--nomodel", "--extsize", args.MACS_shiftsize]
    )
    macs2 = "macs2" if args.macs2path == "NULL" else args.macs2path
    args.log.run(
        [
            macs2,
            "callpeak",
            "-t",
            tags,
            *model,
            "-g",
            args.gsize,
            "-f",
            "BED",
            "-n",
            "mango",
            "--outdir",
            peaks.parent,
            "-q",
            args.MACS_qvalue,
        ],
        check=True,
    )
    raw = peaks.parent / "mango_peaks.narrowPeak"
    count = 0
    with raw.open() as source, peaks.open("w") as output:
        for count, line in enumerate(source, 1):
            fields = line.rstrip("\n").split("\t")
            fields[3] = f"peak_{count}"
            fields[6:9] = [legacy_format.format_number(score) for score in fields[6:9]]
            output.write("\t".join(fields) + "\n")
    return count


def count_supplied_peaks(peaks: Path) -> int:
    # Legacy read_tsv counts nonempty rows, including BED track/header lines.
    with peaks.open("rb") as source:
        if source.peek(2).startswith(b"\x1f\x8b"):
            with gzip.GzipFile(fileobj=source) as uncompressed:
                return sum(1 for line in uncompressed if line.strip())
        return sum(1 for line in source if line.strip())


def extend_and_merge_peaks(args, peaks: Path, slop: Path) -> int:
    # Keep intermediate peak lists on disk to check every BEDTools exit code.
    bedtools = "bedtools" if args.bedtoolspath == "NULL" else args.bedtoolspath
    directory = slop.parent
    steps = [
        (
            "extended.bed",
            ["slop", "-i", peaks, "-g", args.bedtoolsgenome, "-b", str(args.peakslop)],
        ),
        ("sorted.bed", ["sort", "-i", directory / "extended.bed"]),
        (
            "merged.bed",
            ["merge", "-i", directory / "sorted.bed", "-c", "4", "-o", "collapse"],
        ),
    ]
    if args.blacklist is not None:
        steps.append(
            (
                "filtered.bed",
                [
                    "intersect",
                    "-v",
                    "-a",
                    directory / "merged.bed",
                    "-b",
                    args.blacklist,
                ],
            )
        )
    for name, command in steps:
        result = directory / name
        with result.open("wb") as output:
            args.log.run([bedtools, *command], stdout=output, check=True)

    count = 0
    with result.open("rb") as source, slop.open("wb") as output:
        for count, line in enumerate(source, 1):
            chrom, start, end, _ = line.split(b"\t", 3)
            output.write(b"\t".join((chrom, start, end, f"speak_{count}\n".encode())))
    if not count:
        raise ValueError(
            "no peak intervals remain after extension, merging and blacklist filtering"
        )
    return count
