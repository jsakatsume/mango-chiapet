"""Compare legacy Mango outputs with the committed reference fixtures."""

import argparse
import gzip
import hashlib
import math
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile


FIXTURE = Path(__file__).resolve().parents[1] / "tests" / "fixtures" / "tiny"


def check_mango(driver: Path, work: Path) -> None:
    sequence = "".join(random.Random(17).choices("ACGT", k=20_000))
    inputs = {"genome.fa": f">chr1\n{sequence}\n".encode()}
    for mate in ("tiny_1.fastq", "tiny_2.fastq"):
        inputs[mate] = (FIXTURE / mate).read_bytes()
        (work / (mate + ".gz")).write_bytes(gzip.compress(inputs[mate], mtime=0))
    for line in (FIXTURE / "inputs.sha256").read_text().splitlines():
        digest, name = line.split()
        if hashlib.sha256(inputs[name]).hexdigest() != digest:
            raise ValueError(f"Fixture checksum mismatch: {name}")
    (work / "genome.fa").write_bytes(inputs["genome.fa"])
    subprocess.run(["bowtie-build", "-q", "genome.fa", "genome"], cwd=work, check=True)

    command = [
        "Rscript",
        "--vanilla",
        str(driver),
        "--stages",
        "1:3",
        "--threads",
        "2",
        "--prefix",
        "tiny",
        "--bowtieref",
        "genome",
        "--fastq1",
        "tiny_1.fastq.gz",
    ]
    output = work / "valid"
    output.mkdir()
    subprocess.run(
        command + ["--fastq2", "tiny_2.fastq.gz", "--outdir", "valid"],
        cwd=work,
        check=True,
    )
    expected = FIXTURE / "expected"
    for name in (
        "tiny_1.same.fastq",
        "tiny_2.same.fastq",
        "tiny_1.chim.fastq",
        "tiny_2.chim.fastq",
        "tiny_1.same.sam",
        "tiny_2.same.sam",
        "tiny.bedpe",
        "tiny.rmdup.bedpe",
    ):
        if (output / name).read_bytes() != (expected / name).read_bytes():
            raise ValueError(f"Legacy output differs: {name}")
    counts = (output / "tiny.stats.txt").read_text().split("Results:\n", 1)[1].strip()
    if sorted(counts.splitlines()) != sorted(
        (expected / "counts.txt").read_text().strip().splitlines()
    ):
        raise ValueError(f"Legacy PET counts differ:\n{counts}")

    broken = inputs["tiny_2.fastq"].replace(b"@SRR000.2/2\n", b"@OTHER.2/2\n", 1)
    (work / "broken.fastq.gz").write_bytes(gzip.compress(broken, mtime=0))
    invalid = work / "invalid"
    invalid.mkdir()
    failure = subprocess.run(
        command + ["--fastq2", "broken.fastq.gz", "--outdir", "invalid"],
        cwd=work,
        capture_output=True,
        text=True,
    )
    if (
        failure.returncode != 1
        or "read-pair ID mismatch at PET 2" not in failure.stderr
    ):
        raise ValueError(
            f"Unexpected failure result ({failure.returncode}): {failure.stderr}"
        )
    if any(invalid.glob("*.sam")):
        raise ValueError("Stage 2 produced SAM after the Stage 1 error")


def check_macs2(work: Path) -> None:
    tags = work / "peak.bed"
    with tags.open("w") as out:
        for offset in range(40):
            for start, strand in ((5000 + offset, "+"), (5100 + offset, "-")):
                print("chr1", start, start + 20, ".", 0, strand, sep="\t", file=out)
    subprocess.run(
        [
            "macs2",
            "callpeak",
            "-t",
            tags.name,
            "-f",
            "BED",
            "-g",
            "20000",
            "-n",
            "peak",
            "--nomodel",
            "--extsize",
            "100",
        ],
        cwd=work,
        check=True,
    )
    rows = (work / "peak_peaks.narrowPeak").read_text().splitlines()
    for row in rows:
        chrom, start, end, *_ = row.split("\t")
        if chrom == "chr1" and int(start) <= 5100 < int(end):
            return
    raise ValueError("MACS2 did not call the synthetic peak at chr1:5100")


def check_stage5_table(
    actual: Path, expected: Path, float_columns: tuple[int, ...]
) -> None:
    rows = actual.read_text().splitlines()
    reference = expected.read_text().splitlines()
    if len(rows) != len(reference):
        raise ValueError(
            f"{actual.name}: expected {len(reference)} rows, got {len(rows)}"
        )
    for line, (row, target) in enumerate(zip(rows, reference), 1):
        if row == target:
            continue
        values, targets = row.split("\t"), target.split("\t")
        if len(values) != len(targets):
            raise ValueError(
                f"{actual.name} line {line}: expected {len(targets)} columns"
            )
        for column, (value, wanted) in enumerate(zip(values, targets)):
            if value == wanted:
                continue
            if (
                line > 1
                and column in float_columns
                and wanted not in ("NA", "Inf", "-Inf")
            ):
                x, y = float(value), float(wanted)
                if 0 < y < 1e-12:
                    if x > 0 and abs(math.log10(x) - math.log10(y)) <= 1e-8:
                        continue
                elif math.isclose(x, y, rel_tol=1e-8, abs_tol=0.0):
                    continue
            raise ValueError(
                f"{actual.name} line {line}, column {column + 1}: expected {wanted}, got {value}"
            )


def check_stage5(driver: Path, work: Path) -> None:
    fixture = FIXTURE.parent / "stage5"
    for entry in (fixture / "inputs.sha256").read_text().splitlines():
        digest, name = entry.split()
        if hashlib.sha256((fixture / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Stage 5 input checksum mismatch: {name}")
    output = shutil.copytree(fixture / "inputs", work / "stage5")
    result = subprocess.run(
        [
            "Rscript",
            "--vanilla",
            str(driver),
            "--stages",
            "5",
            "--threads",
            "1",
            "--outdir",
            ".",
            "--prefix",
            "model",
            "--bedtoolsgenome",
            "genome.tsv",
            "--numofbins",
            "8",
            "--reportallpairs",
            "TRUE",
            "--verboseoutput",
            "TRUE",
        ],
        cwd=output,
        stdout=subprocess.PIPE,
        text=True,
        check=True,
    )
    if '[1] "self-ligation cutoff = 1456.3"' not in result.stdout.splitlines():
        raise ValueError(f"Unexpected Stage 5 self-ligation cutoff:\n{result.stdout}")
    counts = (
        (output / "model.stats.txt")
        .read_text()
        .split("Results:\n", 1)[1]
        .strip()
        .splitlines()
    )
    if sorted(counts) != ["putative interactions : 47", "significant interactions : 1"]:
        raise ValueError(f"Unexpected Stage 5 interaction counts: {counts}")

    tables = {
        "model_peaks.slopPeak.depth": (),
        "model.distance.txt": (0, 3, 4),
        "model.interactions.all.mango": tuple(range(11, 18)),
        "model.interactions.fdr.mango": tuple(range(11, 18)),
    }
    for axis in ("distance", "depth"):
        for population in ("IAB", "combo"):
            for fit in (1, 2):
                tables[f"model.{axis}_{population}_model.{fit}.text"] = (0, 2)
    for name, float_columns in tables.items():
        check_stage5_table(output / name, fixture / "expected" / name, float_columns)


def check_end_to_end(driver: Path, work: Path) -> None:
    fixture = FIXTURE.parent / "end_to_end"
    inputs = work / "end-to-end"
    output = inputs / "results"
    output.mkdir(parents=True)
    subprocess.run([sys.executable, fixture / "generate.py", inputs], check=True)
    subprocess.run(
        [
            "Rscript",
            "--vanilla",
            driver,
            "--stages",
            "1:5",
            "--threads",
            "1",
            "--outdir",
            "results",
            "--prefix",
            "e2e",
            "--fastq1",
            "r1.fastq",
            "--fastq2",
            "r2.fastq",
            "--bowtieref",
            "genome",
            "--bedtoolsgenome",
            "genome.tsv",
            "--gsize",
            "100000",
            "--MACS_shiftsize",
            "100",
            "--numofbins",
            "8",
            "--reportallpairs",
            "TRUE",
            "--verboseoutput",
            "TRUE",
        ],
        cwd=inputs,
        check=True,
    )
    subprocess.run(
        ["sha256sum", "--check", "--quiet", fixture / "outputs.sha256"],
        cwd=output,
        check=True,
    )
    expected = fixture / "expected"
    counts = (output / "e2e.stats.txt").read_text().split("Results:\n", 1)[1]
    if counts != (expected / "counts.txt").read_text():
        raise ValueError(f"Unexpected end-to-end counts:\n{counts}")
    for name in ("e2e.interactions.all.mango", "e2e.interactions.fdr.mango"):
        check_stage5_table(output / name, expected / name, tuple(range(11, 18)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "driver", nargs="?", type=Path, default=Path("/opt/mango/src/mango_SRA.R")
    )
    driver = parser.parse_args().driver.resolve(strict=True)
    os.environ["LC_ALL"] = "C"
    with tempfile.TemporaryDirectory(prefix="mango-reference-") as tmp:
        check_mango(driver, Path(tmp))
        check_macs2(Path(tmp))
        check_stage5(driver, Path(tmp))
        check_end_to_end(driver, Path(tmp))
    print(
        "Mango reference checks passed, including de novo peaks and significant interactions from FASTQ."
    )
