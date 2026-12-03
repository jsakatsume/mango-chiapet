"""Compare a legacy Mango run with the committed six-pair fixture."""

import argparse
import gzip
import hashlib
import os
from pathlib import Path
import random
import subprocess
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
        "Rscript", "--vanilla", str(driver), "--stages", "1:3", "--threads", "2",
        "--prefix", "tiny", "--bowtieref", "genome", "--fastq1", "tiny_1.fastq.gz",
    ]
    output = work / "valid"
    output.mkdir()
    subprocess.run(command + ["--fastq2", "tiny_2.fastq.gz", "--outdir", "valid"],
                   cwd=work, check=True)
    expected = FIXTURE / "expected"
    for name in ("tiny_1.same.fastq", "tiny_2.same.fastq", "tiny_1.chim.fastq",
                 "tiny_2.chim.fastq", "tiny_1.same.sam", "tiny_2.same.sam",
                 "tiny.bedpe", "tiny.rmdup.bedpe"):
        if (output / name).read_bytes() != (expected / name).read_bytes():
            raise ValueError(f"Legacy output differs: {name}")
    counts = (output / "tiny.stats.txt").read_text().split("Results:\n", 1)[1].strip()
    if sorted(counts.splitlines()) != sorted((expected / "counts.txt").read_text().strip().splitlines()):
        raise ValueError(f"Legacy PET counts differ:\n{counts}")

    broken = inputs["tiny_2.fastq"].replace(b"@SRR000.2/2\n", b"@OTHER.2/2\n", 1)
    (work / "broken.fastq.gz").write_bytes(gzip.compress(broken, mtime=0))
    invalid = work / "invalid"
    invalid.mkdir()
    failure = subprocess.run(command + ["--fastq2", "broken.fastq.gz", "--outdir", "invalid"],
                             cwd=work, capture_output=True, text=True)
    if failure.returncode != 1 or "read-pair ID mismatch at PET 2" not in failure.stderr:
        raise ValueError(f"Unexpected failure result ({failure.returncode}): {failure.stderr}")
    if any(invalid.glob("*.sam")):
        raise ValueError("Stage 2 produced SAM after the Stage 1 error")


def check_macs2(work: Path) -> None:
    tags = work / "peak.bed"
    with tags.open("w") as out:
        for offset in range(40):
            for start, strand in ((5000 + offset, "+"), (5100 + offset, "-")):
                print("chr1", start, start + 20, ".", 0, strand, sep="\t", file=out)
    subprocess.run(["macs2", "callpeak", "-t", tags.name, "-f", "BED", "-g", "20000",
                    "-n", "peak", "--nomodel", "--extsize", "100"], cwd=work, check=True)
    rows = (work / "peak_peaks.narrowPeak").read_text().splitlines()
    for row in rows:
        chrom, start, end, *_ = row.split("\t")
        if chrom == "chr1" and int(start) <= 5100 < int(end):
            return
    raise ValueError("MACS2 did not call the synthetic peak at chr1:5100")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", nargs="?", type=Path, default=Path("/opt/mango/src/mango_SRA.R"))
    driver = parser.parse_args().driver.resolve(strict=True)
    os.environ["LC_ALL"] = "C"
    with tempfile.TemporaryDirectory(prefix="mango-reference-") as tmp:
        check_mango(driver, Path(tmp))
        check_macs2(Path(tmp))
    print("Mango Stage 1–3 outputs, invalid read ID and MACS2 peak verified.")
