"""Generate and verify the paired FASTQ and build their synthetic reference index."""

from pathlib import Path
import random
import subprocess
import sys


def generate(work: Path) -> None:
    template = Path(__file__).resolve().parents[1] / "stage5" / "inputs"
    sequence = "".join(random.Random(17).choices("ACGT", k=100_000))
    (work / "genome.fa").write_text(f">chr1\n{sequence}\n")
    (work / "genome.tsv").write_text(f"chr1\t{len(sequence)}\n")

    # The existing Stage 5 PETs supply the long-range links and cutoff controls.
    pairs = []
    for line in (template / "model.rmdup.bedpe").read_text().splitlines():
        row = line.split("\t")
        pairs.append((int(row[1]), row[8], int(row[4]), row[9]))

    # Concentrate additional short-range PETs at each anchor for MACS2 to call.
    for i, line in enumerate(
        (template / "model_peaks.slopPeak").read_text().splitlines()
    ):
        start = int(line.split("\t")[1])
        for offset in range(16 + 2 * i):
            pairs.append((start + 140 + offset, "-", start + 240 + offset, "+"))

    complement = str.maketrans("ACGT", "TGCA")
    with (work / "r1.fastq").open("w") as r1, (work / "r2.fastq").open("w") as r2:
        for i, (left, strand1, right, strand2) in enumerate(pairs, 1):
            for mate, start, strand, out in (
                (1, left, strand1, r1),
                (2, right, strand2, r2),
            ):
                read = sequence[start : start + 20]
                if strand == "-":
                    read = read.translate(complement)[::-1]
                read += "GTTGGATAAG"
                out.write(f"@SRR000.{i}/{mate}\n{read}\n+\n{'I' * len(read)}\n")

    manifest = Path(__file__).resolve().with_name("inputs.sha256")
    subprocess.run(["sha256sum", "--check", "--quiet", manifest], cwd=work, check=True)
    subprocess.run(["bowtie-build", "-q", "genome.fa", "genome"], cwd=work, check=True)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
