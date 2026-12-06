from itertools import product
import os
from pathlib import Path
import random
import shutil
import subprocess
import sysconfig
from tempfile import TemporaryDirectory
import unittest

from mango_chiapet.cli import bowtie_quality_option
from run_history import records


TINY = Path(__file__).resolve().parent / "fixtures/tiny"
CLI = Path(sysconfig.get_path("scripts")) / "mango-chiapet"


class Stage2Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.index = Path(tmp.name) / "tiny genome"
        cls.sequence = "".join(random.Random(17).choices("ACGT", k=20_000))
        fasta = cls.index.with_suffix(".fa")
        fasta.write_text(f">chr1\n{cls.sequence}\n")
        subprocess.run(["bowtie-build", "-q", fasta, cls.index], check=True)

    def setUp(self):
        tmp = TemporaryDirectory(prefix="mango stage2 ")
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)

    def stage2(self, *args, check=True, env=None):
        return subprocess.run(
            [
                CLI,
                "stage2",
                "--outdir",
                self.out,
                "--prefix",
                "tiny",
                "--bowtieref",
                self.index,
                *args,
            ],
            capture_output=True,
            text=True,
            check=check,
            env=env,
        )

    def test_stage1_through_stage3_match_legacy(self):
        subprocess.run(
            [
                CLI,
                "stage1",
                "--outdir",
                self.out,
                "--prefix",
                "tiny",
                "--fastq1",
                TINY / "tiny_1.fastq",
                "--fastq2",
                TINY / "tiny_2.fastq",
            ],
            capture_output=True,
            check=True,
        )
        self.stage2("--quality-encoding", "legacy", "--threads", "2")
        for mate in (1, 2):
            name = f"tiny_{mate}.same.sam"
            self.assertEqual(
                (self.out / name).read_bytes(), (TINY / "expected" / name).read_bytes()
            )
        subprocess.run(
            [CLI, "stage3", "--outdir", self.out, "--prefix", "tiny"],
            capture_output=True,
            check=True,
        )
        for name in ("tiny.bedpe", "tiny.rmdup.bedpe"):
            self.assertEqual(
                (self.out / name).read_bytes(), (TINY / "expected" / name).read_bytes()
            )
        self.assertEqual(
            (self.out / "tiny.stats.txt").read_bytes(),
            b"Results:\n" + (TINY / "expected/counts.txt").read_bytes(),
        )

    def test_fixed_quality_encodings_ignore_headers(self):
        seq = self.sequence[200:260]
        # The same FASTQ quality '@' yields a distinct SAM quality for each encoding.
        encodings = ((None, "@"), ("phred33", "@"), ("phred64", "!"), ("solexa", "$"))
        for comment in ("comment", "comment0"):
            for mate in (1, 2):
                fastq = self.out / f"tiny_{mate}.same.fastq"
                fastq.write_text(
                    f"@read/{mate} {comment}\n{seq}\n+\n{'@' * len(seq)}\n"
                )

            for mode, (encoding, quality) in product(("TRUE", "FALSE"), encodings):
                with self.subTest(comment=comment, shortreads=mode, encoding=encoding):
                    args = () if encoding is None else ("--quality-encoding", encoding)
                    self.stage2("--shortreads", mode, *args)
                    for mate in (1, 2):
                        sam = (self.out / f"tiny_{mate}.same.sam").read_text()
                        self.assertEqual(
                            sam.rstrip("\n").split("\t")[10],
                            quality * len(seq),
                            f"R{mate}",
                        )

    def test_legacy_alignment_modes_encoding_per_mate_and_sort_order(self):
        ordered = ["optical", "zebra", "read.2", "read.2z", "read.12"]
        exact = self.sequence[200:260]
        mismatch = ("A" if exact[0] != "A" else "C") + exact[1:]
        reverse = exact.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        repeated = self.sequence[1657:1672]
        self.assertEqual(self.sequence.count(repeated), 2)
        for mate, comment in ((1, "="), (2, "A=")):
            reads = [
                ("read.12", exact),
                ("read.2z", exact),
                ("zebra", reverse),
                ("read.2", mismatch),
                ("optical", "N" * 60),
                ("multiple", repeated if mate == 1 else exact),
            ]
            with (self.out / f"tiny_{mate}.same.fastq").open("w") as fastq:
                for name, seq in reads:
                    fastq.write(
                        f"@{name}/{mate} {comment}\n{seq}\n+\n{'@' * len(seq)}\n"
                    )

        for mode, mapped in (("TRUE", False), ("FALSE", True)):
            with self.subTest(shortreads=mode):
                self.stage2(
                    "--quality-encoding",
                    "legacy",
                    "--shortreads",
                    mode,
                    "--threads",
                    "2",
                )
                log = self.out / "tiny.mango.log"
                quality_records = records(log, "quality_encoding")[-2:]
                self.assertEqual(
                    [
                        (r["mate"], r["requested"], r["resolved"])
                        for r in quality_records
                    ],
                    [("R1", "legacy", "solexa"), ("R2", "legacy", "phred64")],
                )
                self.assertEqual(
                    records(log, "end")[-1]["counts"]["R2 reads processed"], 6
                )
                for mate, quality in ((1, "$"), (2, "!")):
                    sam = (self.out / f"tiny_{mate}.same.sam").read_text()
                    rows = [line.split("\t") for line in sam.splitlines()]
                    # Bowtie suppresses the multi-hit R1 entirely, but reports its unique mate.
                    names = ordered if mate == 1 else ["multiple", *ordered]
                    self.assertEqual(
                        [row[0] for row in rows], [f"{name}/{mate}" for name in names]
                    )
                    self.assertEqual(rows[names.index("optical")][1], "4")
                    zebra = rows[names.index("zebra")]
                    self.assertEqual(zebra[1], "16")
                    self.assertEqual(zebra[10], quality * len(exact))
                    row = rows[names.index("read.2")]
                    expected = ["0", "chr1", "201"] if mapped else ["4", "*", "0"]
                    self.assertEqual(row[1:4], expected)

    def test_legacy_encoding_sample_boundary(self):
        fastq = self.out / "sample"
        record = b"@read\nA\n+\n0\n"
        header_zero = record.replace(b"@read", b"@read comment0")
        for final_records, expected in (
            (header_zero + record, "--phred33-quals"),
            (record + header_zero, "--phred64-quals"),
        ):
            fastq.write_bytes(record * 9_999 + final_records)
            self.assertEqual(bowtie_quality_option(fastq, "legacy"), expected)

    def test_partial_bowtie_output_preserves_both_sams(self):
        for mate in (1, 2):
            fastq = self.out / f"tiny_{mate}.same.fastq"
            shutil.copyfile(TINY / "expected" / fastq.name, fastq)
            fastq.with_suffix(".sam").write_text(f"previous mate {mate}")
        mapper = self.out / "test-bowtie"
        mapper.write_text(
            '#!/bin/sh\ncase "$*" in *tiny_2.same.fastq*)\n'
            '  bowtie -u 1 "$@" || exit $?\n'
            '  echo "R2 mapper failed" >&2\n  exit 19;;\nesac\nexec bowtie "$@"\n'
        )
        mapper.chmod(0o755)
        result = self.stage2("--bowtiepath", mapper, check=False)
        self.assertEqual(result.returncode, 1)
        end = records(self.out / "tiny.mango.log", "end")[-1]
        self.assertEqual(end["operation"], "map R2 with Bowtie")
        self.assertEqual(end["counts"]["R2 reads processed"], 1)
        self.assertIn("19", end["error"])
        self.assertIn("R2 mapper failed", end["error"])
        self.assertEqual(end["written"], [])
        for mate in (1, 2):
            sam = self.out / f"tiny_{mate}.same.sam"
            self.assertEqual(sam.read_text(), f"previous mate {mate}")

    def test_errors_preserve_both_existing_sams(self):
        for mate in (1, 2):
            (self.out / f"tiny_{mate}.same.sam").write_text(f"previous mate {mate}")
        first = self.out / "tiny_1.same.fastq"
        second = self.out / "tiny_2.same.fastq"
        shutil.copyfile(TINY / "expected" / first.name, first)
        self.assertIn(second.name, self.stage2(check=False).stderr)
        for data, error in (
            ("", "empty Stage 1 FASTQ"),
            ("invalid\n", "does not start with '@'"),
        ):
            second.write_text(data)
            for encoding in (None, "phred33", "phred64", "solexa", "legacy"):
                with self.subTest(data=data, encoding=encoding):
                    args = () if encoding is None else ("--quality-encoding", encoding)
                    result = self.stage2(*args, check=False)
                    self.assertEqual(result.returncode, 1)
                    self.assertIn(error, result.stderr)
                    for mate in (1, 2):
                        sam = self.out / f"tiny_{mate}.same.sam"
                        self.assertEqual(sam.read_text(), f"previous mate {mate}")
        shutil.copyfile(TINY / "expected" / second.name, second)
        for args in (
            ("--threads", "0"),
            ("--bowtieref", self.out / "missing-index"),
            ("--bowtiepath", self.out / "missing-bowtie"),
        ):
            with self.subTest(args=args):
                result = self.stage2(*args, check=False)
                self.assertEqual(result.returncode, 1)
                self.assertIn("Stage 2 failed", result.stderr)

        # Fail only the second sort, after the first SAM has been produced.
        sort = self.out / "sort"
        sort.write_text(
            '#!/bin/sh\ncase "$*" in --version) exit 2;; '
            '*tiny_2.same.sam*) echo "sort diagnostic for R2" >&2; exit 17;; esac\nexec /usr/bin/sort "$@"\n'
        )
        sort.chmod(0o755)
        result = self.stage2(
            check=False, env={**os.environ, "PATH": f"{self.out}:{os.environ['PATH']}"}
        )
        self.assertEqual(result.returncode, 1)
        self.assertIn("17", result.stderr)
        log = self.out / "tiny.mango.log"
        end = records(log, "end")[-1]
        self.assertIn("sort diagnostic for R2", end["error"])
        self.assertEqual(end["operation"], "sort R2 SAM")
        self.assertIsNone(records(log, "tool")[-1]["version"])
        for mate in (1, 2):
            self.assertEqual(
                (self.out / f"tiny_{mate}.same.sam").read_text(),
                f"previous mate {mate}",
            )
        self.assertEqual(list(self.out.glob(".mango-stage2-*")), [])
