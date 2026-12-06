import gzip
from hashlib import sha256
from pathlib import Path
import subprocess
import sysconfig
from tempfile import TemporaryDirectory
import unittest

from run_history import analysis_files, records


PROJECT = Path(__file__).resolve().parents[1]
TINY = PROJECT / "tests/fixtures/tiny"
ENCODE = PROJECT / "data/local/ENCSR404FPI/rep1-stage1-10000"
CLI = Path(sysconfig.get_path("scripts")) / "mango-chiapet"


class Stage1Tests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.output = self.work / "out"

    def stage1(self, *args, check=True):
        return subprocess.run(
            [CLI, "stage1", "--outdir", self.output, *args],
            capture_output=True,
            text=True,
            check=check,
        )

    def test_line_endings_and_sorted_gzip_replicates(self):
        r1, r2 = (TINY / f"tiny_{mate}.fastq" for mate in (1, 2))
        modes = [("--fastq1", r1, "--fastq2", r2)]
        for suffix in (".fastq", ".fastq.gz"):
            crlf = [self.work / f"crlf_{mate}{suffix}" for mate in (1, 2)]
            for path, source in zip(crlf, (r1, r2)):
                data = source.read_bytes().replace(b"\n", b"\r\n")
                path.write_bytes(gzip.compress(data) if path.suffix == ".gz" else data)
            modes.append(("--fastq1", crlf[0], "--fastq2", crlf[1]))
        for suffix in ("_", "_R"):
            lanes = self.work / suffix
            lanes.mkdir()
            for mate, source in enumerate((r1, r2), 1):
                lines = source.read_bytes().splitlines(keepends=True)
                # Create in reverse order. Split the first replicate across gzip members.
                (lanes / f"b{suffix}{mate}.fastq.gz").write_bytes(
                    gzip.compress(b"".join(lines[12:]))
                )
                (lanes / f"a{suffix}{mate}.fastq.gz").write_bytes(
                    gzip.compress(b"".join(lines[:4]))
                    + gzip.compress(b"".join(lines[4:12]))
                )
            modes.append(("--fastqdir", lanes))
        expected_counts = (
            "ambigious PETs : 1\nchimeric PETs : 1\nsame PETs : 4\ntotal PETs : 6\n"
        )
        for args in modes:
            with self.subTest(args=args):
                result = self.stage1("--prefix", "tiny", *args)
                self.assertEqual(result.stdout, expected_counts)
                self.assertEqual(
                    (self.output / "tiny.stats.txt").read_text(),
                    "Results:\n" + expected_counts,
                )
                for expected in (TINY / "expected").glob("*.fastq"):
                    self.assertEqual(
                        (self.output / expected.name).read_bytes(),
                        expected.read_bytes(),
                    )

    def test_linkers_and_length_boundaries(self):
        reads = [
            ("TTAAA", "GGGCCC"),
            ("TTAAA", "GGGAAA"),
            ("TAAA", "GGGAAA"),
            ("TTTTAAA", "GGGAAA"),
            ("TTAAA", "GG"),
            ("TT", "GG"),
            ("TTAAACCC", "GGGAAA"),
            ("TTCCC", "GGGCCC"),
            ("TTAAA", "GGGAAAGGGAAA"),
            ("TT", "GGGAAA"),
        ]

        def record(index, mate, length=None):
            seq = reads[index][mate - 1]
            quality = "ABCDEFGHIJKLM"[: len(seq)]
            return (
                f"@pair_{index}/{mate}#index {mate}:N:0:x\n{seq[:length]}\n"
                f"+original\n{quality[:length]}\n"
            )

        paths = [self.work / "r1", self.work / "r2"]
        for mate, path in enumerate(paths, 1):
            path.write_text("".join(record(i, mate) for i in range(len(reads))))
        cases = [
            ([], (5, 1, 4), [1, 7, 8], [0]),
            (["--keepempty"], (7, 1, 2), [1, 4, 7, 8, 9], [0]),
            (["--singlelinker", "TRUE"], (5, 0, 5), [1, 6, 8], []),
            (["--singlelinker", "--keepempty", "TRUE"], (8, 0, 2), [1, 4, 6, 8, 9], []),
        ]
        for flags, (same, chim, ambi), same_ids, chim_ids in cases:
            with self.subTest(flags=flags):
                result = self.stage1(
                    "--fastq1",
                    paths[0],
                    "--fastq2",
                    paths[1],
                    "--linkerA",
                    "AAA",
                    "--linkerB",
                    "CCC",
                    "--minlength",
                    "2",
                    "--maxlength",
                    "3",
                    *flags,
                )
                self.assertEqual(
                    result.stdout,
                    f"ambigious PETs : {ambi}\nchimeric PETs : {chim}\n"
                    f"same PETs : {same}\ntotal PETs : 10\n",
                )
                for kind, ids in (("same", same_ids), ("chim", chim_ids)):
                    for mate in (1, 2):
                        expected = "".join(
                            record(i, mate, 2 if mate == 1 or i == 4 else 3)
                            for i in ids
                        )
                        self.assertEqual(
                            (self.output / f"mango_{mate}.{kind}.fastq").read_text(),
                            expected,
                        )

    def test_bad_inputs_preserve_previous_outputs(self):
        left, right = ((TINY / f"tiny_{mate}.fastq").read_bytes() for mate in (1, 2))
        one, two = self.work / "r1.fastq", self.work / "r2.fastq.gz"
        args = ("--fastq1", one, "--fastq2", two)
        one.write_bytes(left)
        two.write_bytes(gzip.compress(right))
        self.stage1(*args)
        log = self.output / "mango.mango.log"
        original = analysis_files(self.output.iterdir(), log)
        errors = [
            (b"", gzip.compress(right), "Empty FASTQ input"),
            (
                left,
                gzip.compress(right.replace(b"@SRR000.2", b"@other.2")),
                "ID mismatch at PET 2",
            ),
            (left, gzip.compress(right.split(b"@SRR000.6")[0]), "pair count mismatch"),
            (left.split(b"@SRR000.6")[0], gzip.compress(right), "pair count mismatch"),
            (
                left.rsplit(b"\n", 2)[0],
                gzip.compress(right),
                "Truncated FASTQ record in R1",
            ),
            (
                left,
                gzip.compress(right.rsplit(b"\n", 2)[0]),
                "Truncated FASTQ record in R2",
            ),
            (left, gzip.compress(right)[:-5], "Stage 1 failed"),
        ]
        for r1, r2, error in errors:
            with self.subTest(error=error):
                one.write_bytes(r1)
                two.write_bytes(r2)
                failure = self.stage1(*args, check=False)
                self.assertEqual(failure.returncode, 1)
                self.assertIn(error, failure.stderr)
                self.assertEqual(analysis_files(self.output.iterdir(), log), original)
                self.assertEqual(records(log, "end")[-1]["status"], "failed")

    def test_malformed_records_with_lf_and_crlf(self):
        r1, r2 = self.work / "r1.fastq", self.work / "r2.fastq.gz"
        for ending in (b"\n", b"\r\n"):
            r1.write_bytes(ending.join([b"@read/1", b"AC", b"+", b"II", b""]))
            for tail, error in (([b"I"], "Invalid"), ([], "Truncated")):
                with self.subTest(ending=ending, error=error):
                    data = ending.join([b"@read/2", b"AC", b"+", *tail, b""])
                    r2.write_bytes(gzip.compress(data))
                    failure = self.stage1("--fastq1", r1, "--fastq2", r2, check=False)
                    self.assertEqual(failure.returncode, 1)
                    self.assertIn(
                        f"{error} FASTQ record in R2 at PET 1", failure.stderr
                    )

    def test_unmatched_or_mixed_directory_inputs(self):
        args = ("--fastqdir", self.work)
        (self.work / "a_R1.fastq.gz").touch()
        (self.work / "b_R2.fastq.gz").touch()
        self.assertIn("unmatched mate", self.stage1(*args, check=False).stderr)
        (self.work / "b_R2.fastq.gz").rename(self.work / "a_R2.fastq.gz")
        for mate in (1, 2):
            (self.work / f"b_{mate}.fastq.gz").touch()
        self.assertIn("mixed FASTQ naming", self.stage1(*args, check=False).stderr)
        log = self.output / "mango.mango.log"
        self.assertEqual(list(self.output.iterdir()), [log])
        self.assertEqual(
            [r["status"] for r in records(log, "end")], ["failed", "failed"]
        )

    @unittest.skipUnless(ENCODE.is_dir(), "local ENCSR404FPI baseline unavailable")
    def test_encode_baseline(self):
        result = self.stage1(
            "--prefix",
            "rep1",
            "--fastq1",
            ENCODE / "inputs/ENCFF423AMD.fastq",
            "--fastq2",
            ENCODE / "inputs/ENCFF586HSW.fastq",
            "--linkerA",
            "CGCGATATCTTATCTGACT",
            "--linkerB",
            "AGTCAGATAAGATATCGCG",
            "--maxlength",
            "151",
        )
        stats = (self.output / "rep1.stats.txt").read_text()
        self.assertEqual(stats, "Results:\n" + result.stdout)
        for line in (
            (PROJECT / "reference/encode-rep1-stage1.sha256").read_text().splitlines()
        ):
            digest, name = line.split()
            if name.startswith("inputs/"):
                data = (ENCODE / name).read_bytes()
            elif name == "outputs/counts.txt":
                data = result.stdout.encode()
            else:
                data = (self.output / Path(name).name).read_bytes()
            self.assertEqual(sha256(data).hexdigest(), digest, name)
