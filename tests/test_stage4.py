import gzip
from hashlib import sha256
from pathlib import Path
import random
import subprocess
import sysconfig
from tempfile import TemporaryDirectory
import unittest

from mango_chiapet.legacy_format import format_number
from mango_chiapet.peaks import build_tagalign
from run_history import analysis_files, records


CLI = Path(sysconfig.get_path("scripts")) / "mango-chiapet"


class Stage4Tests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory(prefix="mango stage4 ")
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.out = self.work / "output"
        self.log = self.out / "tiny.mango.log"
        self.genome = self.work / "genome.tsv"
        self.genome.write_text("chr1\t20000\n")
        self.supplied = self.work / "supplied peaks.bed"
        self.supplied.write_text(
            "chr1\t11000\t11045\tp3\nchr1\t300\t320\tp2\nchr1\t200\t220\tp1\n"
        )

    def stage(self, number, *args, check=True):
        return subprocess.run(
            [CLI, f"stage{number}", "--outdir", self.out, "--prefix", "tiny", *args],
            capture_output=True,
            text=True,
            check=check,
        )

    def stage4(self, *args, check=True):
        return self.stage(4, "--bedtoolsgenome", self.genome, *args, check=check)

    def test_stage1_through_stage4_match_legacy(self):
        sequence = "".join(random.Random(17).choices("ACGT", k=20_000))
        fasta = self.work / "chr1.fa"
        fasta.write_text(f">chr1\n{sequence}\n")
        index = self.work / "genome"
        subprocess.run(["bowtie-build", "-q", fasta, index], check=True)
        for mate, first in ((1, 5000), (2, 5100)):
            with (self.work / f"r{mate}").open("w") as output:
                for i in range(40):
                    read = sequence[first + i : first + i + 20]
                    if mate == 1:
                        read = read.translate(str.maketrans("ACGT", "TGCA"))[::-1]
                    read += "GTTGGATAAG"
                    output.write(
                        f"@SRR000.{i + 1}/{mate}\n{read}\n+\n{'I' * len(read)}\n"
                    )
        self.stage(1, "--fastq1", self.work / "r1", "--fastq2", self.work / "r2")
        self.stage(2, "--bowtieref", index)
        self.stage(3)
        stats = self.out / "tiny.stats.txt"
        previous = stats.read_text().splitlines()[1:]
        args = ("--gsize", "20000", "--MACS_shiftsize", "100")
        for _ in range(2):
            result = self.stage4(*args)
            self.assertEqual(result.stdout, "mergedpeaks : 1\npeaks : 1\n")
            self.assertEqual(
                stats.read_text().splitlines(),
                ["Results:", *sorted(previous + result.stdout.splitlines())],
            )
            tags = (self.out / "tiny.tagAlign").read_bytes()
            self.assertEqual(len(tags.splitlines()), 80)
            self.assertEqual(
                sha256(tags).hexdigest(),
                "c0f3eea37bfacc0961e46c831a2b20a7ffad064039c4ee81232eb5a6ccb3ee8f",
            )
            self.assertEqual(
                (self.out / "tiny_peaks.narrowPeak").read_bytes(),
                b"chr1\t5003\t5156\tpeak_1\t1252\t.\t45\t128.9561\t125.24354\t76\n",
            )
            self.assertEqual(
                (self.out / "tiny_peaks.slopPeak").read_bytes(),
                b"chr1\t4503\t5656\tspeak_1\n",
            )

        before = analysis_files(self.out.iterdir(), self.log)
        for tool in ("--bedtoolspath", "--macs2path"):
            self.assertEqual(
                self.stage4(*args, tool, self.work / "missing", check=False).returncode,
                1,
            )
            self.assertEqual(analysis_files(self.out.iterdir(), self.log), before)
            self.assertEqual(records(self.log, "end")[-1]["status"], "failed")

    def test_tagalign_skips_each_unmapped_end_and_reverses_strands(self):
        bedpe = self.work / "pets.bedpe"
        tags = self.work / "pets.tagAlign"
        bedpe.write_text(
            "*\t-1\t5\tchr9\t4\t10\tone\t.\t+\t-\nchr1\t0\t7\t*\t-1\t1\ttwo\t.\t+\t+\n"
        )
        build_tagalign(bedpe, tags)
        self.assertEqual(
            tags.read_bytes(), b"chr9\t4\t10\tone\t0\t+\nchr1\t0\t7\ttwo\t0\t-\n"
        )

    def test_narrowpeak_score_format_matches_r_write_table(self):
        fields = (
            "-0.00000",
            "0.00010",
            "0.00012",
            "100000.00000",
            "123.45000",
            "inf",
            "nan",
        )
        self.assertEqual(
            [format_number(field) for field in fields],
            ["0", "1e-04", "0.00012", "1e+05", "123.45", "Inf", "NA"],
        )

    def test_macs2_fits_fragment_length(self):
        self.out.mkdir()
        self.genome.write_text("chr1\t2400000\n")
        with (self.out / "tiny.rmdup.bedpe").open("w") as bedpe:
            for cluster in range(180):
                for offset in range(20):
                    left = 2000 + cluster * 10_000 + offset
                    right = left + 150
                    print(
                        "chr1",
                        left,
                        left + 20,
                        "chr1",
                        right,
                        right + 20,
                        f"pair_{cluster}_{offset}",
                        ".",
                        "-",
                        "+",
                        sep="\t",
                        file=bedpe,
                    )
        result = self.stage4(
            "--gsize", "2400000", "--MACS_qvalue", "0.01", "--peakslop", "100"
        )
        self.assertEqual(result.stdout, "mergedpeaks : 180\npeaks : 180\n")
        for suffix, digest in (
            (
                "narrowPeak",
                "4906de02dd1c244a32184468bea3569c0850f4c301fda21580476bb0d69d5535",
            ),
            (
                "slopPeak",
                "f0f19e9e3802760b302de0abc8358f232beccdbe7c94f66f40766ffd135225bb",
            ),
        ):
            self.assertEqual(
                sha256((self.out / f"tiny_peaks.{suffix}").read_bytes()).hexdigest(),
                digest,
            )

    def test_supplied_peaks_then_blacklist_after_merge(self):
        args = ("--peakinput", self.supplied, "--macs2path", self.work / "missing")
        result = self.stage4(*args)
        self.assertEqual(result.stdout, "mergedpeaks : 2\npeaks : 3\n")
        slop = self.out / "tiny_peaks.slopPeak"
        self.assertEqual(
            slop.read_bytes(), b"chr1\t0\t820\tspeak_1\nchr1\t10500\t11545\tspeak_2\n"
        )
        self.assertEqual(
            {p.name for p in self.out.iterdir()},
            {slop.name, "tiny.stats.txt", self.log.name},
        )
        self.assertEqual(
            [r["program"] for r in records(self.log, "tool")], ["bedtools"]
        )
        tags = self.out / "tiny.tagAlign"
        tags.write_text("existing Stage 5 input\n")
        blacklist = self.work / "blacklist.bed"
        blacklist.write_text("chr1\t0\t1\n")
        compressed = self.work / "supplied.bed.gz"
        compressed.write_bytes(
            gzip.compress(b"#chrom\tstart\tend\tname\n" + self.supplied.read_bytes())
        )
        result = self.stage4("--peakinput", compressed, "--blacklist", blacklist)
        self.assertEqual(result.stdout, "mergedpeaks : 1\npeaks : 4\n")
        self.assertEqual(slop.read_bytes(), b"chr1\t10500\t11545\tspeak_1\n")
        self.assertEqual(tags.read_text(), "existing Stage 5 input\n")
        self.assertEqual(
            (self.out / "tiny.stats.txt").read_text(), "Results:\n" + result.stdout
        )

    def test_empty_results_and_failed_bedtools_preserve_outputs(self):
        args = ("--peakinput", self.supplied)
        self.stage4(*args)
        before = analysis_files(self.out.iterdir(), self.log)
        blacklist = self.work / "blacklist.bed"
        blacklist.write_text("chr1\t0\t20000\n")
        self.assertIn(
            "no peak intervals",
            self.stage4(*args, "--blacklist", blacklist, check=False).stderr,
        )
        for data in ("chrUnknown\t200\t220\tp1\n", "", "chr1\t200\t220\n"):
            self.supplied.write_text(data)
            result = self.stage4(*args, check=False)
            self.assertEqual(result.returncode, 1)
            self.assertIn("Stage 4 failed", result.stderr)
            self.assertEqual(analysis_files(self.out.iterdir(), self.log), before)
            self.assertEqual(records(self.log, "end")[-1]["status"], "failed")

    def test_macs2_calls_no_peaks(self):
        self.out.mkdir()
        fixture = (
            Path(__file__).resolve().parent / "fixtures/tiny/expected/tiny.rmdup.bedpe"
        )
        (self.out / fixture.name).write_bytes(fixture.read_bytes())
        result = self.stage4("--gsize", "20000", "--MACS_shiftsize", "100", check=False)
        self.assertEqual(result.returncode, 1)
        self.assertIn("MACS2 called no peaks", result.stderr)
        self.assertEqual(
            {p.name for p in self.out.iterdir()}, {fixture.name, self.log.name}
        )
        self.assertIn("MACS2 called no peaks", records(self.log, "end")[-1]["error"])

    def test_log_cannot_append_to_input(self):
        self.out.mkdir()
        self.log.hardlink_to(self.supplied)
        original = self.supplied.read_bytes()
        result = self.stage4("--peakinput", self.supplied, check=False)
        self.assertEqual(result.returncode, 1)
        self.assertIn("log would overwrite an input", result.stderr)
        self.assertEqual(self.supplied.read_bytes(), original)
