import os
from pathlib import Path
import subprocess
import sys
import sysconfig
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from run_history import records

CLI = Path(sysconfig.get_path("scripts")) / "mango-chiapet"
FIXTURE = Path(__file__).resolve().parent / "fixtures/end_to_end"


class EndToEndTests(unittest.TestCase):
    def test_fastq_to_de_novo_peaks_and_significant_interactions(self):
        with TemporaryDirectory(prefix="mango end to end ") as tmp:
            work = Path(tmp)
            out = work / "results"
            subprocess.run([sys.executable, FIXTURE / "generate.py", work], check=True)
            stages = [
                ("stage1", "--fastq1", "r1.fastq", "--fastq2", "r2.fastq"),
                ("stage2", "--bowtieref", "genome", "--threads", "1"),
                ("stage3",),
                (
                    "stage4",
                    "--bedtoolsgenome",
                    "genome.tsv",
                    "--gsize",
                    "100000",
                    "--MACS_shiftsize",
                    "100",
                ),
                (
                    "stage5",
                    "--bedtoolsgenome",
                    "genome.tsv",
                    "--numofbins",
                    "8",
                    "--reportallpairs",
                    "--verboseoutput",
                ),
            ]
            for stage, *args in stages:
                result = subprocess.run(
                    [CLI, stage, "--outdir", out, "--prefix", "e2e", *args],
                    cwd=work,
                    env={**os.environ, "LC_ALL": "C"},
                    text=True,
                    capture_output=True,
                )
                self.assertEqual(
                    result.returncode, 0, f"{stage}\n{result.stdout}\n{result.stderr}"
                )

            log = out / "e2e.mango.log"
            self.assertEqual(
                [r["stage"] for r in records(log, "start")],
                [stage[0] for stage in stages],
            )
            for row in records(log, "end"):
                self.assertEqual(row["status"], "success")
                self.assertTrue(row["written"])
                self.assertTrue(row["counts"])
            tools = records(log, "tool")
            self.assertEqual(
                {r["program"] for r in tools}, {"sort", "macs2", "bedtools", "bowtie"}
            )
            self.assertTrue(all(r["version"] for r in tools))
            self.assertEqual(
                [r["resolved"] for r in records(log, "quality_encoding")],
                ["phred33", "phred33"],
            )
            subprocess.run(
                ["sha256sum", "--check", "--quiet", FIXTURE / "outputs.sha256"],
                cwd=out,
                check=True,
            )
            expected = FIXTURE / "expected"
            self.assertEqual(
                (out / "e2e.stats.txt").read_text(),
                "Results:\n" + (expected / "counts.txt").read_text(),
            )
            for name in ("e2e.PET.distances.pdf", "e2e.distance.pdf", "e2e.models.pdf"):
                self.assertTrue((out / name).read_bytes().startswith(b"%PDF-"), name)
            for name in ("e2e.interactions.all.mango", "e2e.interactions.fdr.mango"):
                with self.subTest(table=name):
                    actual = (out / name).read_text().splitlines()
                    reference = (expected / name).read_text().splitlines()
                    self.assertEqual(actual[0], reference[0])
                    for line, target in zip(actual[1:], reference[1:], strict=True):
                        row, ref = line.split("\t"), target.split("\t")
                        self.assertEqual(row[:11], ref[:11])
                        values, wanted = (
                            np.array(row[11:], float),
                            np.array(ref[11:], float),
                        )
                        np.testing.assert_allclose(values, wanted, rtol=1e-8, atol=0)
                        tiny = (wanted > 0) & (wanted < 1e-12)
                        np.testing.assert_allclose(
                            np.log10(values[tiny]),
                            np.log10(wanted[tiny]),
                            rtol=0,
                            atol=1e-8,
                        )
