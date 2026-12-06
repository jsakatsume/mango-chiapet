import gzip
from pathlib import Path
import subprocess
import sysconfig
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from mango_chiapet.archive import archive_file
from run_history import records


CLI = Path(sysconfig.get_path("scripts")) / "mango-chiapet"
FIXTURE = Path(__file__).resolve().parent / "fixtures/tiny/expected"


class Stage6Tests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory(prefix="mango stage6 ")
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)
        self.log = self.out / "tiny.mango.log"
        self.command = [CLI, "stage6", "--outdir", self.out, "--prefix", "tiny"]

    def test_archive_all_rerun_and_resume_at_stage3(self):
        names = [
            f"tiny_{mate}.{kind}"
            for mate in (1, 2)
            for kind in ("same.fastq", "chim.fastq", "same.sam")
        ]
        files = {name: (FIXTURE / name).read_bytes() for name in [*names, "tiny.bedpe"]}
        files["tiny.tagAlign"] = b"chr1\t0\t20\tread\t0\t-\n"
        retained = {
            "tiny.rmdup.bedpe": (FIXTURE / "tiny.rmdup.bedpe").read_bytes(),
            "tiny.stats.txt": b"Results:\nsame PETs : 4\n",
            "other_1.same.fastq": b"another sample",
            "tiny_peaks.slopPeak": b"peak",
            "tiny.interactions.fdr.mango": b"interaction",
        }
        for name, data in (files | retained).items():
            (self.out / name).write_bytes(data)

        result = subprocess.run(
            self.command, check=True, capture_output=True, text=True
        )
        self.assertEqual(result.stdout.count("archived and removed source:"), 8)
        archives = {self.out / (name + ".gz"): data for name, data in files.items()}
        self.assertEqual(
            {p.name for p in self.out.iterdir()},
            {p.name for p in archives} | retained.keys() | {self.log.name},
        )
        for archive, data in archives.items():
            self.assertEqual(gzip.decompress(archive.read_bytes()), data)
        for name, data in retained.items():
            self.assertEqual((self.out / name).read_bytes(), data)
        stamps = [p.stat().st_ctime_ns for p in archives]
        result = subprocess.run(
            self.command, check=True, capture_output=True, text=True
        )
        self.assertEqual(result.stdout.count("already archived:"), 8)
        self.assertEqual([p.stat().st_ctime_ns for p in archives], stamps)

        subprocess.run(["gzip", "-dk", "--", *self.out.glob("*.sam.gz")], check=True)
        subprocess.run(
            [CLI, "stage3", "--outdir", self.out, "--prefix", "tiny"],
            check=True,
            capture_output=True,
        )
        for suffix in (".bedpe", ".rmdup.bedpe"):
            name = "tiny" + suffix
            self.assertEqual(
                (self.out / name).read_bytes(), (FIXTURE / name).read_bytes()
            )

    def test_skip_empty_validate_existing_and_finish_other_files_on_failure(self):
        (self.out / "tiny_1.same.fastq").touch()
        (self.out / "tiny_1.same.fastq.gz").write_bytes(
            b"ignored while source is empty"
        )
        bad = self.out / "tiny_2.same.fastq.gz"
        bad.write_bytes(gzip.compress(b"data")[:-2])
        empty_gz = self.out / "tiny_1.chim.fastq.gz"
        empty_gz.touch()
        source = self.out / "tiny.bedpe"
        source.write_bytes(b"new data")
        archive = self.out / "tiny.bedpe.gz"
        archive.write_bytes(gzip.compress(b"old data"))
        result = subprocess.run(self.command, capture_output=True, text=True)
        self.assertEqual(result.returncode, 1)
        self.assertIn(bad.name, result.stderr)
        self.assertIn(empty_gz.name, result.stderr)
        self.assertEqual(result.stdout.count("source is empty"), 1)
        self.assertEqual(result.stdout.count("source not found"), 4)
        self.assertEqual((self.out / "tiny_1.same.fastq").read_bytes(), b"")
        self.assertEqual(
            (self.out / "tiny_1.same.fastq.gz").read_bytes(),
            b"ignored while source is empty",
        )
        self.assertFalse(source.exists())
        self.assertEqual(gzip.decompress(archive.read_bytes()), b"new data")
        end = records(self.log, "end")[-1]
        self.assertEqual(end["status"], "failed")
        self.assertEqual(end["written"], [str(archive)])
        self.assertEqual(end["removed"], [str(source)])
        self.assertIn(str(bad), end["error"])

        for path in (bad, empty_gz):
            path.with_suffix("").write_bytes(b"recovered")
        subprocess.run(self.command, check=True, capture_output=True)
        for path in (bad, empty_gz):
            self.assertEqual(gzip.decompress(path.read_bytes()), b"recovered")

    def test_failed_validation_or_source_change_keeps_previous_archive(self):
        source = self.out / "tiny.bedpe"
        archive = self.out / "tiny.bedpe.gz"
        archive.write_bytes(gzip.compress(b"previous run"))
        previous = archive.read_bytes()
        run = subprocess.run
        for change_source in (False, True):
            with self.subTest(change_source=change_source):
                source.write_bytes(b"new run")

                def during_compression(args, **kwargs):
                    if args[1] == "-c" and not change_source:
                        kwargs["stdout"].write(b"invalid gzip")
                        return
                    run(args, **kwargs, stderr=subprocess.DEVNULL)
                    if args[1] == "-t" and change_source:
                        source.write_bytes(b"later run")

                with patch(
                    "mango_chiapet.archive.subprocess.run",
                    side_effect=during_compression,
                ):
                    with self.assertRaises(
                        ValueError if change_source else subprocess.CalledProcessError
                    ):
                        archive_file(source)
                self.assertEqual(archive.read_bytes(), previous)
                self.assertEqual(
                    source.read_bytes(), b"later run" if change_source else b"new run"
                )
                self.assertEqual(set(self.out.iterdir()), {source, archive})

    def test_retry_after_source_removal_failed(self):
        source = self.out / "tiny.bedpe"
        source.write_bytes(b"original")
        archive = self.out / "tiny.bedpe.gz"
        with patch.object(
            Path, "unlink", side_effect=PermissionError("cannot remove source")
        ):
            with self.assertRaises(PermissionError):
                archive_file(source)
        self.assertEqual(gzip.decompress(archive.read_bytes()), source.read_bytes())
        subprocess.run(self.command, check=True, capture_output=True)
        self.assertFalse(source.exists())
        self.assertEqual(gzip.decompress(archive.read_bytes()), b"original")

    def test_concurrent_cli_runs_archive_each_source_once(self):
        for name in ("tiny.bedpe", "tiny.tagAlign"):
            (self.out / name).write_bytes(name.encode())
        with subprocess.Popen(self.command, stdout=subprocess.PIPE, text=True) as first:
            second = subprocess.run(
                self.command, capture_output=True, text=True, check=True
            )
            stdout, _ = first.communicate(timeout=30)
        self.assertEqual(first.returncode, 0)
        self.assertEqual(
            (stdout + second.stdout).count("archived and removed source:"), 2
        )
        self.assertEqual((stdout + second.stdout).count("already archived:"), 2)
        for archive in self.out.glob("*.gz"):
            self.assertEqual(
                gzip.decompress(archive.read_bytes()), archive.stem.encode()
            )
        history = records(self.log)
        ids = {row["run_id"] for row in history}
        self.assertEqual(len(ids), 2)
        for run_id in ids:
            run = [row for row in history if row["run_id"] == run_id]
            self.assertEqual(run[0]["event"], "start")
            self.assertEqual(run[-1]["event"], "end")
            self.assertEqual(run[-1]["status"], "success")
            self.assertEqual(sum(row["event"] == "archive" for row in run), 8)
        self.assertEqual(
            sorted(len(row["written"]) for row in history if row["event"] == "end"),
            [0, 2],
        )

    def test_missing_directory_records_skip(self):
        out = self.out / "missing"
        result = subprocess.run(
            [*self.command, "--outdir", out], check=True, capture_output=True, text=True
        )
        self.assertIn("source directory not found", result.stdout)
        log = out / self.log.name
        self.assertEqual(list(out.iterdir()), [log])
        self.assertEqual([r["event"] for r in records(log)], ["start", "skip", "end"])
