from itertools import combinations
from pathlib import Path
import shutil
import subprocess
import sysconfig
from tempfile import TemporaryDirectory
import unittest

from mango_chiapet.stage4 import build_tagalign


CLI = Path(sysconfig.get_path("scripts")) / "mango-chiapet"
FIXTURE = Path(__file__).parent / "fixtures/stage5"


def rows(path):
    return [line.split("\t") for line in path.read_text().splitlines()]


class Stage5PreprocessTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory(prefix="mango stage5 ")
        self.addCleanup(tmp.cleanup)
        self.work = shutil.copytree(FIXTURE / "inputs", Path(tmp.name) / "results")
        self.depth = self.work / "model_peaks.slopPeak.depth"
        self.distance = self.work / "model.distance.txt"
        self.candidates = self.work / "model.candidates.tsv"

    def stage5(self, *args, check=True):
        return subprocess.run([CLI, "stage5-preprocess", "--outdir", self.work, "--prefix", "model",
                               "--bedtoolsgenome", self.work / "genome.tsv", *args],
                              text=True, capture_output=True, check=check)

    def test_preprocessing_matches_legacy(self):
        log = self.stage5().stdout.splitlines()
        self.assertIn("self-ligation cutoff = 1456.3", log)
        self.assertIn("putative interactions : 47", log)
        expected = FIXTURE / "expected"
        self.assertEqual(self.depth.read_bytes(), (expected / self.depth.name).read_bytes())
        actual_bins, expected_bins = rows(self.distance), rows(expected / self.distance.name)
        self.assertEqual(actual_bins[0], expected_bins[0])
        self.assertEqual(len(actual_bins), 51)
        for actual, target in zip(actual_bins[1:], expected_bins[1:], strict=True):
            self.assertEqual(actual[1:3], target[1:3])
            for i in (0, 3, 4):
                if target[i] in ("NA", "Inf", "-Inf", "0"):
                    self.assertEqual(actual[i], target[i])
                else:
                    self.assertAlmostEqual(float(actual[i]) / float(target[i]), 1, delta=1e-8)

        candidates = rows(self.candidates)
        interactions = rows(expected / "model.interactions.all.mango")
        self.assertEqual([row[:11] for row in candidates], [row[:11] for row in interactions])
        self.assertEqual([int(r[11]) for r in candidates[1:]], [int(r[7]) * int(r[8]) for r in interactions[1:]])
        self.assertEqual(sum(int(r[9]) for r in candidates[1:]), 118)
        midpoints = [(int(r[1]) + int(r[2])) / 2 for r in rows(self.depth)]
        self.assertEqual(sum(1456.3 < abs(a - b) < 1_000_000 for a, b in combinations(midpoints, 2)), 65)

    def test_grouping_uses_original_strands_and_full_pet_names(self):
        with (self.work / "genome.tsv").open("a") as out:
            print("chr_alt\t50000", file=out)
        with (self.work / "model_peaks.slopPeak").open("a") as out:
            for name, start, end in (("A", 0, 51), ("B", 65, 100), ("C", 3010, 3071),
                                     ("D", 3075, 3109), ("E", 3160, 3170)):
                print("chr_alt", start, end, name, sep="\t", file=out)
        bedpe = self.work / "model.rmdup.bedpe"
        with bedpe.open("a") as out:
            out.write("chr_alt\t15\t25\tchr_alt\t2995\t3005\trepeat.id\t.\t+\t+\n"
                      "chr_alt\t16\t26\tchr1\t58002\t58012\trepeat.id\t.\t+\t-\n"
                      "chr_alt\t3011\t3021\tchr_alt\t5\t15\trepeat.id\t.\t-\t-\n"
                      "*\t0\t0\tchr_alt\t3080\t3090\trepeat.id\t.\t+\t+\n"
                      "chr_alt\t17\t27\tchr_alt\t9000\t9010\trepeat.other\t.\t+\t+\n")
        build_tagalign(bedpe, self.work / "model.tagAlign")

        self.stage5()
        self.assertEqual({r[0] for r in rows(self.candidates)[1:]}, {"chr1"})
        self.stage5("--chrominclude", "chr_alt,chr1")
        candidates = rows(self.candidates)[1:]
        self.assertEqual([r[0] for r in candidates], ["chr_alt"] * 6 + ["chr1"] * 47)
        # Columns are start1, start2, tagAlign depth1/depth2, PETs, peak midpoint distance.
        self.assertEqual([(r[1], r[4], *r[7:11]) for r in candidates[:6]], [
            ("0", "3010", "4", "2", "6", "3015"), ("0", "3075", "4", "2", "8", "3066.5"),
            ("0", "3160", "4", "0", "4", "3139.5"), ("65", "3010", "1", "2", "4", "2958"),
            ("65", "3075", "1", "2", "8", "3009.5"), ("65", "3160", "1", "0", "4", "3082.5"),
        ])
        self.stage5("--chrominclude", "chr_alt,chr1", "--chromexclude", "chr1", "--maxinteractingdist", "3015")
        self.assertEqual([r[10] for r in rows(self.candidates)[1:]], ["2958", "3009.5"])
        self.stage5("--chrominclude", "chr_alt", "--extendreads", "0")
        self.assertEqual([r[7:11] for r in rows(self.candidates)[1:]],
                         [["4", "1", "2", "3015"], ["4", "1", "4", "3066.5"]])
        self.stage5("--chromexclude", "absent")
        self.assertEqual(len(rows(self.candidates)), 1)

    def test_cutoff_uses_signed_integer_midpoints_and_open_bounds(self):
        self.stage5()
        before = self.distance.read_bytes()
        with (self.work / "genome.tsv").open("a") as out:
            print("chr2\t200000", file=out)
        with (self.work / "model.rmdup.bedpe").open("a") as out:
            out.write("chr2\t1000\t1002\tchr2\t2000\t2003\tmin\t.\t+\t+\n"
                      "chr2\t1000\t1003\tchr2\t101000\t101002\tmax\t.\t+\t+\n"
                      "chr2\t4000\t4002\tchr2\t2000\t2002\treverse\t.\t+\t+\n")
        self.stage5()
        self.assertEqual(self.distance.read_bytes(), before)
        self.stage5("--distcutrangemin", "1000.5", "--distcutrangemax", "100000.5")
        self.assertEqual(sum(int(r[1]) + int(r[2]) for r in rows(self.distance)[1:]), 122)
        # Mixed bins exist, but none is strictly below the minimum possible bias.
        result = self.stage5("--biascut", "-1")
        self.assertIn("self-ligation cutoff = NA", result.stdout)
        self.assertEqual(len(rows(self.candidates)), 1)

    def test_pair_at_lower_distance_cutoff_is_excluded(self):
        # These off-peak PETs set the cutoff to the first bin edge, 3453 bp.
        with (self.work / "model.rmdup.bedpe").open("a") as out:
            out.write("chr1\t60000\t60020\tchr1\t63454\t63474\tsame\t.\t+\t+\n"
                      "chr1\t60100\t60120\tchr1\t63554\t63574\tdiff\t.\t+\t-\n")
        self.assertIn("self-ligation cutoff = 3453.0", self.stage5("--distcutrangemin", "3453").stdout.splitlines())
        distances = [float(r[10]) for r in rows(self.candidates)[1:]]
        self.assertTrue(distances)
        self.assertGreater(min(distances), 3453)

    def test_failed_preprocessing_preserves_previous_outputs(self):
        self.stage5()
        before = {p: p.read_bytes() for p in (self.depth, self.distance, self.candidates)}
        result = self.stage5("--distcutrangemin", "1100", "--distcutrangemax", "1200", check=False)
        self.assertEqual(result.returncode, 1)
        self.assertIn("no distance bin contains both", result.stderr)
        self.assertEqual({p: p.read_bytes() for p in before}, before)
        with (self.work / "model.tagAlign").open("a") as out:
            out.write("unknown_chrom\t1000\t1020\tbad\t0\t+\n")
        result = self.stage5(check=False)
        self.assertEqual(result.returncode, 1)
        self.assertIn("slop", result.stderr)
        self.assertEqual({p: p.read_bytes() for p in before}, before)
        self.assertFalse(list(self.work.glob(".mango-stage5-*")))
