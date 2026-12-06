from itertools import combinations
from pathlib import Path
import shutil
import subprocess
import sys
import sysconfig
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
from matplotlib.figure import Figure

from mango_chiapet.background_model import spline_predictions
from mango_chiapet.cli import main
from mango_chiapet.interaction_scoring import adjust_pvalues
from mango_chiapet.peaks import build_tagalign

from run_history import analysis_files, records


CLI = Path(sysconfig.get_path("scripts")) / "mango-chiapet"
FIXTURE = Path(__file__).parent / "fixtures/stage5"


def rows(path):
    return [line.split("\t") for line in path.read_text().splitlines()]


class Stage5Tests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory(prefix="mango stage5 ")
        self.addCleanup(tmp.cleanup)
        self.work = shutil.copytree(FIXTURE / "inputs", Path(tmp.name) / "results")
        self.log = self.work / "model.mango.log"
        self.depth = self.work / "model_peaks.slopPeak.depth"
        self.distance = self.work / "model.distance.txt"
        self.candidates = self.work / "model.candidates.tsv"

    def stage5(self, *args, check=True, command="stage5-preprocess"):
        return subprocess.run(
            [
                CLI,
                command,
                "--outdir",
                self.work,
                "--prefix",
                "model",
                "--bedtoolsgenome",
                self.work / "genome.tsv",
                *args,
            ],
            text=True,
            capture_output=True,
            check=check,
        )

    def test_preprocessing_matches_legacy(self):
        log = self.stage5().stdout.splitlines()
        end = records(self.log, "end")[-1]
        self.assertEqual(
            (end["stage"], end["counts"]["putative interactions"]),
            ("stage5-preprocess", 47),
        )
        self.assertTrue(
            self.distance.with_suffix(".pdf").read_bytes().startswith(b"%PDF-")
        )
        self.assertFalse((self.work / "model.models.pdf").exists())
        self.assertIn("self-ligation cutoff = 1456.3", log)
        self.assertIn("putative interactions : 47", log)
        expected = FIXTURE / "expected"
        self.assertEqual(
            self.depth.read_bytes(), (expected / self.depth.name).read_bytes()
        )
        actual_bins, expected_bins = (
            rows(self.distance),
            rows(expected / self.distance.name),
        )
        self.assertEqual(actual_bins[0], expected_bins[0])
        self.assertEqual(len(actual_bins), 51)
        for actual, target in zip(actual_bins[1:], expected_bins[1:], strict=True):
            self.assertEqual(actual[1:3], target[1:3])
            for i in (0, 3, 4):
                if target[i] in ("NA", "Inf", "-Inf", "0"):
                    self.assertEqual(actual[i], target[i])
                else:
                    self.assertAlmostEqual(
                        float(actual[i]) / float(target[i]), 1, delta=1e-8
                    )

        candidates = rows(self.candidates)
        interactions = rows(expected / "model.interactions.all.mango")
        self.assertEqual(
            [row[:11] for row in candidates], [row[:11] for row in interactions]
        )
        self.assertEqual(
            [int(r[11]) for r in candidates[1:]],
            [int(r[7]) * int(r[8]) for r in interactions[1:]],
        )
        self.assertEqual(sum(int(r[9]) for r in candidates[1:]), 118)
        midpoints = [(int(r[1]) + int(r[2])) / 2 for r in rows(self.depth)]
        self.assertEqual(
            sum(1456.3 < abs(a - b) < 1_000_000 for a, b in combinations(midpoints, 2)),
            65,
        )

    def test_pairing_uses_original_strands_and_only_hits_from_the_same_bedpe_row(self):
        with (self.work / "genome.tsv").open("a") as out:
            print("chr_alt\t50000", file=out)
        with (self.work / "model_peaks.slopPeak").open("a") as out:
            for name, start, end in (
                ("A", 0, 51),
                ("B", 65, 100),
                ("C", 3010, 3071),
                ("D", 3075, 3109),
                ("E", 3160, 3170),
            ):
                print("chr_alt", start, end, name, sep="\t", file=out)
        bedpe = self.work / "model.rmdup.bedpe"
        with bedpe.open("a") as out:
            out.write(
                "chr_alt\t15\t25\tchr_alt\t2995\t3005\trepeat.id\t.\t+\t+\n"
                "chr_alt\t16\t26\tchr1\t58002\t58012\trepeat.id\t.\t+\t-\n"
                "chr_alt\t3011\t3021\tchr_alt\t5\t15\trepeat.id\t.\t-\t-\n"
                "*\t0\t0\tchr_alt\t3080\t3090\trepeat.id\t.\t+\t+\n"
                "chr_alt\t17\t27\tchr_alt\t9000\t9010\trepeat.other\t.\t+\t+\n"
            )
        build_tagalign(bedpe, self.work / "model.tagAlign")

        self.stage5()
        self.assertEqual({r[0] for r in rows(self.candidates)[1:]}, {"chr1"})
        self.stage5("--chrominclude", "chr_alt, chr1,chr_alt,")
        candidates = rows(self.candidates)[1:]
        self.assertEqual([r[0] for r in candidates], ["chr_alt"] * 4 + ["chr1"] * 47)
        # Row 1 hits A/B on the left and C/D on the right. Row 3 adds C-A.
        # The trans and single-ended rows with that name add no pairs.
        # Columns are start1, start2, tagAlign depth1/depth2, PETs, peak midpoint distance.
        self.assertEqual(
            [(r[1], r[4], *r[7:11]) for r in candidates[:4]],
            [
                ("0", "3010", "4", "2", "2", "3015"),
                ("0", "3075", "4", "2", "1", "3066.5"),
                ("65", "3010", "1", "2", "1", "2958"),
                ("65", "3075", "1", "2", "1", "3009.5"),
            ],
        )
        result = self.stage5(
            "--chrominclude",
            "chr_alt,chr1",
            "--chromexclude",
            " chr1, chrM,",
            "--maxinteractingdist",
            "3015",
        )
        self.assertIn("chrM", result.stderr)
        self.assertEqual([r[10] for r in rows(self.candidates)[1:]], ["2958", "3009.5"])
        self.stage5("--chrominclude", "chr_alt", "--extendreads", "0")
        self.assertEqual(
            [r[7:11] for r in rows(self.candidates)[1:]], [["4", "1", "1", "3015"]]
        )

    def assert_reference_interactions(self, *options):
        result = self.stage5(
            "--numofbins",
            "8",
            "--reportallpairs",
            *options,
            command="stage5",
            check=False,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("model fit 1: 118 PETs, 65 possible pairs", result.stdout)
        self.assertIn("putative interactions : 47", result.stdout)
        self.assertIn("significant interactions : 1", result.stdout)
        for suffix in ("all", "fdr"):
            name = f"model.interactions.{suffix}.mango"
            expected = rows(FIXTURE / "expected" / name)[1:]
            self.assertEqual(
                [row[:7] for row in rows(self.work / name)],
                [[*row[:6], row[9]] for row in expected],
            )
        return result

    def test_unmatched_chromosome_exclusion_warns_and_keeps_pairs(self):
        result = self.assert_reference_interactions("--chromexclude", "chrM")
        self.assertIn("warning", result.stderr.lower())
        self.assertEqual(result.stderr.count("chrM"), 1)
        self.assertIn("chrM", records(self.log, "warning")[-1]["message"])

    def test_repeated_chromosome_is_counted_once(self):
        self.assert_reference_interactions("--chrominclude", "chr1, chr1,")

    def test_renaming_one_pet_to_an_existing_name_preserves_each_interaction(self):
        bedpe = self.work / "model.rmdup.bedpe"
        original = bedpe.read_bytes()
        self.assertEqual(original.count(b"\tpet13\t"), 1)
        self.assertEqual(original.count(b"\tpet2\t"), 1)
        bedpe.write_bytes(original.replace(b"\tpet13\t", b"\tpet2\t"))
        build_tagalign(bedpe, self.work / "model.tagAlign")
        self.assert_reference_interactions()

    def test_chromosome_without_eligible_background_pairs(self):
        with (self.work / "genome.tsv").open("a") as out:
            print("chr2\t100000", file=out)
        self.assert_reference_interactions()

        # Two peaks with depth, closer than the 1456.3 bp cutoff.
        with (
            (self.work / "model_peaks.slopPeak").open("a") as peaks,
            (self.work / "model.tagAlign").open("a") as tags,
        ):
            for start in (1000, 1900):
                print("chr2", start, start + 50, f"peak_{start}", sep="\t", file=peaks)
                print(
                    "chr2",
                    start,
                    start + 20,
                    f"tag_{start}",
                    0,
                    "+",
                    sep="\t",
                    file=tags,
                )
        self.assert_reference_interactions()

    def test_cutoff_uses_signed_integer_midpoints_and_open_bounds(self):
        self.stage5()
        before = self.distance.read_bytes()
        with (self.work / "genome.tsv").open("a") as out:
            print("chr2\t200000", file=out)
        with (self.work / "model.rmdup.bedpe").open("a") as out:
            out.write(
                "chr2\t1000\t1002\tchr2\t2000\t2003\tmin\t.\t+\t+\n"
                "chr2\t1000\t1003\tchr2\t101000\t101002\tmax\t.\t+\t+\n"
                "chr2\t4000\t4002\tchr2\t2000\t2002\treverse\t.\t+\t+\n"
            )
        self.stage5()
        self.assertEqual(self.distance.read_bytes(), before)
        self.stage5("--distcutrangemin", "1000.5", "--distcutrangemax", "100000.5")
        self.assertEqual(
            sum(int(r[1]) + int(r[2]) for r in rows(self.distance)[1:]), 122
        )
        # Mixed bins exist, but none is strictly below the minimum possible bias.
        result = self.stage5("--biascut", "-1")
        self.assertIn("self-ligation cutoff = NA", result.stdout)
        self.assertEqual(len(rows(self.candidates)), 1)

    def test_pair_at_lower_distance_cutoff_is_excluded(self):
        # These off-peak PETs set the cutoff to the first bin edge, 3453 bp.
        with (self.work / "model.rmdup.bedpe").open("a") as out:
            out.write(
                "chr1\t60000\t60020\tchr1\t63454\t63474\tsame\t.\t+\t+\n"
                "chr1\t60100\t60120\tchr1\t63554\t63574\tdiff\t.\t+\t-\n"
            )
        self.assertIn(
            "self-ligation cutoff = 3453.0",
            self.stage5("--distcutrangemin", "3453").stdout.splitlines(),
        )
        distances = [float(r[10]) for r in rows(self.candidates)[1:]]
        self.assertTrue(distances)
        self.assertGreater(min(distances), 3453)

    def test_failed_preprocessing_preserves_previous_outputs(self):
        self.stage5()
        before = {
            p: p.read_bytes() for p in (self.depth, self.distance, self.candidates)
        }
        result = self.stage5("--chrominclude", "chr1, chrMissing,", check=False)
        self.assertEqual(result.returncode, 1)
        self.assertIn("--chrominclude", result.stderr)
        self.assertIn("chrMissing", result.stderr)
        self.assertEqual({p: p.read_bytes() for p in before}, before)
        result = self.stage5(
            "--distcutrangemin", "1100", "--distcutrangemax", "1200", check=False
        )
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

    def test_two_fits_match_legacy_tables_and_predictions(self):
        log = self.stage5(
            "--numofbins", "8", command="stage5-model"
        ).stdout.splitlines()
        end = records(self.log, "end")[-1]
        self.assertEqual(
            (end["stage"], end["counts"]["possible pairs"]), ("stage5-model", 65)
        )
        self.assertIn("model fit 1: 118 PETs, 65 possible pairs", log)
        self.assertIn("model fit 2: 92 PETs, 65 possible pairs", log)
        expected = FIXTURE / "expected"
        tables = sorted(self.work.glob("model.*_model.*.text"))
        self.assertEqual(len(tables), 8)
        for table in tables:
            with self.subTest(file=table.name):
                self.assertEqual(
                    table.read_bytes(), (expected / table.name).read_bytes()
                )
        predictions = rows(self.work / "model.model-predictions.tsv")
        interactions = rows(expected / "model.interactions.all.mango")
        self.assertEqual(predictions[0], [interactions[0][6], *interactions[0][11:16]])
        for actual, target in zip(predictions[1:], interactions[1:], strict=True):
            self.assertEqual(actual[0], target[6])
            np.testing.assert_allclose(
                list(map(float, actual[1:])),
                list(map(float, target[11:16])),
                rtol=1e-8,
                atol=0,
            )

    def test_diagnostic_panels_use_the_legacy_bins_cutoff_and_second_fit(self):
        args = [
            "mango-chiapet",
            "stage5",
            "--outdir",
            str(self.work),
            "--prefix",
            "model",
            "--bedtoolsgenome",
            str(self.work / "genome.tsv"),
            "--numofbins",
            "8",
        ]
        figures = {}
        savefig = Figure.savefig

        def capture(fig, path):
            figures[path.name] = fig
            savefig(fig, path)

        with patch.object(Figure, "savefig", capture), patch.object(sys, "argv", args):
            main()
        left, right = figures["distance.pdf"].axes
        expected = FIXTURE / "expected"
        bp, ratio, bias = np.genfromtxt(
            expected / "model.distance.txt",
            skip_header=1,
            usecols=(0, 3, 4),
            unpack=True,
        )
        np.testing.assert_allclose(left.lines[0].get_xdata(), bp)
        log_ratio = np.full_like(ratio, np.nan)
        np.log2(ratio, out=log_ratio, where=np.isfinite(ratio) & (ratio > 0))
        np.testing.assert_allclose(left.lines[0].get_ydata().filled(np.nan), log_ratio)
        np.testing.assert_allclose(right.lines[0].get_ydata(), bias)
        self.assertEqual(left.get_xscale(), "log")
        np.testing.assert_allclose(right.lines[1].get_ydata(), [0.05, 0.05])
        np.testing.assert_allclose(right.lines[2].get_xdata(), [1456.3, 1456.3])

        # Endpoints from predict(smooth.spline(log10(mean), p, spar=.75)) in R.
        panels = (
            ("distance_IAB", 0.1158239062001, 0.1298301162642),
            ("distance_combo", 0.1189495759867, 0.1293605432185),
            ("depth_IAB", 0.1213389766296, 0.1232621850094),
            ("depth_combo", 0.1251852958564, 0.1269510377640),
        )
        for ax, (name, first, last) in zip(
            figures["models.pdf"].axes, panels, strict=True
        ):
            means, observed = np.loadtxt(
                expected / f"model.{name}_model.2.text",
                skiprows=1,
                usecols=(0, 2),
                unpack=True,
            )
            np.testing.assert_allclose(
                ax.collections[0].get_offsets(), np.c_[np.log10(means), observed]
            )
            np.testing.assert_allclose(ax.lines[0].get_xdata(), np.log10(means))
            np.testing.assert_allclose(
                ax.lines[0].get_ydata()[[0, -1]], [first, last], rtol=1e-8
            )

    def test_model_counts_background_pairs_across_chromosomes(self):
        for name, coords in (
            ("model_peaks.slopPeak", (1, 2)),
            ("model.rmdup.bedpe", (1, 2, 4, 5)),
            ("model.tagAlign", (1, 2)),
        ):
            path = self.work / name
            original = rows(path)
            with path.open("a") as out:
                for row in original:
                    row = ["chr2" if value == "chr1" else value for value in row]
                    for i in coords:
                        row[i] = 2 * int(row[i]) + 1
                    print(*row, sep="\t", file=out)
        with (self.work / "genome.tsv").open("a") as out:
            print("chr2\t200000", file=out)
        log = self.stage5(
            "--numofbins", "12", command="stage5-model"
        ).stdout.splitlines()
        self.assertIn("model fit 1: 238 PETs, 131 possible pairs", log)
        self.assertIn("model fit 2: 186 PETs, 131 possible pairs", log)
        self.assertIn("putative interactions : 95", log)
        predictions = rows(self.work / "model.model-predictions.tsv")
        self.assertEqual(predictions[-1][0], "pair_95")
        self.assertAlmostEqual(
            float(predictions[-1][-1]) / 0.00708258267292916, 1, delta=1e-8
        )
        log = self.stage5(
            "--numofbins", "8", "--chromexclude", "chr2", command="stage5-model"
        ).stdout.splitlines()
        self.assertIn("model fit 1: 118 PETs, 65 possible pairs", log)
        self.assertEqual({r[0] for r in rows(self.candidates)[1:]}, {"chr1"})

    def test_unavailable_model_preserves_complete_previous_fit(self):
        self.stage5("--numofbins", "8", command="stage5-model")
        before = analysis_files(self.work.glob("model*"), self.log)
        result = self.stage5(
            "--maxinteractingdist", "2000", command="stage5-model", check=False
        )
        self.assertEqual(result.returncode, 1)
        self.assertIn("at least four candidate pairs", result.stderr)
        self.assertEqual(records(self.log, "end")[-1]["status"], "failed")
        self.assertEqual({p: p.read_bytes() for p in before}, before)
        self.assertFalse(list(self.work.glob(".mango-stage5-*")))

    def test_default_bin_count_is_reduced_and_ties_leave_empty_bins(self):
        log = self.stage5(command="stage5-model").stdout.splitlines()
        self.assertTrue(
            (self.work / "model.models.pdf").read_bytes().startswith(b"%PDF-")
        )
        self.assertIn("model fit 2: 115 PETs, 65 possible pairs", log)
        bins = rows(self.work / "model.depth_IAB_model.2.text")[1:]
        self.assertEqual(len(bins), 47)
        self.assertEqual(bins.count(["NA", "0", "0", "0", "0"]), 12)
        first = rows(self.work / "model.model-predictions.tsv")[1]
        self.assertAlmostEqual(float(first[-1]) / 0.0118442204122101, 1, delta=1e-8)

    def test_spline_pools_near_ties_subsamples_knots_and_extrapolates(self):
        # R 4.6.2 smooth.spline(spar=.75), then the Mango probability caps.
        i = np.arange(1, 88)
        x = np.log10(i**1.5 + 1)
        y = (i % 7 + 1) / 25
        x[43] = x[42] + 1e-8
        q = np.array([-0.1, 0.45, 0.79, 1.133, x[-1] - 0.1, x[-1] + 0.1])
        actual = spline_predictions(10**x, y, 10**q)
        np.testing.assert_allclose(
            actual,
            [
                0.04,
                0.10054273017672551,
                0.17038727219324409,
                0.2017523076791172,
                0.15851641199292579,
                0.1306138802987111,
            ],
            rtol=1e-8,
            atol=0,
        )

    def test_final_interactions_match_all_legacy_rows(self):
        stats = self.work / "model.stats.txt"
        stats.write_text("Results:\nmergedpeaks : 12\n")
        self.stage5(
            "--numofbins", "8", "--verboseoutput", "--reportallpairs", command="stage5"
        )
        self.assertEqual(
            stats.read_text(),
            "Results:\nmergedpeaks : 12\nputative interactions : 47\n"
            "significant interactions : 1\n",
        )
        for suffix in ("all", "fdr"):
            path = self.work / f"model.interactions.{suffix}.mango"
            actual, target = rows(path), rows(FIXTURE / "expected" / path.name)
            self.assertEqual(actual[0], target[0])
            for row, ref in zip(actual[1:], target[1:], strict=True):
                self.assertEqual(row[:11], ref[:11])
                observed, expected = (
                    np.array(row[11:], float),
                    np.array(ref[11:], float),
                )
                np.testing.assert_allclose(observed, expected, rtol=1e-8, atol=0)
                tiny = (expected > 0) & (expected < 1e-12)
                self.assertTrue(np.all(observed[tiny] > 0))
                np.testing.assert_allclose(
                    np.log10(observed[tiny]),
                    np.log10(expected[tiny]),
                    rtol=0,
                    atol=1e-8,
                )

        self.stage5("--numofbins", "8", "--reportallpairs", command="stage5")
        for suffix in ("all", "fdr"):
            path = self.work / f"model.interactions.{suffix}.mango"
            for row, ref in zip(
                rows(path), rows(FIXTURE / "expected" / path.name)[1:], strict=True
            ):
                self.assertEqual(row[:-1], [*ref[:6], ref[9]])
                self.assertAlmostEqual(float(row[-1]) / float(ref[-1]), 1, delta=1e-8)

    def test_found_tests_and_exact_thresholds(self):
        sig = self.work / "model.interactions.fdr.mango"
        self.stage5(
            "--numofbins", "8", "--MHT", "found", "--minPETS", "26", command="stage5"
        )
        [row] = rows(sig)
        self.assertEqual(row[-2], "26")
        self.assertAlmostEqual(float(row[-1]) / 2.71936600557718e-24, 1, delta=1e-8)
        self.assertFalse((self.work / "model.interactions.all.mango").exists())
        self.stage5("--numofbins", "8", "--minPETS", "27", command="stage5")
        self.assertEqual(sig.read_bytes(), b"")

        # Sixteen reference pairs have Q exactly 1. Equality must fail Q < FDR.
        self.stage5(
            "--numofbins", "8", "--FDR", "1", "--minPETS", "1", command="stage5"
        )
        reference = rows(FIXTURE / "expected/model.interactions.all.mango")[1:]
        self.assertEqual(
            [r[:6] for r in rows(sig)], [r[:6] for r in reference if float(r[-1]) < 1]
        )

    def test_rerun_without_all_pairs_removes_previous_table(self):
        all_pairs = self.work / "model.interactions.all.mango"
        significant = self.work / "model.interactions.fdr.mango"
        stats = self.work / "model.stats.txt"
        self.stage5("--numofbins", "8", "--reportallpairs", "TRUE", command="stage5")
        self.assertEqual(len(rows(all_pairs)), 47)
        self.assertEqual(len(rows(significant)), 1)

        self.stage5(
            "--numofbins",
            "8",
            "--reportallpairs",
            "FALSE",
            "--minPETS",
            "27",
            command="stage5",
        )
        self.assertFalse(all_pairs.exists())
        self.assertEqual(significant.read_bytes(), b"")
        self.assertEqual(
            stats.read_text(),
            "Results:\nputative interactions : 47\nsignificant interactions : 0\n",
        )
        self.assertEqual(records(self.log, "end")[-1]["removed"], [str(all_pairs)])

        self.stage5("--numofbins", "8", command="stage5")
        self.assertFalse(all_pairs.exists())
        self.assertEqual(len(rows(significant)), 1)
        self.assertEqual(records(self.log, "end")[-1]["removed"], [])

    def test_insufficient_data_writes_empty_results_and_counts(self):
        self.stage5("--numofbins", "8", "--reportallpairs", command="stage5")
        model_pdf = self.work / "model.models.pdf"
        self.assertTrue(model_pdf.read_bytes().startswith(b"%PDF-"))
        header = (
            (FIXTURE / "expected/model.interactions.fdr.mango")
            .read_bytes()
            .splitlines(keepends=True)[0]
        )
        for args, count, content in (
            (("--maxinteractingdist", "1000"), 0, b""),
            (("--maxinteractingdist", "2700", "--verboseoutput"), 2, header),
            (("--numofbins", "3", "--verboseoutput"), 47, header),
        ):
            with self.subTest(args=args):
                self.stage5(*args, "--reportallpairs", command="stage5")
                self.assertFalse(model_pdf.exists())
                self.assertTrue(self.distance.with_suffix(".pdf").exists())
                for suffix in ("all", "fdr"):
                    self.assertEqual(
                        (self.work / f"model.interactions.{suffix}.mango").read_bytes(),
                        content,
                    )
                self.assertEqual(
                    (self.work / "model.stats.txt").read_text(),
                    f"Results:\nputative interactions : {count}\nsignificant interactions : 0\n",
                )

        # Four pairs on two chromosomes but only two distinct distances.
        for path in (
            self.work / name
            for name in (
                "model_peaks.slopPeak",
                "model.tagAlign",
                "model.rmdup.bedpe",
                "genome.tsv",
            )
        ):
            duplicate = path.read_text().replace("chr1\t", "chr2\t")
            with path.open("a") as out:
                out.write(duplicate)
        result = self.stage5("--maxinteractingdist", "2700", command="stage5")
        self.assertIn("four distinct candidate distances", result.stderr)
        self.assertIn("putative interactions : 4", result.stdout)
        self.assertEqual((self.work / "model.interactions.fdr.mango").read_bytes(), b"")
        all_pairs = self.work / "model.interactions.all.mango"
        self.assertFalse(all_pairs.exists())
        self.assertEqual(records(self.log, "end")[-1]["removed"], [str(all_pairs)])
        self.assertEqual(
            (self.work / "model.stats.txt").read_text(),
            "Results:\nputative interactions : 4\nsignificant interactions : 0\n",
        )

    def test_failed_fit_preserves_final_tables_and_stats(self):
        self.stage5("--numofbins", "8", "--reportallpairs", command="stage5")
        before = analysis_files(self.work.glob("model*"), self.log)
        result = self.stage5(
            "--maxinteractingdist",
            "3000",
            "--reportallpairs",
            "FALSE",
            command="stage5",
            check=False,
        )
        self.assertEqual(result.returncode, 1)
        self.assertEqual(before, analysis_files(self.work.glob("model*"), self.log))
        previous, failed = records(self.log, "end")
        self.assertEqual((previous["status"], failed["status"]), ("success", "failed"))
        self.assertEqual(failed["operation"], "score interactions")
        self.assertTrue(failed["error"])
        self.assertIn(failed["error"], result.stderr)
        self.assertEqual(failed["removed"], [])
        self.assertFalse(list(self.work.glob(".mango-stage5-*")))

    def test_correction_methods_match_r_with_ties_missing_and_unobserved_pairs(self):
        p = np.array([0.02, 0.3, np.nan, 0.16, 0.05, 0.05, 0.7, 0.32])
        bh = [1 / 6, 8 / 15, np.nan, 0.4, 1 / 6, 1 / 6, 1, 8 / 15]
        by = 0.488161375661376
        expected = {
            "BH": bh,
            "fdr": bh,
            "BY": [by, 1, np.nan, 1, by, by, 1, 1],
            "none": p,
            "holm": [0.2, 1, np.nan, 1, 0.45, 0.45, 1, 1],
            "hochberg": [0.2, 1, np.nan, 1, 0.4, 0.4, 1, 1],
            "hommel": [0.18, 1, np.nan, 0.96, 0.4, 0.4, 1, 1],
            "bonferroni": [0.2, 1, np.nan, 1, 0.5, 0.5, 1, 1],
        }
        for method, target in expected.items():
            with self.subTest(method=method):
                np.testing.assert_allclose(
                    adjust_pvalues(p, method, 10), target, rtol=1e-12, atol=0
                )
