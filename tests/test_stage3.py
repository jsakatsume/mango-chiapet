from pathlib import Path
import subprocess
import sysconfig
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from mango_chiapet.diagnostics import pet_density
from run_history import records


CLI = Path(sysconfig.get_path("scripts")) / "mango-chiapet"


def write_sams(out, mates):
    for mate, alignments in enumerate(mates, 1):
        with (out / f"tiny_{mate}.same.sam").open("w") as sam:
            for name, flag, chrom, pos, seq in alignments:
                cigar = "*" if chrom == "*" else f"{len(seq)}M"
                print(
                    name,
                    flag,
                    chrom,
                    pos,
                    0,
                    cigar,
                    "*",
                    0,
                    0,
                    seq,
                    "*",
                    sep="\t",
                    file=sam,
                )


# Deliberately different orders and counts, with distinct names at duplicate coordinates.
MATES = (
    [
        ("copy_inter/1", 16, "chr2", 40, "AAAA"),
        ("read_2/1", 16, "chr1", 10_000_010, "GG"),
        ("read_1/9#IDX", 16, "chr2", 40, "AAAA"),
        ("low", 0, "chr1", 10_000_000, "A"),
        ("copy", 16, "chr1", 10_000_000, "TT"),
        ("singleton", 4, "*", 0, "GGG"),
        ("sameStart", 16, "chr1", 1, "AA"),
        ("noHits", 4, "*", 0, "TT"),
        ("leftOnly", 0, "chr1", 30, "C"),
    ],
    [
        ("read_1/2 comment", 0, "chr10", 50, "CCCCCC"),
        ("low", 0, "chr1", 10_000_021, "CC"),
        ("read_2/2", 0, "chr1", 10_000_001, "TTT"),
        ("singleton", 0, "chr10", 51, "TT"),
        ("copy", 16, "chr1", 10_000_021, "AAA"),
        ("copy_inter/2", 16, "chr10", 50, "C"),
        ("sameStart", 0, "chr1", 1, "GGG"),
        ("noHits", 4, "*", 0, "TT"),
        ("rightOnly", 16, "chr5", 1, "A"),
        ("rightOnlyAgain", 0, "chr2", 44, "A"),
    ],
)

RAW = [
    "chr10 49 55 chr2 39 43 read_1 . + -",
    "chr1 9999999 10000000 chr1 10000020 10000022 low . + +",
    "chr1 10000000 10000003 chr1 10000009 10000011 read_2 . + -",
    "chr10 50 52 * -1 2 singleton . + +",
    "chr1 9999999 10000001 chr1 10000020 10000023 copy . - -",
    "chr10 49 50 chr2 39 43 copy_inter . - -",
    "chr1 0 2 chr1 0 3 sameStart . - +",
]


class Stage3Tests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory(prefix="mango stage3 ")
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)

    def stage3(self, *args, check=True):
        return subprocess.run(
            [CLI, "stage3", "--outdir", self.out, "--prefix", "tiny", *args],
            capture_output=True,
            text=True,
            check=check,
        )

    def test_pairing_and_first_record_per_bin(self):
        write_sams(self.out, MATES)
        self.stage3()
        for suffix, indices in (("bedpe", range(7)), ("rmdup.bedpe", (0, 3, 1, 6, 2))):
            expected = "".join(RAW[i].replace(" ", "\t") + "\n" for i in indices)
            self.assertEqual(
                (self.out / f"tiny.{suffix}").read_bytes(), expected.encode()
            )
        stats = (self.out / "tiny.stats.txt").read_text()
        self.assertEqual(
            stats,
            "Results:\naligned PETs : 7\nduplicate PETs : 2\n"
            "interchromosomal PETs : 2\nintrachromosomal PETs : 3\nnonduplicate PETs : 5\n",
        )
        self.stage3()
        self.assertEqual((self.out / "tiny.stats.txt").read_text(), stats)

    def test_empty_and_unpaired_inputs_replace_previous_results(self):
        write_sams(self.out, MATES)
        self.stage3()
        for empty_mate in (1, 2):
            write_sams(self.out, MATES)
            (self.out / f"tiny_{empty_mate}.same.sam").write_bytes(b"")
            result = self.stage3()
            self.assertFalse((self.out / "tiny.PET.distances.pdf").exists())
            for suffix in ("bedpe", "rmdup.bedpe"):
                self.assertEqual((self.out / f"tiny.{suffix}").read_bytes(), b"")
            self.assertEqual(result.stdout.count(" : 0\n"), 5)

    def test_duplicate_survives_only_in_raw_across_bin_writes(self):
        count = 2500
        mates = []
        for mate in (1, 2):
            records = [
                (f"read_{i}/{mate}", 0, "chr1", mate + i, "AC") for i in range(count)
            ]
            records.append((f"last/{mate}", 16, "chr1", mate, "TT"))
            mates.append(records)
        write_sams(self.out, mates)
        self.stage3()
        raw = (self.out / "tiny.bedpe").read_bytes().splitlines()
        kept = (self.out / "tiny.rmdup.bedpe").read_bytes().splitlines()
        self.assertEqual(len(raw), count + 1)
        self.assertIn(b"\tlast\t", raw[-1])
        self.assertEqual(kept, raw[:-1])

    def test_duplicate_normalised_name_identifies_mate_and_preserves_outputs(self):
        write_sams(self.out, MATES)
        self.stage3()
        outputs = [
            self.out / f"tiny.{suffix}"
            for suffix in ("bedpe", "rmdup.bedpe", "stats.txt", "PET.distances.pdf")
        ]
        previous = [path.read_bytes() for path in outputs]
        for mate, name in ((1, "read_1"), (2, "read_1"), (2, "rightOnly")):
            with self.subTest(mate=mate, name=name):
                write_sams(self.out, MATES)
                with (self.out / f"tiny_{mate}.same.sam").open("a") as sam:
                    print(
                        f"{name}/{mate}#extra",
                        0,
                        "chr7",
                        77,
                        0,
                        "1M",
                        "*",
                        0,
                        0,
                        "A",
                        "*",
                        sep="\t",
                        file=sam,
                    )
                result = self.stage3(check=False)
                self.assertEqual(result.returncode, 1)
                self.assertIn(f"R{mate}", result.stderr)
                self.assertIn(name, result.stderr)
                self.assertEqual([path.read_bytes() for path in outputs], previous)

    def test_failure_preserves_all_stage3_outputs(self):
        write_sams(self.out, MATES)
        self.stage3()
        outputs = [
            self.out / ("tiny." + suffix)
            for suffix in ("bedpe", "rmdup.bedpe", "stats.txt", "PET.distances.pdf")
        ]
        previous = [p.read_bytes() for p in outputs]
        sam = self.out / "tiny_2.same.sam"
        with sam.open("a") as writer:
            writer.write("low\tX\tchr1\t1\t0\t1M\t*\t0\t0\tC\t*\n")
        result = self.stage3(check=False)
        self.assertEqual(result.returncode, 1)
        self.assertIn("invalid SAM FLAG", result.stderr)
        sam.unlink()
        self.assertEqual(self.stage3(check=False).returncode, 1)
        self.assertEqual([p.read_bytes() for p in outputs], previous)
        self.assertEqual(list(self.out.glob(".mango-stage3-*")), [])

    def test_run_history_across_failure_and_retry(self):
        write_sams(self.out, MATES)
        self.stage3()
        outputs = [
            self.out / f"tiny.{suffix}"
            for suffix in ("bedpe", "rmdup.bedpe", "PET.distances.pdf", "stats.txt")
        ]
        previous = [path.read_bytes() for path in outputs]
        log = self.out / "tiny.mango.log"
        first = log.read_bytes()
        with (self.out / "tiny_1.same.sam").open("a") as sam:
            sam.write("read_1/1\t0\tchr1\t1\t0\t1M\t*\t0\t0\tA\t*\n")
        self.assertEqual(self.stage3(check=False).returncode, 1)
        self.assertEqual([path.read_bytes() for path in outputs], previous)
        failed = log.read_bytes()
        self.assertTrue(failed.startswith(first))
        write_sams(self.out, MATES)
        self.stage3("--npets4dist", "0")
        self.assertTrue(log.read_bytes().startswith(failed))
        history = records(log)
        starts = [r for r in history if r["event"] == "start"]
        ends = [r for r in history if r["event"] == "end"]
        self.assertEqual(len({r["run_id"] for r in starts}), 3)
        self.assertEqual([r["run_id"] for r in starts], [r["run_id"] for r in ends])
        self.assertTrue(all(r["stage"] == "stage3" and r["time"] for r in history))
        self.assertTrue(all(r["elapsed_seconds"] >= 0 for r in ends))
        self.assertTrue(starts[0]["version"])
        self.assertEqual(
            starts[0]["inputs"],
            [str(self.out / f"tiny_{mate}.same.sam") for mate in (1, 2)],
        )
        self.assertEqual(starts[0]["parameters"]["npets4dist"], 1_000_000)
        self.assertEqual([r["status"] for r in ends], ["success", "failed", "success"])
        self.assertEqual(set(ends[0]["written"]), {str(path) for path in outputs})
        self.assertEqual(ends[0]["counts"]["aligned PETs"], 7)
        self.assertEqual(ends[1]["written"], [])
        self.assertEqual(ends[1]["removed"], [])
        self.assertIn("SAM", ends[1]["operation"])
        self.assertIn("R1", ends[1]["error"])
        self.assertIn("read_1", ends[1]["error"])
        self.assertEqual(ends[2]["removed"], [str(self.out / "tiny.PET.distances.pdf")])

    def test_density_matches_r_and_sampling_precedes_positive_distance_filter(self):
        # Fixed R 4.6.2 density(log10(...)) grid, including the equal-distance fallback.
        idx = [0, 1, 99, 255, 479, 511]
        x, y = pet_density(np.log10([20, 21, 1000, 3000, 25400]))
        np.testing.assert_allclose(
            x[idx],
            [
                -1.370659142085,
                -1.354128453246,
                0.265879052923,
                2.844666511723,
                6.547540811538,
                7.076522854369,
            ],
            atol=1e-12,
        )
        np.testing.assert_allclose(
            y[idx],
            [
                0.00192512693844,
                0.00203693360229,
                0.09088115870435,
                0.21790866958661,
                0.00523077661605,
                0.00102482480239,
            ],
            rtol=1e-10,
        )
        np.testing.assert_allclose(
            pet_density(np.zeros(3))[1][idx],
            [
                0.00613892773832,
                0.00636319145482,
                0.10210514351587,
                0.55209055642021,
                0.01766372456251,
                0.00613892773832,
            ],
            rtol=1e-10,
        )
        write_sams(self.out, MATES)
        pdf = self.out / "tiny.PET.distances.pdf"
        self.stage3("--npets4dist", "-1")
        self.assertTrue(pdf.read_bytes().startswith(b"%PDF-"))
        # Only one positive start-coordinate difference in the first four unique rows.
        self.stage3("--npets4dist", "4")
        self.assertFalse(pdf.exists())
