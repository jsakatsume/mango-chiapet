from pathlib import Path
import subprocess
import sysconfig
from tempfile import TemporaryDirectory
import unittest


CLI = Path(sysconfig.get_path("scripts")) / "mango-chiapet"


def write_sams(out, mates):
    for mate, records in enumerate(mates, 1):
        with (out / f"tiny_{mate}.same.sam").open("w") as sam:
            for name, flag, chrom, pos, seq in records:
                cigar = "*" if chrom == "*" else f"{len(seq)}M"
                print(name, flag, chrom, pos, 0, cigar, "*", 0, 0, seq, "*", sep="\t", file=sam)


# Deliberately different orders and counts. The last R1 with the same
# normalised name wins, and a repeated R2 can reuse it.
MATES = (
    [
        ("read_1/1", 0, "chr7", 77, "A"),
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
        ("read_1/2#second", 16, "chr10", 50, "C"),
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
    "chr10 49 50 chr2 39 43 read_1 . - -",
    "chr1 0 2 chr1 0 3 sameStart . - +",
]


class Stage3Tests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory(prefix="mango stage3 ")
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)

    def stage3(self, check=True):
        return subprocess.run([CLI, "stage3", "--outdir", self.out, "--prefix", "tiny"],
                              capture_output=True, text=True, check=check)

    def test_pairing_and_first_record_per_bin(self):
        write_sams(self.out, MATES)
        self.stage3()
        for suffix, indices in (("bedpe", range(7)), ("rmdup.bedpe", (0, 3, 1, 6, 2))):
            expected = "".join(RAW[i].replace(" ", "\t") + "\n" for i in indices)
            self.assertEqual((self.out / f"tiny.{suffix}").read_bytes(), expected.encode())
        stats = (self.out / "tiny.stats.txt").read_text()
        self.assertEqual(stats, "Results:\naligned PETs : 7\nduplicate PETs : 2\n"
                         "interchromosomal PETs : 2\nintrachromosomal PETs : 3\nnonduplicate PETs : 5\n")
        self.stage3()
        self.assertEqual((self.out / "tiny.stats.txt").read_text(), stats)

    def test_empty_and_unpaired_inputs_replace_previous_results(self):
        write_sams(self.out, MATES)
        self.stage3()
        for empty_mate in (1, 2):
            write_sams(self.out, MATES)
            (self.out / f"tiny_{empty_mate}.same.sam").write_bytes(b"")
            result = self.stage3()
            for suffix in ("bedpe", "rmdup.bedpe"):
                self.assertEqual((self.out / f"tiny.{suffix}").read_bytes(), b"")
            self.assertEqual(result.stdout.count(" : 0\n"), 5)

    def test_duplicate_survives_only_in_raw_across_bin_writes(self):
        count = 2500
        mates = []
        for mate in (1, 2):
            records = [(f"read_{i}/{mate}", 0, "chr1", mate + i, "AC") for i in range(count)]
            records.append((f"last/{mate}", 16, "chr1", mate, "TT"))
            mates.append(records)
        write_sams(self.out, mates)
        self.stage3()
        raw = (self.out / "tiny.bedpe").read_bytes().splitlines()
        kept = (self.out / "tiny.rmdup.bedpe").read_bytes().splitlines()
        self.assertEqual(len(raw), count + 1)
        self.assertIn(b"\tlast\t", raw[-1])
        self.assertEqual(kept, raw[:-1])

    def test_failure_preserves_all_stage3_outputs(self):
        write_sams(self.out, MATES)
        self.stage3()
        outputs = [self.out / ("tiny." + suffix) for suffix in ("bedpe", "rmdup.bedpe", "stats.txt")]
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
