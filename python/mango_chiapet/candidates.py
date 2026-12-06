from bisect import bisect_right
from collections import Counter, defaultdict
from itertools import groupby
import math
from operator import itemgetter
import os
from pathlib import Path
import subprocess
from typing import NamedTuple

from . import legacy_format


class Peak(NamedTuple):
    chrom: str
    start: int
    end: int
    name: str

    def distance_to(self, other):
        return abs(self.start + self.end - other.start - other.end) / 2


def peak_overlaps(args, reads, peaks):
    bedtools = "bedtools" if args.bedtoolspath == "NULL" else args.bedtoolspath
    slop = [
        bedtools,
        "slop",
        "-l",
        "0",
        "-r",
        str(args.extendreads),
        "-s",
        "-i",
        reads,
        "-g",
        args.bedtoolsgenome,
    ]
    intersect = [bedtools, "intersect", "-wo", "-a", "stdin", "-b", peaks]
    with (
        args.log.tool_stderr(bedtools, "BEDTools slop and intersect") as stderr,
        subprocess.Popen(slop, stdout=subprocess.PIPE, stderr=stderr) as extended,
    ):
        assert extended.stdout is not None
        with subprocess.Popen(
            intersect,
            stdin=extended.stdout,
            stdout=subprocess.PIPE,
            stderr=stderr,
            text=True,
        ) as hits:
            extended.stdout.close()  # Propagate a broken pipe if intersect exits early.
            assert hits.stdout is not None
            with hits.stdout:
                for line in hits.stdout:
                    yield line.rstrip("\n").split("\t")
            if hits.wait():
                raise subprocess.CalledProcessError(hits.returncode, intersect)
        if extended.wait():
            raise subprocess.CalledProcessError(extended.returncode, slop)


def peak_depths(args, tags, peaks, output):
    # The C++ map sorts the four BED fields as text and omits zero-depth peaks.
    counts = Counter(tuple(hit[6:10]) for hit in peak_overlaps(args, tags, peaks))
    with output.open("w") as out:
        for fields, depth in sorted(counts.items()):
            print(*fields, depth, ".", sep="\t", file=out)
    return {(chrom, name): depth for (chrom, _, _, name), depth in counts.items()}


def chromosome_names(value):
    names = (part.strip() for part in value.split(","))
    return list(dict.fromkeys(name for name in names if name))


def selected_chromosomes(args):
    with args.bedtoolsgenome.open() as genome:
        reference = dict.fromkeys(
            line.split("\t", 1)[0] for line in genome if line.strip()
        )
    if args.chrominclude == "NULL":
        chromosomes = [chrom for chrom in reference if "_" not in chrom]
    else:
        chromosomes = chromosome_names(args.chrominclude)
        unknown = set(chromosomes).difference(reference)
        if unknown:
            raise ValueError(
                f"--chrominclude: names missing from {args.bedtoolsgenome}: {', '.join(sorted(unknown))}"
            )
    if args.chromexclude != "NULL":
        excluded = set(chromosome_names(args.chromexclude))
        unmatched = excluded.difference(chromosomes)
        if unmatched:
            args.log.warning(
                f"Warning: --chromexclude: no match among selected chromosomes: {', '.join(sorted(unmatched))}"
            )
        chromosomes = [chrom for chrom in chromosomes if chrom not in excluded]
    return chromosomes


def write_pet_ends_and_bin_distances(args, bedpe, selected, reads):
    low, high = args.distcutrangemin, args.distcutrangemax
    # The C++ distance filter receives integers; R uses the original bounds for binning.
    min_bp, max_bp = int(low), int(high)
    first, last = math.log10(low), math.log10(high)
    step = (last - first) / 49
    bins = [first + i * step for i in range(49)] + [last]
    same, different = [0] * 50, [0] * 50
    with bedpe.open() as source, reads.open("w") as ends:
        for number, line in enumerate(source, 1):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 10:
                raise ValueError(f"{bedpe}, line {number}: expected 10 BEDPE columns")
            c1, s1, e1, c2, s2, e2, _, _, strand1, strand2 = fields[:10]
            if c1 == c2 and c1 != "*":
                # Legacy makeDistanceFile truncates each midpoint before subtraction.
                distance = (int(s2) + int(e2)) // 2 - (int(s1) + int(e1)) // 2
                if min_bp < distance < max_bp:
                    counts = same if strand1 == strand2 else different
                    counts[bisect_right(bins, math.log10(distance)) - 1] += 1
            for mate, (chrom, start, end, strand) in enumerate(
                ((c1, s1, e1, strand1), (c2, s2, e2, strand2)), 1
            ):
                if chrom != "*" and chrom in selected:
                    print(chrom, start, end, number, mate, strand, sep="\t", file=ends)
    return bins, same, different


def estimate_self_ligation_cutoff(bins, same, different, biascut, table_path):
    # The legacy diagnostic requires at least one finite log2(S/D).
    if not any(s and d for s, d in zip(same, different)):
        raise ValueError(
            "no distance bin contains both same- and different-strand PETs"
        )
    cutoff = math.nan
    with table_path.open("w") as out:
        print(
            "bins", "Scounts", "Dcounts", "S_over_D", "percentSelf", sep="\t", file=out
        )
        for edge, s, d in zip(bins, same, different, strict=True):
            bp = 10**edge
            ratio = s / d if d else (math.inf if s else math.nan)
            bias = (d - s) / (s + d) if s + d else math.nan
            if math.isnan(cutoff) and bias < biascut:
                cutoff = float(format(bp, ".5g"))
            print(
                legacy_format.format_number(str(bp)),
                s,
                d,
                legacy_format.format_number(str(ratio)),
                legacy_format.format_number(str(bias)),
                sep="\t",
                file=out,
            )
    return cutoff


def count_peak_pair_support(args, peaks, reads, events, cutoff):
    peak_info = {}
    with events.open("w") as out:
        for hit in peak_overlaps(args, reads, peaks):
            chrom, start, end, peak = hit[6:10]
            if (chrom, peak) not in peak_info:
                peak_info[chrom, peak] = Peak(chrom, int(start), int(end), peak)
            print(chrom, hit[3], hit[4], peak, sep="\t", file=out)
    reads.unlink()

    # Group by chromosome and BEDPE row so only the two ends of one PET can pair.
    args.log.run(
        [
            "sort",
            "-T",
            events.parent,
            "-t",
            "\t",
            "-k1,1",
            "-k2,2",
            "-o",
            events,
            events,
        ],
        env={**os.environ, "LC_ALL": "C"},
        operation="sort peak overlaps",
        check=True,
    )
    args.log.operation = "count candidate pairs"
    pairs = defaultdict(Counter)
    with events.open() as source:
        rows = (line.rstrip("\n").split("\t") for line in source)
        for (chrom, _), group in groupby(rows, key=itemgetter(0, 1)):
            left, right = Counter(), Counter()
            for _, _, mate, peak in group:
                hits = left if mate == "1" else right
                hits[peak_info[chrom, peak]] += 1
            for p1, n1 in left.items():
                for p2, n2 in right.items():
                    a, b = (p2, p1) if p1.start > p2.start else (p1, p2)
                    if cutoff < a.distance_to(b) < args.maxinteractingdist:
                        pairs[chrom][a, b] += n1 * n2
    return pairs


def prepare(args, bedpe, tags, peaks, directory: Path, chromosomes):
    args.log.operation = "preprocess candidate pairs"
    if not 0 < args.distcutrangemin < args.distcutrangemax:
        raise ValueError("expected 0 < --distcutrangemin < --distcutrangemax")
    depths = peak_depths(args, tags, peaks, directory / "peaks.depth")
    reads, events = directory / "ends.bed", directory / "events.tsv"
    args.log.operation = "estimate self-ligation cutoff from PET distances"
    bins, same, different = write_pet_ends_and_bin_distances(
        args, bedpe, set(chromosomes), reads
    )
    cutoff = estimate_self_ligation_cutoff(
        bins, same, different, args.biascut, directory / "distance.txt"
    )
    pairs = count_peak_pair_support(args, peaks, reads, events, cutoff)

    number = 0
    with (directory / "candidates.tsv").open("w") as out:
        print(
            "chrom1\tstart1\tend1\tchrom2\tstart2\tend2\tname\tpeak1\tpeak2\tPETs\tdistance\tdepth_product",
            file=out,
        )
        for chrom in chromosomes:
            # Old findPairs keys are joined by a literal colon before sorting.
            counts = pairs[chrom]
            for a, b in sorted(
                counts, key=lambda pair: pair[0].name + ":" + pair[1].name
            ):
                number += 1
                depth1 = depths.get((chrom, a.name), 0)
                depth2 = depths.get((chrom, b.name), 0)
                print(
                    *a[:3],
                    *b[:3],
                    f"pair_{number}",
                    depth1,
                    depth2,
                    counts[a, b],
                    format(a.distance_to(b), ".15g"),
                    depth1 * depth2,
                    sep="\t",
                    file=out,
                )
    return cutoff, number
