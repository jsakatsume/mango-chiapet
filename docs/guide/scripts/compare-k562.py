"""Compare the verbose K562 replicate 1 interaction tables, including row order."""

import csv
from decimal import Decimal
from math import log10
from pathlib import Path
import sys


def load(directory, kind):
    with (directory / f"rep1.interactions.{kind}.mango").open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def close(old, new):
    if 0 < old < 1e-12:
        return new > 0 and abs(log10(old) - log10(new)) <= 1e-8
    return abs(new - old) <= 1e-8 * abs(old)


def compare(root):
    tables = {}
    for impl in ("legacy", "port"):
        all_pairs = load(root / impl, "all")
        significant = load(root / impl, "fdr")
        selected = [
            r for r in all_pairs if float(r["Q"]) < 0.05 and int(r["PETs"]) >= 2
        ]
        if selected != significant:
            raise ValueError(
                f"{impl}: applying the thresholds did not reproduce the FDR table"
            )
        tables[impl] = {"all": all_pairs, "fdr": significant}

    for kind, expected in (("all", 25486), ("fdr", 1554)):
        old, new = tables["legacy"][kind], tables["port"][kind]
        if len(old) != expected or len(new) != expected:
            raise ValueError(
                f"{kind}: expected {expected} pairs, got {len(old)} and {len(new)}"
            )
        for i, (a, b) in enumerate(zip(old, new), 1):
            for key in ("chrom1", "chrom2", "name"):
                if a[key] != b[key]:
                    raise ValueError(f"{kind} row {i}: {key} differs")
            for key in (
                "start1",
                "end1",
                "start2",
                "end2",
                "peak1",
                "peak2",
                "PETs",
                "distance",
            ):
                if Decimal(a[key]) != Decimal(b[key]):
                    raise ValueError(f"{kind} row {i}: {key} differs")
            for key in ("P", "Q"):
                if not close(float(a[key]), float(b[key])):
                    raise ValueError(f"{kind} row {i}: {key} differs")
        print(f"{kind}: {expected:,} peak pairs matched")


if __name__ == "__main__":
    compare(Path(sys.argv[1]))
