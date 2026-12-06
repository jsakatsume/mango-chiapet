"""Plot the recorded paired medians or recompute them from run-comparison.sh timings."""

import argparse
import csv
from pathlib import Path
from statistics import median

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def paired_medians(path):
    times = {}
    with path.open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            key = (int(row["round"]), row["implementation"], int(row["stage"]))
            if key in times or float(row["seconds"]) <= 0:
                raise ValueError(f"Invalid timing for {key}")
            times[key] = float(row["seconds"])
    ratios = [[] for _ in range(6)]
    for trial in (1, 2, 3):
        old = [times[trial, "legacy", s] for s in range(1, 6)]
        new = [times[trial, "port", s] for s in range(1, 6)]
        for bucket, a, b in zip(ratios, old + [sum(old)], new + [sum(new)]):
            bucket.append(a / b)
    return [median(values) for values in ratios]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--times", type=Path, help="times.tsv from the three benchmark rounds"
    )
    args = parser.parse_args()
    # Table 8-1 of the independent review, non-compressed input (three paired runs).
    values = (
        paired_medians(args.times)
        if args.times
        else [2.96, 0.89, 2.78, 1.03, 1.20, 1.44]
    )
    labels = ["Stage 1", "Stage 2", "Stage 3", "Stage 4", "Stage 5", "Total"]
    fig, ax = plt.subplots(figsize=(7.0, 3.5), layout="constrained")
    bars = ax.barh(labels, values, height=0.58, color=["#376a86"] * 5 + ["#164b40"])
    ax.invert_yaxis()
    ax.axvline(1, color="#262626", linestyle="--", linewidth=1)
    ax.bar_label(
        bars,
        labels=[f"{v:.2f}×" for v in values],
        padding=4,
        bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.4},
    )
    ax.set_xlim(0, max(1, max(values)) * 1.2)
    ax.set_xlabel("Elapsed time ratio (legacy / port)")
    ax.set_title(
        "GM12878 RAD21  ·  20 M read pairs  ·  median of 3 paired runs", fontsize=12
    )
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(args.output, dpi=180)
