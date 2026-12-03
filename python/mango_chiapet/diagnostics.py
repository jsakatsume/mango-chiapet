"""Diagnostic figures from Mango Stage 3 and Stage 5."""

from itertools import islice
import sys

import numpy as np
from matplotlib.figure import Figure


BLUE = "#1c86ee"  # R dodgerblue2
RED = "#ee2c2c"   # R firebrick2


def pet_density(values):
    """Gaussian density on the 512-point grid used by R's density.default."""
    low, high = values.min(), values.max()
    sd = values.std(ddof=1) if high > low else 0.0
    q1, q3 = np.quantile(values, [0.25, 0.75])
    scale = min(sd, (q3 - q1) / 1.34) or sd or abs(values[0]) or 1.0
    bw = 0.9 * scale * len(values) ** -0.2
    x = np.linspace(low - 3 * bw, high + 3 * bw, 512)
    grid = np.linspace(x[0] - 4 * bw, x[-1] + 4 * bw, 512)
    step = (grid[-1] - grid[0]) / (len(grid) - 1)

    # Distribute each observation between its two neighbouring grid points.
    position = (values - grid[0]) / step
    left = position.astype(np.intp)
    frac = position - left
    mass = (np.bincount(left, 1 - frac, minlength=512)
            + np.bincount(left + 1, frac, minlength=512)) / len(values)
    offsets = np.r_[0:513, -511:0] * step
    kernel = np.exp(-0.5 * (offsets / bw) ** 2) / (bw * np.sqrt(2 * np.pi))
    smooth = np.fft.irfft(np.fft.rfft(mass, n=1024) * np.fft.rfft(kernel))[:512]
    return x, np.interp(x, grid, np.maximum(0, smooth))


def plot_pet_distances(bedpe, pdf, limit):
    with bedpe.open("rb") as source:
        rows = source if limit == -1 else islice(source, limit)
        fields = (line.split(b"\t", 5) for line in rows)
        distances = np.fromiter((int(row[4]) - int(row[1]) for row in fields), dtype=np.int64)
    values = np.log10(distances[distances > 0])
    if len(values) < 2:
        print("Skipping PET distance PDF: density requires at least two positive distances.", file=sys.stderr)
        return False
    x, y = pet_density(values)
    fig = Figure(figsize=(7, 7), layout="constrained")
    ax = fig.subplots()
    ax.plot(x, y, color=BLUE)
    ticks = [i for i in (2, 4, 6, 8, 10, 12) if ax.get_xlim()[0] <= i <= ax.get_xlim()[1]]
    ax.set_xticks(ticks, [str(10**i) if i < 6 else f"1e+{i:02}" for i in ticks])
    ax.set(xlabel="distance (bp)", ylabel="density", title="Distribution of PET sizes")
    fig.savefig(pdf)
    return True


def plot_distance_bias(table, pdf, cutoff, biascut):
    bp, ratio, bias = np.genfromtxt(table, skip_header=1, usecols=(0, 3, 4), unpack=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        log_ratio = np.ma.masked_invalid(np.log2(ratio))
    fig = Figure(figsize=(7, 7), layout="constrained")
    left = fig.subplots()
    right = left.twinx()
    left.set_xscale("log")
    left.plot(bp, log_ratio, "o-", color=BLUE, markersize=4)
    left.set_xlabel("PET distance")
    left.set_ylabel("log2 (same / dif)", color=BLUE)
    left.tick_params(axis="y", labelcolor=BLUE)
    right.plot(bp, bias, "o-", color=RED, markersize=4)
    right.set_ylabel("% due to bias", color=RED)
    right.tick_params(axis="y", labelcolor=RED)
    # R sets the limits from all bin edges and the observed biases before drawing cutoffs.
    left.update_datalim(np.c_[bp, np.zeros_like(bp)], updatey=False)
    left.autoscale_view(scaley=False)
    right.set_ylim(right.get_ylim())
    right.axhline(biascut, color=RED, linestyle="--")
    if np.isfinite(cutoff):
        right.axvline(cutoff, color="black")
    label = str(cutoff).removesuffix(".0") if np.isfinite(cutoff) else "NA"
    right.text(0.95, 0.5, f"cutoff = {label}", transform=right.transAxes, ha="right",
               bbox={"facecolor": "white", "edgecolor": "black"})
    fig.savefig(pdf)


def plot_models(curves, pdf):
    fig = Figure(figsize=(7, 7), layout="constrained")
    axes = fig.subplots(2, 2)
    curves = iter(curves)
    for row, xlabel in zip(axes, ("distance (bp)", "depth (p1 * p2)"), strict=True):
        for ax, ylabel, color in zip(row, ("IAB", "# combos"), (BLUE, RED), strict=True):
            x, observed, fitted = next(curves)
            ax.scatter(x, observed, s=12, color=color)
            ax.set_ylim(ax.get_ylim())
            ax.plot(x, fitted, color="black")
            ax.set(xlabel=xlabel, ylabel=ylabel)
    fig.savefig(pdf)
