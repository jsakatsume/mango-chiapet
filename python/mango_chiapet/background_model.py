"""Distance and peak-depth background models used by Mango Stage 5."""

from collections import defaultdict
import math

import numpy as np
from scipy.interpolate import BSpline
from scipy.linalg import solveh_banded
from scipy.stats import binom

from . import legacy_format
from .diagnostics import plot_models


PREDICTION_HEADER = (
    "P_IAB_distance\tP_combos_distance\tP_IAB_depth\tP_combos_depth\tp_binom"
)


class InsufficientPairs(ValueError):
    """Legacy Stage 5 writes empty interaction tables for these inputs."""


def spline_knot_count(n):
    # Default knot subsampling in R's .nknots.smspl.
    if n < 50:
        return n
    for low, high, first, last in (
        (50, 200, 50, 100),
        (200, 800, 100, 140),
        (800, 3200, 140, 200),
    ):
        if n < high:
            return int(
                2
                ** (
                    math.log2(first)
                    + (math.log2(last) - math.log2(first)) * (n - low) / (high - low)
                )
            )
    return int(200 + (n - 3200) ** 0.2)


def spline_predictions(means, probabilities, values, *, curves=None):
    """Score with Mango's caps and optionally collect the uncapped fit at the bin means."""
    valid = (means > 0) & np.isfinite(probabilities)
    x = np.log10(means[valid])
    y = probabilities[valid]
    if len(x) < 4:
        raise ValueError(
            "need at least four populated bins with distinct positive means for the spline"
        )
    # The bins are sorted. R pools near-equal x with unit weight per original point.
    q1, q3 = np.quantile(x, [0.25, 0.75])
    tol = 1e-6 * (q3 - q1)
    if tol <= 0:
        raise ValueError("zero interquartile range in spline bin means")
    groups = np.rint((x - x.mean()) / tol)
    starts = np.r_[0, np.flatnonzero(np.diff(groups)) + 1]
    weights = np.diff(np.r_[starts, len(x)])
    sums = np.add.reduceat(y, starts)
    x = x[starts]
    if len(x) < 4:
        raise ValueError("need at least four distinct spline bin means")
    span = x[-1] - x[0]
    scaled = (x - x[0]) / span
    indices = np.linspace(1, len(x), spline_knot_count(len(x))).astype(int) - 1
    breaks = scaled[indices]
    knots = np.pad(breaks, 3, mode="edge")
    basis = BSpline(knots, np.eye(len(knots) - 4), 3)
    design = BSpline.design_matrix(scaled, knots, 3)
    gram = (design.T @ design.multiply(weights[:, None])).toarray()

    # Between successive knots each second derivative is linear. The legacy
    # roughness integral uses 0.3330 for the quadratic term (R stats, sgram.f).
    curvature = basis(breaks, nu=2)
    change = np.diff(curvature, axis=0)
    middle = curvature[:-1] + 0.5 * change
    widths = np.diff(breaks)[:, None]
    penalty = middle.T @ (widths * middle) + (0.3330 - 0.25) * (
        change.T @ (widths * change)
    )
    # sbart.c uses only this interior trace for the relative smoothing parameter.
    ratio = gram.diagonal()[2:-3].sum() / penalty.diagonal()[2:-3].sum()
    system = gram + (ratio * 16 ** (6 * 0.75 - 2)) * penalty
    bands = np.zeros((4, len(system)))
    for i in range(4):
        bands[i, : len(system) - i] = system.diagonal(-i)
    try:
        coefficients = solveh_banded(bands, design.T @ sums, lower=True)
    except np.linalg.LinAlgError as exc:
        raise ValueError(
            "could not solve the Stage 5 spline for these bin means"
        ) from exc
    fit = BSpline(knots, coefficients, 3)

    def predict(log_values):
        at = (log_values - x[0]) / span
        result = fit(np.clip(at, 0, 1))
        for mask, end in ((at < 0, 0), (at > 1, 1)):
            result[mask] += (at[mask] - end) * fit(end, nu=1)
        return result

    if curves is not None:
        log_means = np.log10(means[valid])
        # Use the same fit as scoring. R plots it before applying the probability caps.
        curves.append((log_means, probabilities[valid], predict(log_means)))
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.clip(
            predict(np.log10(values)), probabilities.min(), probabilities.max()
        )


def bin_indices(values, num_bins):
    ordered = np.sort(values)
    # Match ceiling(rank / itemsperbin), including floating-point divisions
    # that put the final rank in an extra group in the original R expression.
    groups = np.ceil(np.arange(1, len(values) + 1) / (len(values) / num_bins))
    ends = np.flatnonzero(np.diff(groups))
    borders = (ordered[ends] + ordered[ends + 1]) / 2
    return borders, np.searchsorted(borders, values, side="right")


def combo_histograms(depth_file, chromosomes, cutoff, maximum, borders):
    peaks = defaultdict(list)
    with depth_file.open() as source:
        for line in source:
            chrom, start, end, _, depth, _ = line.rstrip("\n").split("\t")
            peaks[chrom].append(((int(start) + int(end)) / 2, float(depth)))
    counts = [np.zeros(len(b) + 1, dtype=np.int64) for b in borders]
    sums = [np.zeros(len(b) + 1) for b in borders]
    # Midpoint differences are multiples of 0.5 bp. Round outwards before
    # adding a large genomic coordinate so a strict boundary is preserved.
    lower, upper = np.floor(2 * cutoff) / 2, np.ceil(2 * maximum) / 2
    for chrom in chromosomes:
        centers, depths = np.asarray(sorted(peaks[chrom])).reshape(-1, 2).T
        first = np.searchsorted(centers, centers + lower, side="right")
        stop = np.searchsorted(centers, centers + upper, side="left")
        for i, (lo, hi) in enumerate(zip(first, stop)):
            if lo >= hi:
                continue
            # Only materialize partners of one peak inside the open distance window.
            for axis, values in enumerate(
                (centers[lo:hi] - centers[i], depths[lo:hi] * depths[i])
            ):
                bins = np.searchsorted(borders[axis], values, side="right")
                counts[axis] += np.bincount(bins, minlength=len(counts[axis]))
                sums[axis] += np.bincount(
                    bins, weights=values, minlength=len(counts[axis])
                )
    return counts, sums


def model_table(sums, counts, mass):
    means = np.divide(sums, counts, out=np.full(len(sums), np.nan), where=counts > 0)
    total = mass.sum()
    if not total:
        raise ValueError("no counts available to fit the Stage 5 model")
    return means, mass, mass / total, sums, counts


def write_table(path, header, columns):
    with path.open("w") as out:
        print(header, file=out)
        for row in zip(*columns, strict=True):
            print(
                *(legacy_format.format_number(str(value)) for value in row),
                sep="\t",
                file=out,
            )


def fit_models(args, directory, cutoff, number, chromosomes):
    """Fit the distance and depth models twice, writing eight tables and models.pdf to the work directory.

    Pairs with a first-pass P value below 1 / (number of possible pairs) keep
    their bins and contribute zero PETs to the refit.
    Both binomial tests use the original observed PET count for each pair.
    Return the second fit's predictions, its binomial P values, and the number of possible pairs.
    """
    num_bins = min(args.numofbins, number)
    if num_bins < 4:
        raise InsufficientPairs(
            "need at least four candidate pairs and four bins to fit the Stage 5 model"
        )
    pets, distance, depth = np.loadtxt(
        directory / "candidates.tsv",
        skiprows=1,
        usecols=(9, 10, 11),
        delimiter="\t",
        comments=None,
        unpack=True,
    )
    if len(np.unique(distance)) < 4:
        raise InsufficientPairs(
            "need at least four distinct candidate distances to fit the Stage 5 model"
        )
    axes = (distance, depth)
    partitions = [bin_indices(values, num_bins) for values in axes]
    borders, assignments = zip(*partitions)
    combo_counts, combo_sums = combo_histograms(
        directory / "peaks.depth", chromosomes, cutoff, args.maxinteractingdist, borders
    )
    total_combos = int(combo_counts[0].sum())
    fit_pets = pets
    curves = []
    for iteration in (1, 2):
        predictions = []
        for i, (axis, values) in enumerate(zip(("distance", "depth"), axes)):
            bins = assignments[i]
            n = len(borders[i]) + 1
            observed = model_table(
                np.bincount(bins, weights=values, minlength=n),
                np.bincount(bins, minlength=n),
                np.bincount(bins, weights=fit_pets, minlength=n),
            )
            combos = model_table(combo_sums[i], combo_counts[i], combo_counts[i])[:3]
            for kind, table, header in (
                ("IAB", observed, "meanofx\tsumofy\tpvals\tsumofx\tcountofx"),
                ("combo", combos, f"\tsumofy_{'dist' if i == 0 else 'depth'}\t"),
            ):
                write_table(
                    directory / f"{axis}_{kind}_model.{iteration}.text", header, table
                )
                predictions.append(
                    spline_predictions(
                        table[0],
                        table[2],
                        values,
                        curves=curves if iteration == 2 else None,
                    )
                )
        pet_distance, combo_distance, pet_depth, combo_depth = predictions
        with np.errstate(divide="ignore", invalid="ignore"):
            p_binom = (
                pet_distance * pet_depth / (combo_distance * combo_depth * total_combos)
            )
        total_pets = int(fit_pets.sum())
        # Both tests use the original observed PET count, including enriched pairs.
        p_values = binom.sf(pets - 1, total_pets, p_binom)
        print(
            f"model fit {iteration}: {total_pets} PETs, {total_combos} possible pairs"
        )
        args.log.counts.update(
            {f"model fit {iteration} PETs": total_pets, "possible pairs": total_combos}
        )
        if iteration == 1:
            # R zeros the PET count of enriched pairs but retains their x values and bin membership.
            fit_pets = np.where(p_values < 1 / total_combos, 0, pets)
    plot_models(curves, directory / "models.pdf")
    return (*predictions, p_binom), p_values, total_combos


def write_predictions(path, predictions):
    with path.open("w") as out:
        print("name", PREDICTION_HEADER, sep="\t", file=out)
        for i, values in enumerate(zip(*predictions, strict=True), 1):
            print(
                f"pair_{i}",
                *(legacy_format.format_number(str(x)) for x in values),
                sep="\t",
                file=out,
            )
