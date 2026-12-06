"""Multiple testing and final interaction tables for Stage 5."""

from contextlib import nullcontext

import numpy as np
from scipy.special import digamma

from . import legacy_format
from .background_model import InsufficientPairs, PREDICTION_HEADER, fit_models


def adjust_pvalues(p_values, method, n):
    """Match stats::p.adjust with an explicit test count and preserve missing values."""
    result = p_values.copy()
    indices = np.flatnonzero(~np.isnan(p_values))
    if n < len(indices):
        raise ValueError(
            "multiple-testing count is smaller than the number of scored pairs"
        )
    if method == "none" or n <= 1 or not len(indices):
        return result
    indices = indices[np.argsort(p_values[indices])]
    p = p_values[indices]
    ranks = np.arange(1, len(p) + 1)
    if method == "bonferroni":
        adjusted = n * p
    elif method == "holm":
        adjusted = np.maximum.accumulate((n + 1 - ranks) * p)
    elif method == "hochberg":
        adjusted = np.minimum.accumulate(((n + 1 - ranks) * p)[::-1])[::-1]
    elif method in ("BH", "fdr", "BY"):
        harmonic = digamma(n + 1) + np.euler_gamma if method == "BY" else 1
        adjusted = np.minimum.accumulate((harmonic * n / ranks * p)[::-1])[::-1]
    elif method == "hommel":
        # Unobserved tests have p=1. Keep only the observed prefix of the sorted
        # vector. Once the suffix contains only ones, smaller subsets cannot
        # increase the adjustment.
        adjusted = np.maximum(p, min(1, np.min(n * p / ranks)))
        for split in range(2, min(len(p), n - 1) + 1):
            size = n - split + 1
            bound = np.min(size * p[split:] / (ranks[split:] - split + 1), initial=1.0)
            leading = np.minimum(size * p[:split], bound)
            adjusted[:split] = np.maximum(adjusted[:split], leading)
            adjusted[split:] = np.maximum(adjusted[split:], leading[-1])
    else:
        raise ValueError(f"unknown correction method: {method}")
    result[indices] = np.minimum(adjusted, 1)
    return result


def score_and_write_interactions(args, directory, cutoff, number, chromosomes):
    all_pairs = (
        (directory / "interactions.all.mango").open("w")
        if args.reportallpairs
        else nullcontext()
    )
    with (
        all_pairs as all_out,
        (directory / "interactions.fdr.mango").open("w") as sig_out,
        (directory / "candidates.tsv").open() as candidates,
    ):
        header = next(candidates).rstrip("\n").rsplit("\t", 1)[0]
        if args.verboseoutput:
            for out in (sig_out, all_out):
                if out is not None:
                    print(header, PREDICTION_HEADER, "P", "Q", sep="\t", file=out)
        try:
            predictions, p_values, possible = fit_models(
                args, directory, cutoff, number, chromosomes
            )
        except InsufficientPairs as exc:
            args.log.warning(f"{exc}. Writing empty interaction tables.")
            return 0

        q_values = adjust_pvalues(
            p_values, args.corrMethod, possible if args.MHT == "all" else number
        )
        return _write_scored_rows(
            args,
            candidates,
            predictions,
            p_values,
            q_values,
            sig_out=sig_out,
            all_out=all_out,
        )


def _write_scored_rows(
    args, candidates, predictions, p_values, q_values, *, sig_out, all_out
):
    significant = 0
    for line, *model, p, q in zip(
        candidates, *predictions, p_values, q_values, strict=True
    ):
        fields = line.rstrip("\n").split("\t")
        keep = q < args.FDR and int(fields[9]) >= args.minPETS
        if not keep and all_out is None:
            continue
        if args.verboseoutput:
            row = [
                *fields[:-1],
                *(legacy_format.format_number(str(x)) for x in (*model, p, q)),
            ]
        else:
            row = [*fields[:6], fields[9], legacy_format.format_number(str(q))]
        if all_out is not None:
            print(*row, sep="\t", file=all_out)
        if keep:
            print(*row, sep="\t", file=sig_out)
            significant += 1
    return significant
