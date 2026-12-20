"""Statistical primitives used by the differential-abundance workflow."""
from __future__ import annotations

from dataclasses import dataclass
import math
import warnings

import numpy as np
from scipy.stats import ttest_ind


@dataclass(frozen=True)
class WelchResult:
    mean_log2_numerator: float
    mean_log2_denominator: float
    log2_fold_change: float
    p_value: float


def benjamini_hochberg(p_values: list[float]) -> list[float]:
    """Return Benjamini-Hochberg adjusted p-values in input order."""
    if any(not math.isfinite(p) or p < 0 or p > 1 for p in p_values):
        raise ValueError("p-values must be finite and between 0 and 1")
    count = len(p_values)
    if count == 0:
        return []

    order = sorted(range(count), key=p_values.__getitem__)
    adjusted_sorted = [1.0] * count
    running = 1.0
    for rank_index in range(count - 1, -1, -1):
        original_index = order[rank_index]
        rank = rank_index + 1
        candidate = p_values[original_index] * count / rank
        running = min(running, candidate)
        adjusted_sorted[rank_index] = min(1.0, running)

    adjusted = [1.0] * count
    for rank_index, original_index in enumerate(order):
        adjusted[original_index] = adjusted_sorted[rank_index]
    return adjusted


def welch_ttest_log2(numerator: list[float], denominator: list[float]) -> WelchResult:
    """Two-sided Welch t-test after log2 transformation.

    Inputs must contain at least two finite positive abundances per condition.
    The log2 fold change is mean(log2(numerator)) - mean(log2(denominator).
    """
    if len(numerator) < 2 or len(denominator) < 2:
        raise ValueError("Welch's t-test requires at least two measurements per condition")
    values = [*numerator, *denominator]
    if any(not math.isfinite(value) or value <= 0 for value in values):
        raise ValueError("Welch's t-test requires finite positive abundances")

    numerator_log2 = np.log2(np.asarray(numerator, dtype=float))
    denominator_log2 = np.log2(np.asarray(denominator, dtype=float))
    numerator_mean = float(np.mean(numerator_log2))
    denominator_mean = float(np.mean(denominator_log2))
    log2_fold_change = numerator_mean - denominator_mean

    numerator_var = float(np.var(numerator_log2, ddof=1))
    denominator_var = float(np.var(denominator_log2, ddof=1))
    if numerator_var == 0.0 and denominator_var == 0.0:
        p_value = 1.0 if log2_fold_change == 0.0 else 0.0
    else:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            result = ttest_ind(
                numerator_log2,
                denominator_log2,
                equal_var=False,
                alternative="two-sided",
            )
        p_value = float(result.pvalue)
        if not math.isfinite(p_value) or p_value < 0 or p_value > 1:
            raise ValueError("Welch's t-test returned an invalid p-value")

    return WelchResult(
        mean_log2_numerator=numerator_mean,
        mean_log2_denominator=denominator_mean,
        log2_fold_change=log2_fold_change,
        p_value=p_value,
    )
