"""Comparison of two groups of samples, with and without technical covariates."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from math import erfc, sqrt

import numpy as np


def effect(values: np.ndarray, case: np.ndarray, covariates: np.ndarray | None = None) -> dict[str, float]:
    """Difference between cases and controls, in standard deviations of the
    controls, from a linear model with optional covariates (one per column).

    The interval and p-value allow for unequal spread in the two groups (HC3
    standard errors) and use the normal distribution, so both groups should
    hold at least a few dozen samples. auc is the chance that a case has a
    higher value than a control, after subtracting the covariate part.
    """
    n = len(values)
    columns = [np.ones(n), case.astype(float)]
    if covariates is not None and covariates.size:
        spread = covariates.std(axis=0)
        z = (covariates - covariates.mean(axis=0))[:, spread > 0] / spread[spread > 0]
        columns.extend(z.T)
    x = np.column_stack(columns)
    inverse = np.linalg.pinv(x.T @ x)
    beta = inverse @ x.T @ values
    residual = values - x @ beta
    leverage = np.einsum("ij,jk,ik->i", x, inverse, x).clip(max=1 - 1e-9)
    meat = x * (residual / (1 - leverage))[:, None]
    error = sqrt((inverse @ (meat.T @ meat) @ inverse)[1, 1])
    adjusted = values - x[:, 2:] @ beta[2:]
    scale = adjusted[~case].std(ddof=1)
    p = erfc(abs(beta[1]) / error / sqrt(2)) if error > 0 else 1.0
    return {"effect": beta[1] / scale, "ci_low": (beta[1] - 1.96 * error) / scale,
            "ci_high": (beta[1] + 1.96 * error) / scale, "p": p, "auc": auc(adjusted, case)}


def auc(values: np.ndarray, case: np.ndarray) -> float:
    """Area under the ROC curve; ties count half."""
    ordered = np.sort(values[~case])
    below = np.searchsorted(ordered, values[case], side="left")
    upto = np.searchsorted(ordered, values[case], side="right")
    return float((below + upto).mean() / 2 / len(ordered))


def random_groups(values: np.ndarray, covariates: np.ndarray | None, size: int, rounds: int,
                  rng: np.random.Generator) -> np.ndarray:
    """Effects between random groups of `size` samples and the rest."""
    out = np.empty(rounds)
    for r in range(rounds):
        case = np.zeros(len(values), dtype=bool)
        case[rng.choice(len(values), size, replace=False)] = True
        out[r] = effect(values, case, covariates)["effect"]
    return out


def robust_distance(values: np.ndarray, reference: np.ndarray) -> np.ndarray:
    """Distance from the reference median, in robust standard deviations
    (1.4826 x the median absolute deviation), per column."""
    centre = np.median(values[reference], axis=0)
    spread = 1.4826 * np.median(np.abs(values[reference] - centre), axis=0)
    return (values - centre) / spread


def deepest_per_donor(donor: Sequence[str], fragments: np.ndarray) -> np.ndarray:
    """True for the sample with most fragments of every donor."""
    best: dict[str, int] = {}
    for i, name in enumerate(donor):
        if name not in best or fragments[i] > fragments[best[name]]:
            best[name] = i
    keep = np.zeros(len(donor), dtype=bool)
    keep[list(best.values())] = True
    return keep


def reliability(first: np.ndarray, second: np.ndarray, between: np.ndarray) -> float:
    """Share of the variance between donors that is not measurement noise.

    first and second are repeated measurements of the same donors; between
    holds one measurement of every donor. 1 = perfectly repeatable.
    """
    noise = ((first - second) ** 2).mean() / 2
    return float(1 - noise / between.var(ddof=1))


def principal_components(values: np.ndarray, count: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Scores, loadings and share of variance of the first components of
    standardised columns."""
    z = (values - values.mean(axis=0)) / values.std(axis=0, ddof=1)
    u, s, v = np.linalg.svd(z, full_matrices=False)
    return u[:, :count] * s[:count], v[:count], s[:count] ** 2 / (s**2).sum()


def explained(score: np.ndarray, covariate: np.ndarray) -> float:
    """R squared of a straight line, leaving out samples without a value."""
    use = ~np.isnan(covariate)
    if use.sum() < 3 or covariate[use].std() == 0:
        return float("nan")
    return float(np.corrcoef(score[use], covariate[use])[0, 1] ** 2)


def bin_scores(coverage: np.ndarray, reference: np.ndarray) -> np.ndarray:
    """Copy number scores: distance of each sample's relative coverage from the
    reference samples, in their standard deviations. Rows are samples."""
    share = coverage / np.median(coverage, axis=1, keepdims=True)
    out = np.empty_like(share)
    rows = np.flatnonzero(reference)
    out[~reference] = (share[~reference] - share[rows].mean(axis=0)) / share[rows].std(axis=0, ddof=1)
    for i in rows:  # a reference sample is compared with the others only
        others = share[rows[rows != i]]
        out[i] = (share[i] - others.mean(axis=0)) / others.std(axis=0, ddof=1)
    return out


def survives(steps: Mapping[str, Mapping[str, float]], fdr: float, random_limit: float,
             first: str, adjusted: str, last: str, share: float) -> dict[str, bool]:
    """The three conditions fixed in docs/analysis_plan.md, and their verdict."""
    a, b, c = (steps[k]["effect"] for k in (first, adjusted, last))
    result = {"passes_fdr": bool(fdr < 0.05), "beyond_random": bool(abs(b) > random_limit),
              "stays": bool(a * c > 0 and abs(c) >= share * abs(a))}
    return result | {"survives": all(result.values())}
