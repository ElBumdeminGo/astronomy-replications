"""Exact tests for a shadow deficit in two exposure groups per plate."""

from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import beta, binom
from scipy.special import expit


@dataclass(frozen=True)
class Plate:
    name: str
    a: float  # effective exposure, shadow-rich group
    b: float  # effective exposure, comparison group
    x: int    # integer events in a
    y: int    # integer events in b
    u: float = 1.0  # mean shadow duty cycle in a
    v: float = 0.0  # mean shadow duty cycle in b

    def __post_init__(self):
        if not self.name.strip():
            raise ValueError("A plate needs an identifier")
        if min(self.a, self.b) < 0 or not 0 < self.a + self.b < math.inf:
            raise ValueError(f"{self.name}: invalid effective exposures")
        if not 0 <= self.v <= self.u <= 1:
            raise ValueError(f"{self.name}: require 0 <= v <= u <= 1")
        for n, e in [(self.x, self.a), (self.y, self.b)]:
            if type(n) is not int or n < 0 or (n and not e):
                raise ValueError(f"{self.name}: invalid count for exposure")

    @property
    def n(self):
        return self.x + self.y

    @property
    def informative(self):
        return self.n > 0 and self.a > 0 and self.b > 0 and self.u > self.v


def read_plates(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        rows = csv.DictReader(f)
        if rows.fieldnames not in (["plate", "a", "b", "x", "y"],
                                   ["plate", "a", "b", "x", "y", "u", "v"]):
            raise ValueError("Expected header plate,a,b,x,y or plate,a,b,x,y,u,v")
        plates = []
        for row in rows:
            if None in row or None in row.values():
                raise ValueError(f"Incorrect column count at line {rows.line_num}")
            plates.append(Plate(row["plate"].strip(), float(row["a"]), float(row["b"]),
                                int(row["x"]), int(row["y"]),
                                float(row.get("u", 1)), float(row.get("v", 0))))
    if len({p.name for p in plates}) != len(plates):
        raise ValueError("Duplicate plate identifier")
    if not plates:
        raise ValueError("No plate records")
    return plates


def check_bound(value):
    if not 1 <= value < math.inf:
        raise ValueError("Sensitivity bounds must be finite and at least 1")


def check_level(alpha):
    if not 0 < alpha < 1:
        raise ValueError("Require 0 < alpha < 1")


def worst_share(plates, gamma=1.0, delta=1.0):
    """Minimum null share of shadow-rich detections under both rate bounds."""
    check_bound(gamma)
    check_bound(delta)
    if not plates:
        raise ValueError("No plates")
    # At the minimum, the smallest shares receive the largest rate multiplier.
    scale = max(max(p.a, p.b) for p in plates)
    pairs = sorted(((p.a / scale / delta, p.b / scale) for p in plates),
                   key=lambda ab: ab[0] / sum(ab))
    a, b = np.array(pairs, dtype=float).T
    sa, sb = (arr.sum() / gamma + (1 - 1 / gamma) * np.r_[0, np.cumsum(arr)]
              for arr in (a, b))
    return float(np.min(sa / (sa + sb)))


def tipping_gamma(plates, alpha=0.05, delta=1.0):
    """Largest Gamma still rejecting at p <= alpha, or None if none."""
    check_level(alpha)
    check_bound(delta)
    k = sum(p.x for p in plates)
    n = sum(p.n for p in plates)
    if k == n:
        return None
    q = beta.isf(alpha, k + 1, n - k)
    scale = max(max(p.a, p.b) for p in plates)
    z = [(1 - q) * (p.a / scale) / delta - q * (p.b / scale) for p in plates]
    positive = math.fsum(max(t, 0) for t in z)
    negative = math.fsum(max(-t, 0) for t in z)
    if positive < negative:
        return None
    if negative == 0:
        return math.inf
    return float(positive / negative)


def conditional_pmf(plates, log_rho=0.0, log_bias=0.0):
    """Law of total X over informative plates, given their individual totals.

    Bias is a multiplicative factor on the shadow-rich group. The input
    log_rho may be infinite to request a limiting distribution.
    """
    if math.isnan(log_rho) or not math.isfinite(log_bias):
        raise ValueError("Invalid log rate or log bias")
    grouped = {}
    for p in plates:
        if not p.informative:
            continue
        odds = math.log(p.a) - math.log(p.b) + log_bias
        if (p.u, p.v) == (1, 0):
            odds += log_rho
        else:
            # Rescale both factors to avoid overflow and define both limits.
            r, s = math.exp(min(0, log_rho)), math.exp(min(0, -log_rho))
            high = p.u * r + (1 - p.u) * s
            low = p.v * r + (1 - p.v) * s
            if high == 0:
                odds = -math.inf
            elif low == 0:
                odds = math.inf
            else:
                odds += math.log(high) - math.log(low)
        prob = float(expit(odds))
        grouped[prob] = grouped.get(prob, 0) + p.n
    mass = np.array([1.0])
    for prob, n in grouped.items():
        block = binom.pmf(np.arange(n + 1), n, prob)
        mass = np.convolve(mass, block)
        mass /= mass.sum()
    return mass


def information(plates):
    """Conditional Fisher information for log(rho) at rho = bias = 1."""
    return math.fsum(p.n * (p.a / (p.a + p.b)) * (p.b / (p.a + p.b))
                     * (p.u - p.v) ** 2 for p in plates)


def conditional_interval(plates, alpha=0.05, delta=1.0):
    """Invert inclusive tails. Return None for an empty confidence set."""
    check_bound(delta)
    check_level(alpha)
    k = sum(p.x for p in plates if p.informative)
    # Both functions increase. At the lower boundary, maximize the right
    # tail. At the upper boundary, maximize the left tail.
    def lower(t):
        return conditional_pmf(plates, t, math.log(delta))[k:].sum() - alpha / 2

    def upper(t):
        return alpha / 2 - conditional_pmf(plates, t, -math.log(delta))[:k + 1].sum()

    if lower(math.inf) < 0 or upper(-math.inf) > 0:
        return None
    lo = 0.0 if lower(-math.inf) >= 0 else math.exp(brentq(lower, -700, 700))
    hi = math.inf if upper(math.inf) <= 0 else math.exp(brentq(upper, -700, 700))
    return (lo, hi) if lo <= hi else None


def pooled_critical(n, share, alpha):
    """Largest count in the lower rejection region, or -1 if empty."""
    candidate = int(binom.ppf(alpha, n, share))
    return candidate - int(binom.cdf(candidate, n, share) > alpha)


def analyze(plates, gamma=1.0, delta=1.0, alpha=0.05, alternative=0.7):
    """One-sided tests of no suppression. No data-dependent choice of test."""
    check_level(alpha)
    if not 0 < alternative < 1:
        raise ValueError("The planning alternative must lie between 0 and 1")
    q = worst_share(plates, gamma, delta)
    k, n = sum(p.x for p in plates), sum(p.n for p in plates)
    used = [p for p in plates if p.informative]
    inside = sum(p.x for p in used)
    null = conditional_pmf(used, log_bias=-math.log(delta))
    critical = int(np.searchsorted(np.cumsum(null), alpha, side="right")) - 1
    alt = conditional_pmf(used, math.log(alternative))
    ci = conditional_interval(used, alpha, delta)
    limit = tipping_gamma(plates, alpha, delta)
    pooled_cut = pooled_critical(n, q, alpha)
    # The pooled sum contains an offset from shadow-only plates. If an
    # excluded plate has both groups but u == v, its count is still random.
    joint = None
    if all(p.informative or not p.n or not p.a or not p.b for p in plates):
        offset = sum(p.n for p in plates if not p.b)
        cut = min(critical, pooled_cut - offset)
        joint = {
            "reject_if_informative_x_at_or_below": max(-1, cut),
            "conditional_power_at_alternative_unbiased": float(alt[:max(0, cut + 1)].sum()),
        }
    return {
        "settings": dict(gamma=gamma, delta=delta, alpha=alpha, alternative=alternative),
        "pooled": {
            "plates": len(plates), "x": k, "n": n,
            "null_share_min": q,
            "p_deficit_max": float(binom.cdf(k, n, q)),
            "gamma_limit": "unbounded" if limit == math.inf else limit,
            "reject_at_or_below": pooled_cut,
        },
        "conditional": {
            "informative_plates": len(used), "x": inside, "n": len(null) - 1,
            "information_at_null_unbiased": information(used),
            "p_deficit_max": min(1.0, float(null[:inside + 1].sum())),
            "rate_interval": None if ci is None else
                [ci[0], "unbounded" if ci[1] == math.inf else ci[1]],
            "reject_at_or_below": critical,
            "size_max": float(null[:critical + 1].sum()),
            "power_at_alternative_unbiased": float(alt[:critical + 1].sum()),
        },
        "require_both": joint,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", help="One row per independent plate")
    parser.add_argument("--gamma", type=float, default=1, help="Between-plate rate bound")
    parser.add_argument("--delta", type=float, default=1, help="Within-plate bias bound")
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--alternative", type=float, default=0.7, help="Power calculation")
    args = parser.parse_args()
    report = analyze(read_plates(args.csv), args.gamma, args.delta, args.alpha, args.alternative)
    print(json.dumps(report, indent=2, allow_nan=False))
