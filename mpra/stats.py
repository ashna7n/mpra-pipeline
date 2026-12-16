"""Statistical primitives.

Test choice is driven by what the data look like, not by convention. The
within-construct residual distribution in this project -- each barcode's
activity minus the mean of its own plasmid within its own biological
replicate -- is strongly non-normal:

    MPRA-3   n=473   SD 0.209   skew -1.24   excess kurtosis 26.1
    MPRA-1   n=289   SD 0.094   skew +0.59   excess kurtosis  9.9

and no depth filter removes the tails (an RNA floor of 1000 leaves excess
kurtosis at 9.6 and 8.9). The reason is that the spread is not sampling
noise: removing each plasmid's mean and correlating barcode deviations
between biological replicates gives r = 0.91 (MPRA-3) and r = 0.93
(MPRA-1). Each barcode carries a fixed, reproducible offset.

So the default test is a permutation test, which assumes only
exchangeability under the null. Welch's t is reported alongside, because on
this data the two agree closely (Spearman rho = 0.95 on the 39-candidate
screen, identical BH calls) and showing the agreement is more persuasive
than asserting that one is right. Mann-Whitney is available but is not the
default: at n=10 vs 10 its p-value floors at 1.8e-4, which cannot rank the
strongest hits against each other.

Confidence intervals use the t critical value. At n=5 the normal
approximation of 1.96 understates the interval by 42%, at n=10 by 15%.
"""

from __future__ import annotations

from dataclasses import dataclass, asdict
from typing import Sequence

import numpy as np
from scipy import stats as sps


# ------------------------------------------------------------------ results

@dataclass
class TestResult:
    test: str
    n1: int
    n2: int
    estimate: float          # effect size, in log2 units
    ci_low: float
    ci_high: float
    statistic: float
    df: float
    p: float

    def as_dict(self, prefix: str = "") -> dict:
        d = asdict(self)
        return {f"{prefix}{k}": v for k, v in d.items()} if prefix else d


# ------------------------------------------------------- intervals and means

def mean_ci(values: Sequence[float], level: float = 0.95,
            method: str = "t") -> tuple[float, float, float]:
    """Return (mean, ci_low, ci_high) for a one-sample mean."""
    x = np.asarray([v for v in values if np.isfinite(v)], dtype=float)
    n = len(x)
    if n == 0:
        return (np.nan, np.nan, np.nan)
    m = float(x.mean())
    if n == 1:
        return (m, np.nan, np.nan)
    sem = x.std(ddof=1) / np.sqrt(n)
    crit = sps.t.ppf(0.5 + level / 2, n - 1) if method == "t" \
        else sps.norm.ppf(0.5 + level / 2)
    return (m, m - crit * sem, m + crit * sem)


def diff_ci(a: Sequence[float], b: Sequence[float], level: float = 0.95,
            method: str = "t") -> tuple[float, float, float, float]:
    """Welch interval for mean(a) - mean(b). Returns (diff, lo, hi, df)."""
    x = np.asarray([v for v in a if np.isfinite(v)], dtype=float)
    y = np.asarray([v for v in b if np.isfinite(v)], dtype=float)
    n1, n2 = len(x), len(y)
    if n1 < 2 or n2 < 2:
        return (float(x.mean() - y.mean()) if n1 and n2 else np.nan,
                np.nan, np.nan, np.nan)
    v1, v2 = x.var(ddof=1), y.var(ddof=1)
    se = np.sqrt(v1 / n1 + v2 / n2)
    diff = float(x.mean() - y.mean())
    if se == 0:
        return (diff, diff, diff, np.nan)
    df = (v1 / n1 + v2 / n2) ** 2 / ((v1 / n1) ** 2 / (n1 - 1)
                                     + (v2 / n2) ** 2 / (n2 - 1))
    crit = sps.t.ppf(0.5 + level / 2, df) if method == "t" \
        else sps.norm.ppf(0.5 + level / 2)
    return (diff, diff - crit * se, diff + crit * se, float(df))


# ----------------------------------------------------------------- the tests

# Above this many distinct rearrangements, the test samples instead of
# enumerating. Below it, the p-value is exact and its resolution is 1/N
# rather than 1/(n_perm + 1).
EXACT_LIMIT = 500_000


def permutation_two_sample(a, b, n_perm: int = 20000, seed: int = 0,
                           level: float = 0.95, ci_method: str = "t") -> TestResult:
    """Two-sided permutation test on the difference in means.

    With n1 = n2 = 10 there are C(20,10) = 184,756 distinct splits, which is
    few enough to enumerate, so the p-value is exact down to 5.4e-6. Above
    EXACT_LIMIT rearrangements the null is sampled instead and p is
    (hits + 1) / (n_perm + 1), whose floor is 1/(n_perm + 1).

    Either way the resolution floor is a property of the test, not of the
    data, and it is why Mann-Whitney is not the default here: its own floor
    at these sample sizes is 1.8e-4, too coarse to rank the strongest hits.
    """
    from itertools import combinations
    from math import comb

    x = np.asarray([v for v in a if np.isfinite(v)], dtype=float)
    y = np.asarray([v for v in b if np.isfinite(v)], dtype=float)
    n1, n2 = len(x), len(y)
    diff, lo, hi, df = diff_ci(x, y, level, ci_method)
    if n1 < 2 or n2 < 2:
        return TestResult("permutation", n1, n2, diff, lo, hi, np.nan, np.nan, np.nan)

    pool = np.concatenate([x, y])
    n = n1 + n2
    total = pool.sum()
    n_exact = comb(n, n1)

    if n_exact <= EXACT_LIMIT:
        idx = np.fromiter(
            (i for c in combinations(range(n), n1) for i in c),
            dtype=np.int64, count=n_exact * n1).reshape(n_exact, n1)
        group_sums = pool[idx].sum(axis=1)
        null = group_sums / n1 - (total - group_sums) / n2
        p = float(np.sum(np.abs(null) >= abs(diff) - 1e-12) / n_exact)
        name = "permutation_exact"
    else:
        rng = np.random.default_rng(seed)
        order = np.argsort(rng.random((n_perm, n)), axis=1)
        shuffled = pool[order]
        null = shuffled[:, :n1].mean(axis=1) - shuffled[:, n1:].mean(axis=1)
        p = float((np.sum(np.abs(null) >= abs(diff) - 1e-12) + 1) / (n_perm + 1))
        name = "permutation"
    return TestResult(name, n1, n2, diff, lo, hi, float(diff), np.nan, p)


def permutation_paired(a, b, n_perm: int = 20000, seed: int = 0,
                       level: float = 0.95, ci_method: str = "t") -> TestResult:
    """Sign-flip permutation test on paired differences.

    Same 2^n resolution limit as the one-sample case; enumerated exactly
    for n <= 22.
    """
    x = np.asarray(a, dtype=float)
    y = np.asarray(b, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    d = x[ok] - y[ok]
    n = len(d)
    m, lo, hi = mean_ci(d, level, ci_method)
    if n < 2:
        return TestResult("permutation_paired", n, n, m, lo, hi, np.nan, np.nan, np.nan)
    if n <= 22:
        signs = 1.0 - 2.0 * ((np.arange(2 ** n)[:, None]
                              >> np.arange(n)[None, :]) & 1)
        null = (signs * d).mean(axis=1)
        p = float(np.sum(np.abs(null) >= abs(m) - 1e-12) / 2 ** n)
        name = "permutation_paired_exact"
    else:
        rng = np.random.default_rng(seed)
        null = (rng.choice((-1.0, 1.0), size=(n_perm, n)) * d).mean(axis=1)
        p = float((np.sum(np.abs(null) >= abs(m) - 1e-12) + 1) / (n_perm + 1))
        name = "permutation_paired"
    return TestResult(name, n, n, m, lo, hi, float(m), float(n - 1), p)


def welch(a, b, level: float = 0.95, ci_method: str = "t") -> TestResult:
    x = np.asarray([v for v in a if np.isfinite(v)], dtype=float)
    y = np.asarray([v for v in b if np.isfinite(v)], dtype=float)
    diff, lo, hi, df = diff_ci(x, y, level, ci_method)
    if len(x) < 2 or len(y) < 2:
        return TestResult("welch", len(x), len(y), diff, lo, hi, np.nan, np.nan, np.nan)
    t, p = sps.ttest_ind(x, y, equal_var=False)
    return TestResult("welch", len(x), len(y), diff, lo, hi, float(t), float(df), float(p))


def paired_t(a, b, level: float = 0.95, ci_method: str = "t") -> TestResult:
    x, y = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    d = x - y
    m, lo, hi = mean_ci(d, level, ci_method)
    if len(d) < 2:
        return TestResult("paired_t", len(d), len(d), m, lo, hi, np.nan, np.nan, np.nan)
    t, p = sps.ttest_rel(x, y)
    return TestResult("paired_t", len(x), len(y), m, lo, hi, float(t),
                      float(len(d) - 1), float(p))


def one_sample(a, mu: float = 0.0, level: float = 0.95,
               ci_method: str = "t") -> TestResult:
    x = np.asarray([v for v in a if np.isfinite(v)], dtype=float)
    m, lo, hi = mean_ci(x, level, ci_method)
    if len(x) < 2:
        return TestResult("one_sample_t", len(x), 0, m - mu, lo, hi, np.nan, np.nan, np.nan)
    t, p = sps.ttest_1samp(x, mu)
    return TestResult("one_sample_t", len(x), 0, m - mu, lo, hi, float(t),
                      float(len(x) - 1), float(p))


def one_sample_permutation(a, mu: float = 0.0, n_perm: int = 20000, seed: int = 0,
                           level: float = 0.95, ci_method: str = "t") -> TestResult:
    """Sign-flip test of H0: mean = mu, assuming symmetry about mu under H0.

    There are only 2^n distinct sign assignments, so for n <= 22 every one
    is enumerated and the p-value is exact. The floor is then 1/2^n: at
    n = 10 that is 9.8e-4, which is as small a p as a sign-flip test on ten
    observations can produce no matter how large the effect. A one-sample
    result at the floor means "as extreme as this design permits", not
    "p = 0.001 exactly", and the parametric p reported beside it is the
    better guide to how far past the floor the effect sits.
    """
    x = np.asarray([v for v in a if np.isfinite(v)], dtype=float) - mu
    n = len(x)
    m, lo, hi = mean_ci(x + mu, level, ci_method)
    if n < 2:
        return TestResult("permutation_one_sample", n, 0, m - mu, lo, hi,
                          np.nan, np.nan, np.nan)
    obs = x.mean()
    if n <= 22:
        signs = 1.0 - 2.0 * ((np.arange(2 ** n)[:, None]
                              >> np.arange(n)[None, :]) & 1)
        null = (signs * x).mean(axis=1)
        p = float(np.sum(np.abs(null) >= abs(obs) - 1e-12) / 2 ** n)
        name = "permutation_one_sample_exact"
    else:
        rng = np.random.default_rng(seed)
        null = (rng.choice((-1.0, 1.0), size=(n_perm, n)) * x).mean(axis=1)
        p = float((np.sum(np.abs(null) >= abs(obs) - 1e-12) + 1) / (n_perm + 1))
        name = "permutation_one_sample"
    return TestResult(name, n, 0, float(obs), lo, hi, float(obs), float(n - 1), p)


def mann_whitney(a, b, level: float = 0.95, ci_method: str = "t") -> TestResult:
    x = np.asarray([v for v in a if np.isfinite(v)], dtype=float)
    y = np.asarray([v for v in b if np.isfinite(v)], dtype=float)
    diff, lo, hi, df = diff_ci(x, y, level, ci_method)
    if len(x) < 1 or len(y) < 1:
        return TestResult("mann_whitney", len(x), len(y), diff, lo, hi,
                          np.nan, np.nan, np.nan)
    u, p = sps.mannwhitneyu(x, y, alternative="two-sided")
    return TestResult("mann_whitney", len(x), len(y), diff, lo, hi,
                      float(u), np.nan, float(p))


def anova(groups: Sequence[Sequence[float]]) -> TestResult:
    clean = [np.asarray([v for v in g if np.isfinite(v)], dtype=float)
             for g in groups]
    clean = [g for g in clean if len(g) >= 2]
    if len(clean) < 2:
        return TestResult("anova", 0, 0, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan)
    f, p = sps.f_oneway(*clean)
    k = len(clean)
    n = sum(len(g) for g in clean)
    spread = float(max(g.mean() for g in clean) - min(g.mean() for g in clean))
    return TestResult("anova", n, k, spread, np.nan, np.nan, float(f),
                      float(k - 1), float(p))


def kruskal(groups: Sequence[Sequence[float]]) -> TestResult:
    clean = [np.asarray([v for v in g if np.isfinite(v)], dtype=float)
             for g in groups]
    clean = [g for g in clean if len(g) >= 2]
    if len(clean) < 2:
        return TestResult("kruskal", 0, 0, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan)
    h, p = sps.kruskal(*clean)
    n = sum(len(g) for g in clean)
    spread = float(max(g.mean() for g in clean) - min(g.mean() for g in clean))
    return TestResult("kruskal", n, len(clean), spread, np.nan, np.nan,
                      float(h), float(len(clean) - 1), float(p))


# ------------------------------------------------------- multiple comparison

def benjamini_hochberg(pvals: Sequence[float]) -> np.ndarray:
    """BH-FDR adjusted p-values, returned in the input order.

    BH is used rather than Bonferroni because the tests in a screen share a
    common reference group and are therefore positively dependent, the
    condition under which BH controls FDR. On the 39-candidate screen BH
    calls 30 hits where Bonferroni calls 19-22.

    NaN p-values are passed through as NaN and excluded from the correction.
    """
    p = np.asarray(pvals, dtype=float)
    out = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    if not ok.any():
        return out
    sub = p[ok]
    n = len(sub)
    order = np.argsort(sub)
    ranked = sub[order]
    adj = ranked * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    result = np.empty(n)
    result[order] = np.minimum(adj, 1.0)
    out[ok] = result
    return out


def bonferroni(pvals: Sequence[float]) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = np.isfinite(p).sum()
    return np.minimum(p * n, 1.0)


def adjust(pvals: Sequence[float], method: str = "bh") -> np.ndarray:
    if method in ("bh", "fdr_bh"):
        return benjamini_hochberg(pvals)
    if method == "bonferroni":
        return bonferroni(pvals)
    if method == "none":
        return np.asarray(pvals, dtype=float)
    raise ValueError(f"unknown correction method {method!r}")


def stars(p: float, tiers=((1e-4, "****"), (1e-3, "***"),
                           (1e-2, "**"), (0.05, "*"))) -> str:
    if p is None or not np.isfinite(p):
        return ""
    for threshold, mark in tiers:
        if p < threshold:
            return mark
    return "ns"


# --------------------------------------------------------- variance structure

def variance_components(values: np.ndarray, biorep: np.ndarray) -> dict:
    """Split variance into between-biorep and within-biorep (barcode) parts.

    Returns the intraclass correlation (ICC -- the fraction of total variance
    attributable to the biological replicate) and the Kish design effect,
    which converts a nominal sample size into the effective one:

        n_eff = n / (1 + (m - 1) * ICC)      m = observations per biorep

    On this data ICC is about 0.05, so 10 barcode x biorep observations are
    worth roughly 8.3 independent ones. The penalty for pseudo-replication
    is real but small, because almost all the variance is between barcodes
    rather than between flasks.
    """
    v = np.asarray(values, dtype=float)
    g = np.asarray(biorep)
    ok = np.isfinite(v)
    v, g = v[ok], g[ok]
    levels = np.unique(g)
    if len(levels) < 2:
        return {"var_between": np.nan, "var_within": np.nan,
                "icc": np.nan, "n": len(v), "n_eff": float(len(v))}
    means = np.array([v[g == l].mean() for l in levels])
    withins = [v[g == l] for l in levels]
    var_between = float(means.var(ddof=1))
    var_within = float(np.mean([w.var(ddof=1) for w in withins if len(w) > 1])) \
        if any(len(w) > 1 for w in withins) else 0.0
    total = var_between + var_within
    icc = var_between / total if total > 0 else np.nan
    m = len(v) / len(levels)
    n_eff = len(v) / (1 + (m - 1) * icc) if np.isfinite(icc) else float(len(v))
    return {"var_between": var_between, "var_within": var_within,
            "icc": float(icc) if np.isfinite(icc) else np.nan,
            "n": int(len(v)), "n_eff": float(n_eff)}


TESTS = {
    "permutation": permutation_two_sample,
    "welch": welch,
    "mann_whitney": mann_whitney,
    "paired_t": paired_t,
    "permutation_paired": permutation_paired,
    "one_sample_t": one_sample,
    "permutation_one_sample": one_sample_permutation,
}
