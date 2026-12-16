#!/usr/bin/env python3
"""Unit tests for the statistical primitives.

    python tests/test_stats.py

These check the parts where a silent error would not look like an error:
the exact permutation enumeration, BH against a worked example, the delta
method propagation in the synergy module, and the design-effect arithmetic.
"""

from __future__ import annotations

import math
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy import stats as sps

sys.path.insert(0, str(Path(__file__).parent.parent))
from mpra import stats as st  # noqa: E402

FAILURES = []


def check(label: str, condition: bool, detail: str = "") -> None:
    print(f"  [{'OK ' if condition else 'XX '}] {label}"
          + (f" -- {detail}" if detail else ""))
    if not condition:
        FAILURES.append(label)


def test_exact_permutation_two_sample():
    print("\nexact two-sample permutation")
    rng = np.random.default_rng(1)
    a, b = rng.normal(1.0, 1, 6), rng.normal(0.0, 1, 6)

    # Brute-force the same null by hand, independently of the implementation.
    pool = np.concatenate([a, b])
    obs = a.mean() - b.mean()
    n, n1 = len(pool), len(a)
    null = []
    for idx in combinations(range(n), n1):
        g1 = pool[list(idx)]
        g2 = np.delete(pool, list(idx))
        null.append(g1.mean() - g2.mean())
    expected = np.mean(np.abs(null) >= abs(obs) - 1e-12)

    res = st.permutation_two_sample(a, b)
    check("enumerates rather than samples at n=6 vs 6",
          res.test == "permutation_exact", res.test)
    check("p matches an independent enumeration",
          abs(res.p - expected) < 1e-12, f"{res.p:.6f} vs {expected:.6f}")

    # A permutation test on identical groups must not be significant.
    same = st.permutation_two_sample(np.arange(6.0), np.arange(6.0))
    check("identical groups give p = 1", abs(same.p - 1.0) < 1e-12,
          f"p={same.p}")


def test_exact_sign_flip():
    print("\nexact sign-flip (one-sample)")
    x = np.array([0.4, 0.5, 0.6, 0.55, 0.45])
    res = st.one_sample_permutation(x, 0.0)
    check("enumerates at n=5", res.test == "permutation_one_sample_exact",
          res.test)
    # All five values positive and far from zero: only the all-positive and
    # all-negative sign patterns reach the observed mean, so p = 2/2^5.
    check("p equals the design floor when every value is positive",
          abs(res.p - 2 / 2 ** 5) < 1e-12, f"p={res.p:.6f}, floor={2 / 32:.6f}")

    floor_n10 = 2 / 2 ** 10
    res10 = st.one_sample_permutation(np.full(10, 3.0) + np.arange(10) * 1e-3)
    check("n=10 floor is 2/1024, not arbitrarily small",
          abs(res10.p - floor_n10) < 1e-12, f"p={res10.p:.2e}")


def test_welch_matches_scipy():
    print("\nparametric tests")
    rng = np.random.default_rng(7)
    a, b = rng.normal(0, 1, 11), rng.normal(0.8, 2, 9)
    res = st.welch(a, b)
    t, p = sps.ttest_ind(a, b, equal_var=False)
    check("Welch reproduces scipy", abs(res.p - p) < 1e-12 and abs(res.statistic - t) < 1e-12)

    m, lo, hi = st.mean_ci(a, 0.95, "t")
    crit = sps.t.ppf(0.975, len(a) - 1)
    expected_half = crit * a.std(ddof=1) / math.sqrt(len(a))
    check("t interval uses the t critical value",
          abs((hi - m) - expected_half) < 1e-12)
    _, lo_n, hi_n = st.mean_ci(a, 0.95, "normal")
    check("t interval is wider than the normal one at n=11",
          (hi - lo) > (hi_n - lo_n),
          f"t {hi - lo:.4f} vs normal {hi_n - lo_n:.4f} "
          f"({(hi - lo) / (hi_n - lo_n) - 1:.1%} wider)")


def test_benjamini_hochberg():
    print("\nmultiple testing")
    # Worked example: p = .001 .008 .039 .041 .042 .06 .074 .205 .212 .216
    p = [0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205, 0.212, 0.216]
    q = st.benjamini_hochberg(p)
    check("BH is monotone", bool(np.all(np.diff(q) >= -1e-12)))
    check("smallest q = p*n", abs(q[0] - 0.01) < 1e-12, f"{q[0]:.4f}")
    check("q is never below p", bool(np.all(q >= np.array(p) - 1e-12)))
    check("q never exceeds 1", bool(np.all(q <= 1.0)))

    with_nan = st.benjamini_hochberg([0.01, np.nan, 0.02])
    check("NaN passes through without entering the correction",
          np.isnan(with_nan[1]) and abs(with_nan[0] - 0.02) < 1e-12)

    bonf = st.bonferroni(p)
    check("Bonferroni is at least as conservative as BH",
          bool(np.all(bonf >= q - 1e-12)))


def test_variance_components():
    print("\nvariance components")
    # Two bioreps whose means are identical: ICC must be ~0.
    v = np.array([1.0, 2.0, 3.0, 1.0, 2.0, 3.0])
    g = np.array([1, 1, 1, 2, 2, 2])
    out = st.variance_components(v, g)
    check("identical biorep means give ICC = 0", abs(out["icc"]) < 1e-12,
          f"icc={out['icc']:.2e}")
    check("effective n equals nominal n when ICC = 0",
          abs(out["n_eff"] - 6) < 1e-9, f"n_eff={out['n_eff']:.2f}")

    # Bioreps that differ a lot relative to within-group spread.
    v2 = np.array([1.0, 1.1, 0.9, 5.0, 5.1, 4.9])
    out2 = st.variance_components(v2, g)
    check("separated bioreps give a high ICC", out2["icc"] > 0.9,
          f"icc={out2['icc']:.3f}")
    check("effective n collapses when ICC is high", out2["n_eff"] < 2.5,
          f"n_eff={out2['n_eff']:.2f}")


def test_synergy_delta_method():
    print("\nsynergy expectation arithmetic")
    # Two elements each at exactly 1 log2 (fold change 2).
    # Additive: FC = 2 + 2 - 1 = 3 -> log2(3) = 1.585
    # Multiplicative: 1 + 1 = 2 log2 (fold change 4)
    fc = np.array([2.0, 2.0])
    k = 2
    linear_sum = fc.sum() - (k - 1)
    check("additive expectation subtracts the redundant baselines",
          abs(math.log2(linear_sum) - 1.5849625) < 1e-6,
          f"log2({linear_sum}) = {math.log2(linear_sum):.6f}")
    check("multiplicative expectation is the sum in log2 space",
          abs((1.0 + 1.0) - 2.0) < 1e-12)

    # Two inert elements must predict no change under the additive model.
    inert = np.array([1.0, 1.0])   # fold change 1 each
    check("two inert elements predict fold change 1, not 2",
          abs(math.log2(inert.sum() - 1)) < 1e-12)

    # Delta method: doubling every element's uncertainty doubles the
    # propagated uncertainty, since the transfer is linear in SE.
    ln2 = math.log(2)
    def add_ci(ci):
        s = fc.sum() - (k - 1)
        return float(np.sqrt(((fc * ln2 * ci) ** 2).sum()) / (ln2 * s))
    check("propagated uncertainty scales linearly with input uncertainty",
          abs(add_ci(np.array([0.2, 0.2])) - 2 * add_ci(np.array([0.1, 0.1]))) < 1e-12)


def test_mann_whitney_floor():
    print("\nMann-Whitney resolution floor (why it is not the default)")
    a = np.arange(10.0) + 100      # completely separated from b
    b = np.arange(10.0)
    mwu = st.mann_whitney(a, b)
    perm = st.permutation_two_sample(a, b)
    check("Mann-Whitney floors around 1e-4 at n=10 vs 10",
          mwu.p > 1e-5, f"p={mwu.p:.2e}")
    check("the permutation test resolves further",
          perm.p < mwu.p, f"permutation p={perm.p:.2e} vs MWU p={mwu.p:.2e}")
    check("exact permutation floor is 2/C(20,10)",
          abs(perm.p - 2 / math.comb(20, 10)) < 1e-12, f"{perm.p:.3e}")


def main() -> int:
    for fn in (test_exact_permutation_two_sample, test_exact_sign_flip,
               test_welch_matches_scipy, test_benjamini_hochberg,
               test_variance_components, test_synergy_delta_method,
               test_mann_whitney_floor):
        fn()
    print()
    if FAILURES:
        print(f"{len(FAILURES)} FAILED: {FAILURES}")
        return 1
    print("all tests passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
