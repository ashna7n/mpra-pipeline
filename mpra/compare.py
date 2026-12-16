"""Ad-hoc comparisons between two groups of constructs.

`contrasts.py` evaluates the questions a run declares up front. This module
does the other thing: compare any two groups you point at, right now,
without editing a config. It is what the interactive notebook calls, and it
lives in the package rather than in the notebook so that an exploratory
comparison and a declared contrast are computed by the same code.

Two decisions are made explicitly rather than by default, because both were
open questions on this data:

  aggregation   what counts as one observation
  test          which test that choice then licenses

`advise()` answers both and says why. `run()` carries out the comparison it
recommends, or whatever you override it with.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import Sequence

import numpy as np
import pandas as pd
from scipy import stats as sps

from . import stats as st

# How observations can be collapsed before testing. The trade-off is power
# against independence, and neither extreme is right for 5 barcodes x 2
# biological replicates.
AGGREGATIONS = {
    "barcode": (
        "barcode x biorep",
        "Every barcode in every replicate is one observation (n = barcodes x "
        "bioreps). Most power. Barcodes within a flask are not independent "
        "draws, so the nominal n overstates precision -- the design effect "
        "below quantifies by how much."),
    "barcode_mean": (
        "barcode, averaged over bioreps",
        "Each barcode contributes once, averaged across replicates "
        "(n = barcodes). Removes replicate-to-replicate noise while keeping "
        "the barcode spread, which on this data is the dominant and "
        "reproducible source of variation."),
    "biorep": (
        "biorep",
        "Each biological replicate contributes one number, averaged over its "
        "barcodes (n = bioreps). The only fully independent unit, and with "
        "two replicates it has almost no power. Use it to check that a "
        "result is not an artefact of one flask, not as the primary test."),
}


@dataclass
class Advice:
    """What to compute, and the reasoning that led there."""

    test: str
    aggregation: str
    paired: bool
    reasons: list[str] = field(default_factory=list)
    cautions: list[str] = field(default_factory=list)
    n_a: int = 0
    n_b: int = 0
    n_bioreps: int = 0
    icc: float = float("nan")
    n_effective: float = float("nan")
    p_floor: float = float("nan")
    normality_p: float = float("nan")
    excess_kurtosis: float = float("nan")

    def summary(self) -> str:
        lines = [f"**{self.test}**, on {AGGREGATIONS[self.aggregation][0]} "
                 f"observations (n = {self.n_a}"
                 + (f" vs {self.n_b}" if self.n_b else "") + ")"]
        if self.reasons:
            lines += [""] + [f"- {r}" for r in self.reasons]
        if self.cautions:
            lines += ["", "**Caveats**"] + [f"- {c}" for c in self.cautions]
        return "\n".join(lines)


def aggregate(df: pd.DataFrame, value: str, how: str) -> pd.DataFrame:
    """Collapse an activity frame to the chosen unit of observation."""
    if how not in AGGREGATIONS:
        raise ValueError(f"aggregation must be one of {sorted(AGGREGATIONS)}")
    d = df[np.isfinite(df[value])].copy()
    if how == "barcode":
        return d
    if how == "barcode_mean":
        keys = [k for k in ("barcode_id", "plasmid_id", "promoter", "cre",
                            "role", "treatment") if k in d.columns]
        out = d.groupby(keys, dropna=False, as_index=False)[value].mean()
        out["biorep"] = -1          # no longer a per-replicate quantity
        return out
    keys = [k for k in ("plasmid_id", "promoter", "cre", "role", "biorep",
                        "treatment") if k in d.columns]
    out = d.groupby(keys, dropna=False, as_index=False)[value].mean()
    out["barcode_id"] = out.plasmid_id.astype(str) + "-mean"
    return out


def _pairable(a: pd.DataFrame, b: pd.DataFrame) -> list[str]:
    """Pairing keys shared by both groups, or [] if they cannot be paired.

    Two groups are pairable only when the same physical observation appears
    in both -- the same barcode in the same flask, as in drug versus
    vehicle. Different plasmids carry different barcodes, so a construct
    against a reference construct has nothing to pair on, however tempting
    the equal group sizes look.
    """
    if "barcode_id" not in a.columns or "barcode_id" not in b.columns:
        return []
    shared = set(a.barcode_id) & set(b.barcode_id)
    if not shared or len(shared) < min(len(a.barcode_id.unique()),
                                       len(b.barcode_id.unique())) * 0.8:
        return []
    keys = ["barcode_id"]
    if "biorep" in a.columns and "biorep" in b.columns:
        keys.append("biorep")
    if "treatment" in a.columns and a.treatment.nunique() == 1 \
            and b.treatment.nunique() == 1:
        return keys
    return keys


def advise(df_a: pd.DataFrame, df_b: pd.DataFrame | None, value: str,
           aggregation: str = "barcode", alpha: float = 0.05,
           n_permutations: int = 20000) -> Advice:
    """Recommend a test for these two groups, with the reasoning."""
    a = aggregate(df_a, value, aggregation)
    b = aggregate(df_b, value, aggregation) if df_b is not None else None

    reasons: list[str] = []
    cautions: list[str] = []

    va = a[value].to_numpy(float)
    vb = b[value].to_numpy(float) if b is not None else np.array([])
    n_a, n_b = len(va), len(vb)

    bioreps = set()
    for frame in (df_a, df_b):
        if frame is not None and "biorep" in frame.columns:
            bioreps |= set(frame.biorep.unique())
    n_bioreps = len(bioreps)

    # -- shape of the data, which decides parametric vs distribution-free
    pooled = np.concatenate([
        va - va.mean() if n_a else va,
        vb - vb.mean() if n_b else vb])
    normality_p, kurt = np.nan, np.nan
    if len(pooled) >= 8:
        kurt = float(sps.kurtosis(pooled))
        # scipy warns that the kurtosis test is unreliable below n=20. That
        # is true and already accounted for: the p-value is used only as a
        # soft signal alongside the kurtosis value itself, never as a gate.
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            try:
                normality_p = float(sps.normaltest(pooled).pvalue)
            except ValueError:
                normality_p = np.nan

    paired_keys = _pairable(a, b) if b is not None else []
    paired = bool(paired_keys)

    if b is None:
        test = "permutation_one_sample"
        reasons.append("One group, so the comparison is against a fixed value "
                       "(normally 0 on baseline-normalised activity).")
        p_floor = 2 / 2 ** n_a if 2 <= n_a <= 22 else 1 / (n_permutations + 1)
    elif paired:
        test = "permutation_paired"
        reasons.append(f"The same observations appear in both groups "
                       f"(matched on {', '.join(paired_keys)}), so the "
                       f"comparison is paired and each pair is its own "
                       f"control.")
        n_pairs = len(set(a.barcode_id) & set(b.barcode_id))
        p_floor = 2 / 2 ** n_pairs if 2 <= n_pairs <= 22 \
            else 1 / (n_permutations + 1)
    else:
        test = "permutation"
        reasons.append("The two groups are different constructs carrying "
                       "different barcodes, so there is nothing to pair on; "
                       "this is a two-sample comparison.")
        from math import comb
        p_floor = (2 / comb(n_a + n_b, n_a)
                   if 0 < n_a + n_b <= 40 else 1 / (n_permutations + 1))

    if np.isfinite(kurt) and kurt > 2:
        reasons.append(f"Excess kurtosis of the pooled residual is "
                       f"{kurt:.1f} (normal is 0), so a permutation test is "
                       f"used rather than a t-test. Welch's t is reported "
                       f"beside it for comparison.")
    elif np.isfinite(normality_p) and normality_p > 0.05:
        reasons.append("The residual is consistent with normality here, so "
                       "the permutation and t-test p-values should agree "
                       "closely. Permutation is still the default because it "
                       "assumes less.")

    # -- pseudo-replication
    icc, n_eff = np.nan, float(n_a)
    if aggregation == "barcode" and "biorep" in df_a.columns \
            and df_a.biorep.nunique() >= 2:
        vc = st.variance_components(
            df_a[value].to_numpy(float), df_a.biorep.to_numpy())
        icc, n_eff = vc["icc"], vc["n_eff"]
        if np.isfinite(icc):
            cautions.append(
                f"Barcodes within a replicate are not independent. The "
                f"intraclass correlation is {icc:.3f}, so {n_a} nominal "
                f"observations are worth about {n_eff:.1f} independent ones.")

    if n_bioreps < 2:
        cautions.append("Only one biological replicate is represented, so no "
                        "result here can be separated from a flask effect.")
    elif n_bioreps == 2:
        cautions.append("With two biological replicates, replicate-level "
                        "variance is estimated from two numbers. Check that "
                        "the effect has the same sign in both before "
                        "believing it.")

    if np.isfinite(p_floor):
        cautions.append(f"The smallest p this design can produce is "
                        f"{p_floor:.1e}. A result reported at that value "
                        f"means 'as extreme as the design permits', not an "
                        f"exact probability.")

    if min(n_a, n_b or n_a) < 5:
        cautions.append(f"Small group (n = {min(n_a, n_b or n_a)}). The "
                        f"confidence interval will be wide and the test has "
                        f"little power.")

    if aggregation == "biorep" and n_bioreps <= 2:
        cautions.append("Aggregating to biological replicate leaves n = 2 per "
                        "group. This is the honest unit but it will almost "
                        "never reach significance; treat it as a consistency "
                        "check.")

    return Advice(test=test, aggregation=aggregation, paired=paired,
                  reasons=reasons, cautions=cautions, n_a=n_a, n_b=n_b,
                  n_bioreps=n_bioreps, icc=icc, n_effective=n_eff,
                  p_floor=p_floor, normality_p=normality_p,
                  excess_kurtosis=kurt)


def run(df_a: pd.DataFrame, df_b: pd.DataFrame | None, value: str,
        label_a: str = "A", label_b: str = "B",
        aggregation: str = "barcode", test: str | None = None,
        mu: float = 0.0, ci_level: float = 0.95, ci_method: str = "t",
        n_permutations: int = 20000, seed: int = 0) -> dict:
    """Compare two groups. Returns the result plus the advice behind it."""
    advice = advise(df_a, df_b, value, aggregation,
                    n_permutations=n_permutations)
    chosen = test or advice.test

    a = aggregate(df_a, value, aggregation)
    b = aggregate(df_b, value, aggregation) if df_b is not None else None
    va = a[value].to_numpy(float)
    vb = b[value].to_numpy(float) if b is not None else None

    if chosen in ("permutation_one_sample", "one_sample_t"):
        res = (st.one_sample_permutation(va, mu, n_permutations, seed,
                                         ci_level, ci_method)
               if chosen.startswith("permutation")
               else st.one_sample(va, mu, ci_level, ci_method))
        alt_res = st.one_sample(va, mu, ci_level, ci_method)
    elif chosen in ("permutation_paired", "paired_t"):
        merged = a.merge(b, on=[k for k in ("barcode_id", "biorep")
                                if k in a.columns and k in b.columns],
                         suffixes=("_a", "_b"))
        pa = merged[f"{value}_a"].to_numpy(float)
        pb = merged[f"{value}_b"].to_numpy(float)
        res = (st.permutation_paired(pa, pb, n_permutations, seed,
                                     ci_level, ci_method)
               if chosen.startswith("permutation")
               else st.paired_t(pa, pb, ci_level, ci_method))
        alt_res = st.paired_t(pa, pb, ci_level, ci_method)
    else:
        res = (st.permutation_two_sample(va, vb, n_permutations, seed,
                                         ci_level, ci_method)
               if chosen.startswith("permutation")
               else st.TESTS[chosen](va, vb, level=ci_level,
                                     ci_method=ci_method))
        alt_res = st.welch(va, vb, ci_level, ci_method)

    mean_a = st.mean_ci(va, ci_level, ci_method)
    mean_b = st.mean_ci(vb, ci_level, ci_method) if vb is not None \
        else (np.nan, np.nan, np.nan)

    return {
        "label_a": label_a, "label_b": label_b,
        "value_column": value, "aggregation": aggregation,
        "test": res.test, "paired": advice.paired,
        "n_a": advice.n_a, "n_b": advice.n_b, "n_bioreps": advice.n_bioreps,
        "mean_a": mean_a[0], "ci_low_a": mean_a[1], "ci_high_a": mean_a[2],
        "mean_b": mean_b[0], "ci_low_b": mean_b[1], "ci_high_b": mean_b[2],
        "estimate": res.estimate, "ci_low": res.ci_low, "ci_high": res.ci_high,
        "fold_change": 2 ** res.estimate if np.isfinite(res.estimate) else np.nan,
        "p": res.p, "p_parametric": alt_res.p,
        "p_floor": advice.p_floor,
        "icc_biorep": advice.icc, "n_effective": advice.n_effective,
        "excess_kurtosis": advice.excess_kurtosis,
        "_advice": advice,
    }


def run_many(comparisons: Sequence[dict], fdr_method: str = "bh") -> pd.DataFrame:
    """Collect several comparisons and correct across them together.

    Correcting only at the end matters: p-values become interpretable as a
    set once you have decided how many comparisons the set contains, and
    adding one more comparison changes every q-value in it.
    """
    if not comparisons:
        return pd.DataFrame()
    rows = [{k: v for k, v in c.items() if not k.startswith("_")}
            for c in comparisons]
    out = pd.DataFrame(rows)
    out["q"] = st.adjust(out["p"].to_numpy(), fdr_method)
    out["stars"] = [st.stars(q) for q in out["q"]]
    cols = ["label_a", "label_b", "aggregation", "test", "n_a", "n_b",
            "mean_a", "mean_b", "estimate", "ci_low", "ci_high",
            "fold_change", "p", "q", "stars", "p_parametric", "p_floor",
            "icc_biorep", "n_effective", "excess_kurtosis", "value_column",
            "paired", "n_bioreps"]
    return out[[c for c in cols if c in out.columns]]
