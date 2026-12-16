"""Additivity of combined elements.

A combination of regulatory elements can be compared against two different
null models, and they are not interchangeable:

  additive         effects add in linear fold-change space. Expected
                   fold change = sum(FC_i) - (n - 1), subtracting the n-1
                   redundant baselines so that combining two inert elements
                   predicts FC = 1 rather than FC = 2.
                   Expected log2 = log2(sum(FC_i) - (n - 1)).

  multiplicative   effects add in log2 space, i.e. each element multiplies
                   the output of the others.
                   Expected log2 = sum(log2 FC_i) = sum(R_i).

The legacy enhancer_synergy.py computed both; mpra_analysis_v3.py kept only
the additive one. Both are reported here, because which model a combination
exceeds is the actual result: beating the additive model but not the
multiplicative one means something different from beating both.

Uncertainty on the additive expectation is propagated by the delta method.
For E = log2(S - (n-1)) with S = sum(FC_i), each element contributes
dE/dFC_i = 1 / (ln2 * (S - (n-1))), so in log2 units

    SE(E) = sqrt( sum_i ( FC_i * ln2 * SE(R_i) )^2 ) / ( ln2 * (S - (n-1)) )

using SE(FC_i) = FC_i * ln2 * SE(R_i) for the log-to-linear transfer.
Multiplicative uncertainty is the simpler sqrt(sum(SE_i^2)).

Classification is by interval overlap rather than by a test, because the
observed and expected values are not independent samples: the elements
contributing to the expectation are measured in the same libraries as the
combination.
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd
from scipy import stats as sps

from .config import RunConfig

LN2 = math.log(2)


def _mean_se(values: np.ndarray, level: float, method: str) -> tuple[float, float, float]:
    v = np.asarray([x for x in values if np.isfinite(x)], dtype=float)
    n = len(v)
    if n == 0:
        return (np.nan, np.nan, 0)
    if n == 1:
        return (float(v[0]), np.nan, 1)
    se = float(v.std(ddof=1) / np.sqrt(n))
    crit = sps.t.ppf(0.5 + level / 2, n - 1) if method == "t" \
        else sps.norm.ppf(0.5 + level / 2)
    return (float(v.mean()), se * crit, n)


def _classify(obs: float, obs_ci: float, exp: float, exp_ci: float) -> str:
    """Interval-overlap verdict, not a test."""
    if not all(np.isfinite([obs, obs_ci, exp, exp_ci])):
        return "indeterminate"
    if obs - obs_ci > exp + exp_ci:
        return "exceeds"
    if obs + obs_ci < exp - exp_ci:
        return "falls short of"
    return "consistent with"


def run(cfg: RunConfig, activity: pd.DataFrame) -> pd.DataFrame:
    """Evaluate every [[synergy]] block declared in the config."""
    specs = cfg.raw.get("synergy", [])
    if not specs:
        return pd.DataFrame()

    value = cfg.stats["value_column"]
    if not value.startswith("R"):
        print(f"  note: synergy is defined on baseline-normalised activity; "
              f"stats.value_column is {value!r}. Using it as given.")

    df = activity.copy()
    if cfg.stats["quality_filter"] == "pass":
        df = df[df.quality == "pass"]
    df = df[np.isfinite(df[value])]

    level, ci_method = cfg.stats["ci_level"], cfg.stats["ci_method"]
    rows = []
    for spec in specs:
        sub = df[df.promoter == spec["promoter"]] if "promoter" in spec else df
        obs_vals = sub.loc[sub.cre == spec["combination"], value].to_numpy(float)
        obs, obs_ci, n_obs = _mean_se(obs_vals, level, ci_method)
        if n_obs == 0:
            print(f"  warning: synergy {spec['id']!r}: combination "
                  f"{spec['combination']!r} not found; skipped")
            continue

        elems, missing = [], []
        for e in spec["elements"]:
            v = sub.loc[sub.cre == e, value].to_numpy(float)
            if len(v) == 0:
                missing.append(e)
                continue
            m, ci, n = _mean_se(v, level, ci_method)
            elems.append({"cre": e, "mean": m, "ci": ci, "n": n})
        if missing:
            print(f"  warning: synergy {spec['id']!r}: element(s) {missing} "
                  f"not found; skipped")
            continue

        k = len(elems)
        fc = np.array([2 ** e["mean"] for e in elems])
        ci_log = np.array([e["ci"] for e in elems])
        linear_sum = float(fc.sum() - (k - 1))

        if linear_sum <= 0:
            add_exp, add_ci = np.nan, np.nan
        else:
            add_exp = math.log2(linear_sum)
            fc_se = fc * LN2 * ci_log           # CI transferred into linear space
            add_ci = float(np.sqrt((fc_se ** 2).sum()) / (LN2 * linear_sum))

        mult_exp = float(sum(e["mean"] for e in elems))
        mult_ci = float(np.sqrt((ci_log ** 2).sum()))

        rows.append({
            "id": spec["id"],
            "promoter": spec.get("promoter", ""),
            "combination": spec["combination"],
            "elements": "+".join(e["cre"] for e in elems),
            "n_observed": n_obs,
            "observed_log2": obs, "observed_ci95": obs_ci,
            "observed_fold_change": 2 ** obs,
            "additive_expected_log2": add_exp, "additive_ci95": add_ci,
            "multiplicative_expected_log2": mult_exp,
            "multiplicative_ci95": mult_ci,
            "vs_additive": _classify(obs, obs_ci, add_exp, add_ci),
            "vs_multiplicative": _classify(obs, obs_ci, mult_exp, mult_ci),
            "observed_minus_additive": obs - add_exp,
            "observed_minus_multiplicative": obs - mult_exp,
        })

    out = pd.DataFrame(rows)
    for r in out.itertuples():
        print(f"  {r.id:<28} observed {r.observed_log2:+.3f}  "
              f"additive {r.additive_expected_log2:+.3f} ({r.vs_additive})  "
              f"multiplicative {r.multiplicative_expected_log2:+.3f} "
              f"({r.vs_multiplicative})")
    return out


def write(cfg: RunConfig, results: pd.DataFrame) -> str | None:
    if results is None or results.empty:
        return None
    path = cfg.out("synergy.tsv")
    results.to_csv(path, sep="\t", index=False, float_format="%.6g")
    print(f"  wrote {path}")
    return str(path)


def figure(cfg: RunConfig, results: pd.DataFrame) -> list[str]:
    """Observed against both expectations, one group of bars per combination."""
    if results is None or results.empty:
        return []
    import matplotlib.pyplot as plt
    from .style import save, set_style

    set_style(cfg)
    n = len(results)
    fig, axes = plt.subplots(1, n, figsize=(4.2 * n, 5), squeeze=False)
    for ax, r in zip(axes[0], results.itertuples()):
        labels = ["observed", "additive\nexpected", "multiplicative\nexpected"]
        means = [r.observed_log2, r.additive_expected_log2,
                 r.multiplicative_expected_log2]
        cis = [r.observed_ci95, r.additive_ci95, r.multiplicative_ci95]
        colors = ["#2166ac", "#999999", "#cccccc"]
        ax.bar(range(3), means, yerr=np.abs(cis), color=colors,
               edgecolor="black", linewidth=0.6, capsize=4, width=0.6)
        ax.axhline(0, color="black", lw=0.8)
        ax.set_xticks(range(3))
        ax.set_xticklabels(labels, fontsize=8)
        ax.set_ylabel(f"{cfg.stats['value_column']} (log2)")
        ax.set_title(f"{r.combination}\n= {r.elements}\n"
                     f"vs additive: {r.vs_additive}", fontsize=9)
    fig.suptitle("Combination against additive and multiplicative nulls "
                 "(95% CI, t)", fontweight="bold")
    fig.tight_layout()
    return save(fig, cfg, "result_synergy")
