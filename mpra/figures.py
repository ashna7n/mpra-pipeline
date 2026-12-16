"""Stage 6 -- figures.

Two sets. QC figures are produced on every run and are diagnostic: they
exist so that a problem is seen before it reaches a result. Result figures
are driven by the same contrast declarations as the statistics, so a panel
cannot drift out of sync with the test behind it.

Error bars are 95% confidence intervals from the t distribution, and
significance marks come from the adjusted p-value, never the raw one.
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd
from scipy import stats as sps

import matplotlib.pyplot as plt

from . import stats as st
from .config import RunConfig
from .contrasts import _mask as _select_mask
from .style import (BR_COLOR, QUALITY_COLOR, lighten, promoter_color, save,
                    set_style)


# ------------------------------------------------------------- QC figures

def qc_figures(cfg: RunConfig, tables: dict, activity: pd.DataFrame) -> list[str]:
    set_style(cfg)
    written: list[str] = []
    written += _fig_depth(cfg, tables, activity)
    written += _fig_replicates(cfg, tables, activity)
    written += _fig_barcode_effect(cfg, activity)
    return written


def _fig_depth(cfg, tables, activity) -> list[str]:
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))

    d = tables.get("library_depth", pd.DataFrame())
    if not d.empty:
        ax = axes[0]
        order = d.sort_values(["assay", "biorep", "techrep"])
        colors = ["#2166ac" if a == "DNA" else "#d6604d" for a in order.assay]
        ax.bar(range(len(order)), order.total_reads_assigned / 1e6, color=colors)
        ax.set_xticks(range(len(order)))
        ax.set_xticklabels(order.sample_id, rotation=70, ha="right", fontsize=7)
        ax.set_ylabel("assigned reads (millions)")
        ax.set_title("Library depth (blue DNA, red RNA)")

    ax = axes[1]
    for assay, color in (("dna_count", "#2166ac"), ("rna_count", "#d6604d")):
        v = activity[assay]
        v = v[v > 0]
        if len(v):
            ax.hist(np.log10(v), bins=40, alpha=0.55, color=color,
                    label=assay.replace("_count", "").upper())
    for floor, ls in ((cfg.qc["min_dna_count"], "--"), (cfg.qc["min_rna_count"], ":")):
        if floor > 0:
            ax.axvline(np.log10(floor), color="black", ls=ls, lw=1)
    ax.set_xlabel("log10(pooled count per barcode)")
    ax.set_ylabel("barcodes")
    ax.set_title("Pooled depth, with floors\n(floors flag, they do not drop)")
    ax.legend(fontsize=8)

    j = tables.get("jackpot", pd.DataFrame())
    if not j.empty:
        ax = axes[2]
        col = [c for c in j.columns if c.startswith("top")][0]
        colors = ["#d6604d" if f else "#2166ac" for f in j.flag]
        ax.bar(range(len(j)), j[col], color=colors)
        ax.axhline(cfg.qc["jackpot_warn_fraction"], color="black", ls="--", lw=1)
        ax.set_xticks(range(len(j)))
        ax.set_xticklabels(j.sample_id, rotation=70, ha="right", fontsize=7)
        ax.set_ylabel(col.replace("_", " "))
        ax.set_title(f"Jackpotting (warn above "
                     f"{cfg.qc['jackpot_warn_fraction']:.0%})")

    fig.suptitle(f"{cfg.run_id}: depth and pool composition", fontweight="bold")
    fig.tight_layout()
    return save(fig, cfg, "qc_01_depth")


def _fig_replicates(cfg, tables, activity) -> list[str]:
    value = cfg.stats["value_column"]
    tr = tables.get("techrep_correlation", pd.DataFrame())
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))

    ax = axes[0]
    if not tr.empty:
        for i, assay in enumerate(sorted(tr.assay.unique())):
            sub = tr[tr.assay == assay]
            ax.scatter(np.full(len(sub), i) + np.random.default_rng(0)
                       .normal(0, 0.05, len(sub)), sub.pearson_r,
                       s=40, color="#2166ac" if assay == "DNA" else "#d6604d")
        ax.set_xticks(range(tr.assay.nunique()))
        ax.set_xticklabels(sorted(tr.assay.unique()))
        ax.set_ylim(min(0.9, tr.pearson_r.min() - 0.02), 1.001)
        ax.set_ylabel("Pearson r (log2 CPM)")
        ax.set_title(f"Technical replicate agreement\n"
                     f"(floor {cfg.qc['lcpm_min_count']} counts)")

    ax = axes[1]
    piv = activity.pivot_table(index="barcode_id", columns="biorep", values=value)
    qual = activity.groupby("barcode_id").quality.apply(
        lambda s: "pass" if (s == "pass").all() else "low_depth")
    if piv.shape[1] >= 2:
        b1, b2 = piv.columns[0], piv.columns[1]
        sub = piv[[b1, b2]].dropna()
        colors = [QUALITY_COLOR.get(qual.get(i, "pass"), "#777") for i in sub.index]
        ax.scatter(sub[b1], sub[b2], s=18, c=colors, alpha=0.75,
                   edgecolors="none")
        lim = [min(sub.min()) - 0.3, max(sub.max()) + 0.3]
        ax.plot(lim, lim, "r--", lw=0.8)
        ax.set_xlim(lim)
        ax.set_ylim(lim)
        r = sps.pearsonr(sub[b1], sub[b2]).statistic
        ax.set_xlabel(f"{value}, biorep {b1}")
        ax.set_ylabel(f"{value}, biorep {b2}")
        ax.set_title(f"Biological replicate agreement\nr={r:.3f}, "
                     f"n={len(sub)} (red = low depth)")

    ax = axes[2]
    br = tables.get("biorep_correlation", pd.DataFrame())
    if not br.empty:
        per = br[br.promoter != "(all)"]
        if not per.empty:
            ax.barh(range(len(per)), per.pearson_r,
                    color=[promoter_color(p) for p in per.promoter])
            ax.set_yticks(range(len(per)))
            ax.set_yticklabels(per.promoter, fontsize=8)
            ax.set_xlim(min(0.5, per.pearson_r.min() - 0.05), 1.0)
            ax.set_xlabel("Pearson r between bioreps")
            ax.set_title("Biorep agreement by promoter")

    fig.suptitle(f"{cfg.run_id}: replicate structure", fontweight="bold")
    fig.tight_layout()
    return save(fig, cfg, "qc_02_replicates")


def _fig_barcode_effect(cfg, activity) -> list[str]:
    """The panel that decides whether barcodes are noise or fixed effects."""
    value = cfg.stats["value_column"]
    df = activity[(activity.quality == "pass") & np.isfinite(activity[value])]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))

    piv = df.pivot_table(index=["plasmid_id", "barcode_id"], columns="biorep",
                         values=value).dropna()
    ax = axes[0]
    if piv.shape[1] >= 2 and len(piv) >= 3:
        b1, b2 = piv.columns[0], piv.columns[1]
        dev = piv.sub(piv.groupby("plasmid_id").transform("mean"))
        ax.scatter(dev[b1], dev[b2], s=16, alpha=0.6, color="#2166ac",
                   edgecolors="none")
        lim = float(np.abs(dev[[b1, b2]].to_numpy()).max()) * 1.08
        ax.plot([-lim, lim], [-lim, lim], "r--", lw=0.8)
        ax.axhline(0, color="#bbb", lw=0.6)
        ax.axvline(0, color="#bbb", lw=0.6)
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        r = sps.pearsonr(dev[b1], dev[b2]).statistic
        ax.set_xlabel(f"barcode deviation, biorep {b1}")
        ax.set_ylabel(f"barcode deviation, biorep {b2}")
        ax.set_title(f"Barcode offsets reproduce: r={r:.3f}\n"
                     f"(r~0 would mean the spread is noise)")

    ax = axes[1]
    grouped = df.groupby(["plasmid_id", "biorep", "treatment"], dropna=False)
    resid = df[value] - grouped[value].transform("mean")
    resid = resid[grouped[value].transform("size") > 1].dropna()
    if len(resid) >= 8:
        sps.probplot(resid, dist="norm", plot=ax)
        ax.get_lines()[0].set(marker="o", markersize=3, alpha=0.6,
                              color="#2166ac", linestyle="none")
        ax.get_lines()[1].set(color="red", lw=1)
        ax.set_title(f"Within-construct residual QQ\n"
                     f"excess kurtosis {sps.kurtosis(resid):.1f}, "
                     f"skew {sps.skew(resid):+.2f}")
        ax.set_ylabel("observed residual (log2)")

    ax = axes[2]
    rng_cut = cfg.qc["barcode_heterogeneity_log2_range"]
    per = df.groupby("plasmid_id")[value].agg(["min", "max", "mean"])
    per["range"] = per["max"] - per["min"]
    per = per.sort_values("range", ascending=False).head(15)[::-1]
    colors = ["#d6604d" if r > rng_cut else "#2166ac" for r in per["range"]]
    ax.barh(range(len(per)), per["range"], color=colors)
    ax.axvline(rng_cut, color="black", ls="--", lw=1)
    ax.set_yticks(range(len(per)))
    ax.set_yticklabels(per.index, fontsize=7)
    ax.set_xlabel("barcode activity range within construct (log2)")
    ax.set_title(f"Most heterogeneous constructs\n(red above {rng_cut} log2)")

    fig.suptitle(f"{cfg.run_id}: is the within-construct spread noise or signal?",
                 fontweight="bold")
    fig.tight_layout()
    return save(fig, cfg, "qc_03_barcode_effect")


# --------------------------------------------------------- result figures

def result_figures(cfg: RunConfig, activity: pd.DataFrame,
                   results: pd.DataFrame) -> list[str]:
    set_style(cfg)
    if results is None or results.empty:
        return []
    written = []
    for spec in cfg.contrasts:
        sub = results[results.contrast == spec["id"]]
        if sub.empty:
            continue
        if spec.get("figure", "auto") == "none":
            continue
        if spec["kind"] == "two_sample" and len(sub) > 8:
            written += _fig_screen(cfg, spec, sub)
        else:
            written += _fig_bars(cfg, spec, activity, sub)
    return written


def _fig_screen(cfg, spec, sub) -> list[str]:
    """Waterfall plus volcano for a many-group screen."""
    sub = sub.sort_values("estimate").reset_index(drop=True)
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.4),
                             gridspec_kw={"width_ratios": [2, 1]})

    ax = axes[0]
    colors = ["#d6604d" if c else "#cccccc" for c in sub.called]
    ax.bar(range(len(sub)), sub.estimate, color=colors, edgecolor="black",
           linewidth=0.3)
    err = np.vstack([sub.estimate - sub.ci_low, sub.ci_high - sub.estimate])
    ax.errorbar(range(len(sub)), sub.estimate, yerr=np.abs(err), fmt="none",
                ecolor="black", elinewidth=0.6, capsize=2)
    inverted = bool(sub.get("positive_control_inverted",
                            pd.Series([False])).fillna(False).any())
    if sub.effect_floor.notna().any():
        label = "effect floor (control INVERTED -- not applied)" if inverted \
            else "effect floor"
        ax.axhline(sub.effect_floor.dropna().iloc[0],
                   color="#d6604d" if inverted else "#2166ac",
                   ls=":" if inverted else "--", lw=1.2, label=label)
        ax.legend(fontsize=8)
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(range(len(sub)))
    ax.set_xticklabels(sub.group, rotation=90, fontsize=6)
    ax.set_ylabel("effect vs reference (log2)")
    ax.set_title(f"{spec['id']}: {int(sub.called.sum())} of {len(sub)} called "
                 f"(95% CI, t)")

    ax = axes[1]
    q = sub["q_used"].replace(0, np.nan)
    ax.scatter(sub.estimate, -np.log10(q), s=30, c=colors,
               edgecolors="black", linewidth=0.3)
    ax.axhline(-np.log10(cfg.stats["alpha"]), color="black", ls="--", lw=0.8)
    ax.axvline(0, color="#bbb", lw=0.6)
    for r in sub[sub.called].itertuples():
        if np.isfinite(r.q_used) and r.q_used > 0:
            ax.annotate(r.group, (r.estimate, -np.log10(r.q_used)),
                        fontsize=6, xytext=(3, 3), textcoords="offset points")
    ax.set_xlabel("effect (log2)")
    ax.set_ylabel(f"-log10({cfg.stats['fdr_scope']} {cfg.stats['fdr_method'].upper()} q)")
    # The attainable p floor depends on whether the test enumerated or
    # sampled, so read it off the test actually used rather than assuming.
    name = str(sub.test.iloc[0])
    n1, n2 = int(sub.n1.iloc[0]), int(sub.n2.iloc[0])
    if name.endswith("_exact") and "one_sample" not in name and n1 and n2:
        floor = 2 / math.comb(n1 + n2, n1)
    elif "one_sample" in name and name.endswith("_exact"):
        floor = 2 / 2 ** n1
    else:
        floor = 1 / (cfg.stats["n_permutations"] + 1)
    ax.set_title(f"{name} test\nsmallest attainable p: {floor:.1e}")

    fig.tight_layout()
    return save(fig, cfg, f"result_{spec['id']}")


def _fig_bars(cfg, spec, activity, sub) -> list[str]:
    """Bars with per-barcode dots for a small set of groups."""
    value = cfg.stats["value_column"]
    group_by = spec.get("group_by", "plasmid_id")
    df = activity[activity.quality == "pass"] if cfg.stats["quality_filter"] == "pass" \
        else activity
    # The contrast's own selector must be applied before splitting by group,
    # or a panel grouped on `promoter` plots every construct on that
    # promoter rather than the ones the contrast tested.
    df = df[_select_mask(df, spec.get("select", {}))]

    fig, ax = plt.subplots(figsize=(max(5.0, 1.7 * len(sub) + 2), 5))
    rng = np.random.default_rng(42)
    tops = []
    for i, r in enumerate(sub.itertuples()):
        vals = df.loc[df[group_by].astype(str) == r.group, value].dropna()
        m, lo, hi = st.mean_ci(vals, cfg.stats["ci_level"], cfg.stats["ci_method"])
        color = promoter_color(r.group) if group_by == "promoter" else "#2166ac"
        if not r.called:
            color = lighten(color, 0.25)
        ax.bar(i, m, color=color, edgecolor="black", linewidth=0.6, width=0.62)
        if np.isfinite(lo):
            ax.errorbar(i, m, yerr=[[m - lo], [hi - m]], fmt="none",
                        ecolor="black", capsize=4, elinewidth=1.0)
        if len(vals):
            ax.scatter(rng.normal(i, 0.06, len(vals)), vals, s=22,
                       color="white", edgecolors="black", linewidth=0.5, zorder=3)
        tops.append(max(m, hi if np.isfinite(hi) else m,
                        vals.max() if len(vals) else m))

    span = (max(tops) - min(0, min(tops))) or 1.0
    for i, r in enumerate(sub.itertuples()):
        mark = st.stars(r.q_used)
        ax.text(i, tops[i] + 0.04 * span,
                f"{mark}\nq={r.q_used:.3g}\nn={r.n1}", ha="center", va="bottom",
                fontsize=7, color="#b2182b" if r.called else "#666666")
    # Headroom so the annotations never collide with the title.
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, max(hi, max(tops) + 0.30 * span))

    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(range(len(sub)))
    ax.set_xticklabels(sub.group, rotation=30, ha="right")
    ax.set_ylabel(f"{value} (log2)")
    ax.set_title(f"{spec['id']}  --  {sub.test.iloc[0]}, 95% CI (t), "
                 f"{cfg.stats['fdr_method'].upper()} on {cfg.stats['fdr_scope']}")
    fig.tight_layout()
    return save(fig, cfg, f"result_{spec['id']}")
