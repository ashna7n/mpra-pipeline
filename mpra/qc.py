"""Stage 2 -- quality control.

Six checks, each writing a table and contributing a figure panel:

  read     read-level counting statistics per library (match rate, poly-G,
           anchor failures), if the counter produced them
  depth    per-library totals and the pooled per-barcode depth distribution,
           which is where a depth floor should be chosen from rather than
           guessed
  jackpot  share of reads taken by the top N barcodes; a pool dominated by a
           few barcodes has effectively lost the rest of its library
  techrep  technical replicate agreement, on log2 CPM rather than raw counts
  biorep   biological replicate agreement, per promoter so that off-diagonal
           scatter can be attributed to a construct group
  barcode  reproducibility of the per-barcode offset within a construct

The barcode check is the one that is easy to skip and should not be. The
within-construct spread is normally assumed to be measurement noise. Here it
correlates at r = 0.91 between biological replicates, meaning each barcode
carries a fixed offset: for pXSC277, one barcode reads -1.5 log2 and another
+0.1 in both flasks. A construct like that is heterogeneous at the plasmid
level, and averaging its barcodes hides the fact.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats as sps

from .config import RunConfig
from .io import load_count_matrix, load_samples, read_stats_files


def log2_cpm(counts: pd.Series, min_count: int = 0) -> pd.Series:
    """log2(CPM + 1), with barcodes below min_count set to NaN.

    Correlations are computed on this, not on raw counts. Several legacy
    scripts computed Pearson r on raw counts while plotting log axes, which
    reports a number that does not describe the picture: on raw counts r is
    dominated by whichever barcodes happen to be most abundant.
    """
    total = counts.sum()
    if total == 0:
        return pd.Series(np.nan, index=counts.index)
    out = np.log2(counts / total * 1e6 + 1)
    return out.where(counts >= min_count)


# ------------------------------------------------------------------- checks

def read_level(cfg: RunConfig, samples: pd.DataFrame) -> pd.DataFrame:
    stats = read_stats_files(cfg, samples)
    if stats.empty:
        print("  read-level: no .stats.tsv files found, skipping")
        return stats
    for col in ("reads_matched_exact", "reads_matched_1mm", "total_reads"):
        if col not in stats.columns:
            stats[col] = 0
    stats["matched"] = stats.reads_matched_exact + stats.reads_matched_1mm
    stats["match_rate"] = stats.matched / stats.total_reads.replace(0, np.nan)
    for col in ("reads_polyg", "reads_anchor_missing", "reads_unmatched",
                "reads_ambiguous_1mm"):
        if col in stats.columns:
            stats[f"{col}_frac"] = stats[col] / stats.total_reads.replace(0, np.nan)
    return stats.sort_values(["assay", "biorep", "techrep"])


def depth(cfg: RunConfig, matrix: pd.DataFrame, samples: pd.DataFrame) -> pd.DataFrame:
    """Per-library depth and the per-library barcode count distribution."""
    rows = []
    meta = samples.set_index("sample_id")
    for col in matrix.columns:
        v = matrix[col]
        m = meta.loc[col]
        rows.append({
            "sample_id": col, "assay": m.assay, "biorep": m.biorep,
            "techrep": m.techrep, "treatment": m.treatment,
            "total_reads_assigned": int(v.sum()),
            "n_barcodes": int((v > 0).sum()),
            "n_barcodes_zero": int((v == 0).sum()),
            "min": int(v.min()), "p5": float(v.quantile(0.05)),
            "median": float(v.median()), "p95": float(v.quantile(0.95)),
            "max": int(v.max()),
        })
    return pd.DataFrame(rows).sort_values(["assay", "biorep", "techrep"])


def pooled_depth(cfg: RunConfig, matrix: pd.DataFrame,
                 samples: pd.DataFrame) -> pd.DataFrame:
    """Pooled per-barcode depth per (assay, biorep, treatment).

    This is the table to read before setting a depth floor. In both runs the
    distribution is sharply bimodal: a handful of near-zero barcodes, then a
    5th percentile in the thousands. Any floor between those two points
    excludes the same barcodes, so the choice is not delicate -- but it must
    be made by looking, not by convention.
    """
    from .activity import pool_technical_replicates

    pooled = pool_technical_replicates(matrix, samples,
                                       cfg.activity["pool_technical_replicates"])
    rows = []
    for (assay, biorep, treatment) in pooled.columns:
        v = pooled[(assay, biorep, treatment)]
        s = np.sort(v.to_numpy())
        rows.append({
            "assay": assay, "biorep": biorep, "treatment": treatment,
            "n_barcodes": len(s), "total": int(s.sum()),
            "min": int(s[0]), "p1": float(np.percentile(s, 1)),
            "p5": float(np.percentile(s, 5)), "median": float(np.median(s)),
            "max": int(s[-1]),
            "n_below_10": int((s < 10).sum()), "n_below_100": int((s < 100).sum()),
            "n_below_1000": int((s < 1000).sum()),
        })
    return pd.DataFrame(rows)


def jackpot(cfg: RunConfig, matrix: pd.DataFrame, samples: pd.DataFrame) -> pd.DataFrame:
    """Share of assigned reads held by the top N barcodes, per library."""
    n = cfg.qc["jackpot_top_n"]
    warn = cfg.qc["jackpot_warn_fraction"]
    meta = samples.set_index("sample_id")
    rows = []
    for col in matrix.columns:
        v = np.sort(matrix[col].to_numpy())[::-1]
        total = v.sum()
        share = float(v[:n].sum() / total) if total else np.nan
        m = meta.loc[col]
        rows.append({"sample_id": col, "assay": m.assay, "biorep": m.biorep,
                     "techrep": m.techrep, "treatment": m.treatment,
                     f"top{n}_share": share, "flag": bool(share > warn)})
    out = pd.DataFrame(rows)
    flagged = out[out.flag]
    if len(flagged):
        print(f"  jackpotting: {len(flagged)} library/libraries above "
              f"{warn:.0%} top-{n} share: {flagged.sample_id.tolist()}")
    return out


def techrep_correlation(cfg: RunConfig, matrix: pd.DataFrame,
                        samples: pd.DataFrame) -> pd.DataFrame:
    """Pairwise technical replicate agreement on log2 CPM."""
    floor = cfg.qc["lcpm_min_count"]
    lcpm = pd.DataFrame({c: log2_cpm(matrix[c], floor) for c in matrix.columns})
    rows = []
    for (assay, biorep, treatment), g in samples.groupby(
            ["assay", "biorep", "treatment"]):
        ids = [s for s in g.sample_id if s in lcpm.columns]
        for i in range(len(ids)):
            for j in range(i + 1, len(ids)):
                a, b = lcpm[ids[i]], lcpm[ids[j]]
                ok = a.notna() & b.notna()
                if ok.sum() < 3:
                    continue
                rows.append({
                    "assay": assay, "biorep": biorep, "treatment": treatment,
                    "lib1": ids[i], "lib2": ids[j], "n_barcodes": int(ok.sum()),
                    "pearson_r": float(sps.pearsonr(a[ok], b[ok]).statistic),
                    "spearman_r": float(sps.spearmanr(a[ok], b[ok]).statistic),
                })
    return pd.DataFrame(rows)


def biorep_correlation(cfg: RunConfig, activity: pd.DataFrame) -> pd.DataFrame:
    """Biological replicate agreement in activity, overall and per promoter."""
    value = cfg.stats["value_column"]
    rows = []
    for treatment, g in activity.groupby("treatment", dropna=False):
        piv = g.pivot_table(index="barcode_id", columns="biorep", values=value)
        bioreps = list(piv.columns)
        for i in range(len(bioreps)):
            for j in range(i + 1, len(bioreps)):
                sub = piv[[bioreps[i], bioreps[j]]].dropna()
                if len(sub) < 3:
                    continue
                rows.append({
                    "treatment": treatment, "promoter": "(all)",
                    "biorep_1": bioreps[i], "biorep_2": bioreps[j],
                    "n_barcodes": len(sub),
                    "pearson_r": float(sps.pearsonr(sub.iloc[:, 0], sub.iloc[:, 1]).statistic),
                    "median_diff": float((sub.iloc[:, 1] - sub.iloc[:, 0]).median()),
                    "max_abs_diff": float((sub.iloc[:, 1] - sub.iloc[:, 0]).abs().max()),
                })
                for prom, pg in g.groupby("promoter", dropna=False):
                    p = pg.pivot_table(index="barcode_id", columns="biorep",
                                       values=value)
                    if bioreps[i] not in p or bioreps[j] not in p:
                        continue
                    s = p[[bioreps[i], bioreps[j]]].dropna()
                    if len(s) < 3:
                        continue
                    rows.append({
                        "treatment": treatment, "promoter": prom or "(blank)",
                        "biorep_1": bioreps[i], "biorep_2": bioreps[j],
                        "n_barcodes": len(s),
                        "pearson_r": float(sps.pearsonr(s.iloc[:, 0], s.iloc[:, 1]).statistic),
                        "median_diff": float((s.iloc[:, 1] - s.iloc[:, 0]).median()),
                        "max_abs_diff": float((s.iloc[:, 1] - s.iloc[:, 0]).abs().max()),
                    })
    return pd.DataFrame(rows)


def barcode_reproducibility(cfg: RunConfig, activity: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Is the within-construct barcode spread reproducible across bioreps?

    Each barcode's activity minus its own plasmid's mean, correlated between
    biological replicates. A correlation near zero means the spread is noise
    and averaging barcodes is the right thing to do. A high correlation means
    the barcodes are measuring systematically different things.

    Returns (per-construct table, overall summary).
    """
    value = cfg.stats["value_column"]
    df = activity[activity.quality == "pass"].copy()
    df = df[np.isfinite(df[value])]

    piv = df.pivot_table(index=["plasmid_id", "barcode_id"], columns="biorep",
                         values=value).dropna()
    summary: dict = {"n_barcodes": int(len(piv))}
    if len(piv.columns) >= 2 and len(piv) >= 3:
        b1, b2 = piv.columns[0], piv.columns[1]
        dev = piv.sub(piv.groupby("plasmid_id").transform("mean"))
        ok = dev[[b1, b2]].dropna()
        summary["raw_r"] = float(sps.pearsonr(piv[b1], piv[b2]).statistic)
        if len(ok) >= 3 and ok[b1].std() > 0 and ok[b2].std() > 0:
            r = float(sps.pearsonr(ok[b1], ok[b2]).statistic)
            summary["deviation_r"] = r
            summary["interpretation"] = (
                "barcode offsets are reproducible, not noise"
                if r >= cfg.qc["barcode_reproducibility_min_r"]
                else "within-construct spread behaves like noise")

    rng = cfg.qc["barcode_heterogeneity_log2_range"]
    per = df.groupby(["plasmid_id", "promoter", "cre", "role"], dropna=False).agg(
        n=(value, "count"), mean=(value, "mean"), sd=(value, "std"),
        min=(value, "min"), max=(value, "max")).reset_index()
    per["log2_range"] = per["max"] - per["min"]
    per["heterogeneous"] = per["log2_range"] > rng

    # Per-construct reproducibility of the barcode ranking across bioreps.
    extremes = []
    for pid, g in df.groupby("plasmid_id"):
        p = g.pivot_table(index="barcode_id", columns="biorep", values=value).dropna()
        if p.shape[1] < 2 or len(p) < 3:
            extremes.append((pid, np.nan, ""))
            continue
        d = p.sub(p.mean(axis=0), axis=1)
        rho = sps.spearmanr(d.iloc[:, 0], d.iloc[:, 1]).statistic
        worst = (p.mean(axis=1) - p.mean(axis=1).mean()).abs().idxmax()
        extremes.append((pid, float(rho) if np.isfinite(rho) else np.nan, worst))
    ext = pd.DataFrame(extremes, columns=["plasmid_id", "barcode_rank_spearman",
                                          "most_deviant_barcode"])
    per = per.merge(ext, on="plasmid_id", how="left")

    n_het = int(per.heterogeneous.sum())
    if n_het:
        worst = per.sort_values("log2_range", ascending=False).head(5)
        print(f"  {n_het} construct(s) heterogeneous (barcode range > {rng} log2):")
        for r in worst.itertuples():
            if not r.heterogeneous:
                continue
            print(f"    {r.plasmid_id:<12} range={r.log2_range:.2f} log2  "
                  f"most deviant barcode: {r.most_deviant_barcode}")
    if "deviation_r" in summary:
        print(f"  barcode offset reproducibility across bioreps: "
              f"r={summary['deviation_r']:.3f} -- {summary['interpretation']}")
    return per.sort_values("log2_range", ascending=False), summary


def residual_distribution(cfg: RunConfig, activity: pd.DataFrame) -> pd.DataFrame:
    """Shape of the within-construct residual, which justifies the test choice.

    Residual = each barcode's activity minus the mean of its own plasmid
    within its own biological replicate. This is the quantity every
    construct-vs-reference t-test implicitly treats as normal noise.
    """
    value = cfg.stats["value_column"]
    df = activity[np.isfinite(activity[value])].copy()
    rows = []
    for label, sub in (("all_barcodes", df),
                       ("quality_pass_only", df[df.quality == "pass"])):
        if sub.empty:
            continue
        grouped = sub.groupby(["plasmid_id", "biorep", "treatment"], dropna=False)
        resid = (sub[value] - grouped[value].transform("mean")).dropna()
        # Singleton groups contribute an exact zero by construction; they
        # would otherwise manufacture a spike at the centre of the
        # distribution and flatter the normality tests.
        sizes = grouped[value].transform("size")
        resid = resid[sizes.reindex(resid.index) > 1]
        if len(resid) < 8:
            continue
        rows.append({
            "subset": label, "n": int(len(resid)),
            "sd": float(resid.std(ddof=1)),
            "skew": float(sps.skew(resid)),
            "excess_kurtosis": float(sps.kurtosis(resid)),
            "shapiro_p": float(sps.shapiro(resid[:4999]).pvalue),
            "dagostino_p": float(sps.normaltest(resid).pvalue),
            "normal_rejected": bool(sps.normaltest(resid).pvalue < 0.05),
        })
    out = pd.DataFrame(rows)
    if not out.empty:
        # dict access, not attribute access: `skew` and `min` collide with
        # Series methods and would silently format a bound method.
        r = out.iloc[0].to_dict()
        print(f"  residual shape: excess kurtosis {r['excess_kurtosis']:.1f}, "
              f"skew {r['skew']:+.2f}, normality "
              f"{'rejected' if r['normal_rejected'] else 'not rejected'} "
              f"(D'Agostino p={r['dagostino_p']:.1e})")
        if r["excess_kurtosis"] > 2:
            print("    -> heavy tails; a distribution-free test is the safer default")
    return out


# --------------------------------------------------------------- entry point

def run(cfg: RunConfig, activity: pd.DataFrame | None = None) -> dict[str, pd.DataFrame]:
    samples = load_samples(cfg)
    matrix = load_count_matrix(cfg, samples)

    tables: dict[str, pd.DataFrame] = {
        "read_level": read_level(cfg, samples),
        "library_depth": depth(cfg, matrix, samples),
        "pooled_depth": pooled_depth(cfg, matrix, samples),
        "jackpot": jackpot(cfg, matrix, samples),
        "techrep_correlation": techrep_correlation(cfg, matrix, samples),
    }
    if activity is not None:
        tables["biorep_correlation"] = biorep_correlation(cfg, activity)
        per, summary = barcode_reproducibility(cfg, activity)
        tables["barcode_reproducibility"] = per
        tables["residual_distribution"] = residual_distribution(cfg, activity)
        tables["_barcode_summary"] = pd.DataFrame([summary])

    for name, t in tables.items():
        if t is None or t.empty:
            continue
        t.to_csv(cfg.out("qc", f"{name.lstrip('_')}.tsv"), sep="\t",
                 index=False, float_format="%.6g")
    print(f"  wrote QC tables to {cfg.out_dir / 'qc'}")
    return tables
