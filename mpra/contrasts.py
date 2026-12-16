"""Stage 5 -- the contrast engine.

Every statistical question a run asks is declared in its TOML config rather
than written as code, so adding a question to a run does not mean editing
the pipeline. A contrast declares what to compare, against what, with which
test, and how to call a hit.

    [[contrasts]]
    id       = "silencer_screen"
    family   = "screen"
    kind     = "two_sample"
    group_by = "plasmid_id"
    select   = { role = "candidate" }
    reference = { plasmid_id = "pXSC206" }
    direction = "less"
    effect_floor = { reference = "pXSC203", fraction = 0.5 }

Four kinds:

  two_sample  each group vs a common reference set. Different barcodes on
              different plasmids, so there is nothing to pair on.
  paired      each group vs a reference, matched on pair_on keys (same
              barcode in the same flask, e.g. drug vs vehicle).
  one_sample  each group against a fixed value, normally R against 0.
  anova       all groups at once, optionally followed by pairwise tests.

Two call-rule guards apply on top of the p-value, both carried over from
05_call_silencers.py because both catch real failure modes:

  biological replicate sign agreement -- an effect that appears in only one
  flask is not called, regardless of its p-value.
  effect floor -- the effect must reach a declared fraction of a named
  positive control's own effect, so that statistically clean but
  biologically trivial differences are not called.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from . import stats as st
from .config import RunConfig


# ------------------------------------------------------------------ helpers

def _mask(df: pd.DataFrame, select: dict) -> pd.Series:
    """Boolean mask from a {column: value-or-list} selector."""
    m = pd.Series(True, index=df.index)
    for col, want in (select or {}).items():
        if col not in df.columns:
            raise ValueError(f"selector references unknown column {col!r}; "
                             f"available: {sorted(df.columns)}")
        wanted = want if isinstance(want, list) else [want]
        m &= df[col].astype(str).isin([str(w) for w in wanted])
    return m


def _values(df: pd.DataFrame, value: str) -> np.ndarray:
    return df[value].to_numpy(dtype=float)


def _sign_agreement(group: pd.DataFrame, ref: pd.DataFrame,
                    value: str, by: str = "biorep") -> tuple[bool, str]:
    """Do all biological replicates move the same way?"""
    levels = sorted(set(group[by]) & set(ref[by]))
    if len(levels) < 2:
        return (False, f"only {len(levels)} shared {by} level(s)")
    signs = []
    for lvl in levels:
        d = group.loc[group[by] == lvl, value].mean() - \
            ref.loc[ref[by] == lvl, value].mean()
        if not np.isfinite(d):
            return (False, f"{by}={lvl} has no finite difference")
        signs.append(np.sign(d))
    agree = len(set(signs)) == 1 and signs[0] != 0
    detail = ",".join(f"{by}{l}:{'+' if s > 0 else '-'}"
                      for l, s in zip(levels, signs))
    return (agree, detail)


# ------------------------------------------------------------- the four kinds

def _run_two_sample(df, spec, cfg, value):
    ref = df[_mask(df, spec.get("reference", {}))]
    if ref.empty:
        raise ValueError(f"contrast {spec['id']!r}: reference selector matched "
                         f"no rows")
    pool = df[_mask(df, spec.get("select", {}))]
    group_by = spec.get("group_by", "plasmid_id")

    rows = []
    for key, g in pool.groupby(group_by, dropna=False):
        rows.append(_one_group(key, g, ref, spec, cfg, value, paired=False))
    return rows


def _run_paired(df, spec, cfg, value):
    ref = df[_mask(df, spec.get("reference", {}))]
    pool = df[_mask(df, spec.get("select", {}))]
    pair_on = spec.get("pair_on", ["barcode_id", "biorep"])
    group_by = spec.get("group_by", "plasmid_id")

    rows = []
    for key, g in pool.groupby(group_by, dropna=False):
        merged = g.merge(ref, on=pair_on, suffixes=("", "_ref"))
        a, b = merged[value].to_numpy(float), merged[f"{value}_ref"].to_numpy(float)
        if cfg.stats["default_test"] == "permutation":
            res = st.permutation_paired(a, b, cfg.stats["n_permutations"],
                                        cfg.stats["permutation_seed"],
                                        cfg.stats["ci_level"], cfg.stats["ci_method"])
        else:
            res = st.paired_t(a, b, cfg.stats["ci_level"], cfg.stats["ci_method"])
        row = {"contrast": spec["id"], "family": spec.get("family", spec["id"]),
               "group": str(key), "kind": "paired", **res.as_dict()}
        alt = st.paired_t(a, b, cfg.stats["ci_level"], cfg.stats["ci_method"])
        row["p_paired_t"] = alt.p
        agree, detail = _sign_agreement(g, ref, value)
        row["biorep_sign_agrees"] = agree
        row["biorep_signs"] = detail
        row["n_bioreps"] = g.biorep.nunique() if "biorep" in g else np.nan
        rows.append(row)
    return rows


def _run_one_sample(df, spec, cfg, value):
    pool = df[_mask(df, spec.get("select", {}))]
    group_by = spec.get("group_by", "cre")
    mu = float(spec.get("mu", 0.0))

    rows = []
    for key, g in pool.groupby(group_by, dropna=False):
        a = _values(g, value)
        if cfg.stats["default_test"] == "permutation":
            res = st.one_sample_permutation(a, mu, cfg.stats["n_permutations"],
                                            cfg.stats["permutation_seed"],
                                            cfg.stats["ci_level"],
                                            cfg.stats["ci_method"])
        else:
            res = st.one_sample(a, mu, cfg.stats["ci_level"], cfg.stats["ci_method"])
        row = {"contrast": spec["id"], "family": spec.get("family", spec["id"]),
               "group": str(key), "kind": "one_sample", **res.as_dict()}
        row["p_one_sample_t"] = st.one_sample(a, mu, cfg.stats["ci_level"],
                                              cfg.stats["ci_method"]).p
        if "biorep" in g.columns and g.biorep.nunique() >= 2:
            br_means = g.groupby("biorep")[value].mean() - mu
            signs = set(np.sign(br_means.dropna()))
            row["biorep_sign_agrees"] = len(signs) == 1 and 0 not in signs
            row["biorep_signs"] = ",".join(f"BR{b}:{'+' if v > 0 else '-'}"
                                           for b, v in br_means.items())
        else:
            row["biorep_sign_agrees"] = False
            row["biorep_signs"] = "insufficient bioreps"
        row["n_bioreps"] = g.biorep.nunique() if "biorep" in g else np.nan
        rows.append(row)
    return rows


def _run_anova(df, spec, cfg, value):
    pool = df[_mask(df, spec.get("select", {}))]
    group_by = spec.get("group_by", "promoter")
    groups = {str(k): _values(g, value) for k, g in pool.groupby(group_by, dropna=False)}
    if len(groups) < 2:
        return []

    use_rank = str(spec.get("test", "")).lower() in ("kruskal", "rank")
    omnibus = st.kruskal(list(groups.values())) if use_rank \
        else st.anova(list(groups.values()))
    rows = [{"contrast": spec["id"], "family": spec.get("family", spec["id"]),
             "group": "omnibus(" + "|".join(groups) + ")", "kind": "anova",
             **omnibus.as_dict(), "biorep_sign_agrees": True,
             "biorep_signs": "", "n_bioreps": np.nan}]

    if spec.get("pairwise", True):
        names = list(groups)
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                a, b = groups[names[i]], groups[names[j]]
                res = st.permutation_two_sample(
                    a, b, cfg.stats["n_permutations"], cfg.stats["permutation_seed"],
                    cfg.stats["ci_level"], cfg.stats["ci_method"]) \
                    if cfg.stats["default_test"] == "permutation" \
                    else st.welch(a, b, cfg.stats["ci_level"], cfg.stats["ci_method"])
                rows.append({"contrast": spec["id"],
                             "family": spec.get("family", spec["id"]),
                             "group": f"{names[i]} vs {names[j]}",
                             "kind": "pairwise", **res.as_dict(),
                             "p_welch": st.welch(a, b).p,
                             "biorep_sign_agrees": True, "biorep_signs": "",
                             "n_bioreps": np.nan})
    return rows


def _one_group(key, g, ref, spec, cfg, value, paired: bool):
    a, b = _values(g, value), _values(ref, value)
    s = cfg.stats
    primary = s["default_test"]
    res = st.TESTS[primary](a, b, n_perm=s["n_permutations"], seed=s["permutation_seed"],
                            level=s["ci_level"], ci_method=s["ci_method"]) \
        if primary == "permutation" \
        else st.TESTS[primary](a, b, level=s["ci_level"], ci_method=s["ci_method"])

    row = {"contrast": spec["id"], "family": spec.get("family", spec["id"]),
           "group": str(key), "kind": "two_sample", **res.as_dict()}
    for extra in s["also_report"]:
        if extra == primary or extra not in st.TESTS:
            continue
        alt = st.TESTS[extra](a, b, level=s["ci_level"], ci_method=s["ci_method"])
        row[f"p_{extra}"] = alt.p

    agree, detail = _sign_agreement(g, ref, value)
    row["biorep_sign_agrees"] = agree
    row["biorep_signs"] = detail
    row["n_bioreps"] = g.biorep.nunique() if "biorep" in g else np.nan

    vc = st.variance_components(_values(g, value),
                                g.biorep.to_numpy() if "biorep" in g else np.zeros(len(g)))
    row["icc_biorep"] = vc["icc"]
    row["n_effective"] = vc["n_eff"]
    row["true_biological_n"] = row["n_bioreps"]
    return row


KINDS = {"two_sample": _run_two_sample, "paired": _run_paired,
         "one_sample": _run_one_sample, "anova": _run_anova}


# --------------------------------------------------------------- entry point

def run(cfg: RunConfig, activity: pd.DataFrame) -> pd.DataFrame:
    """Evaluate every contrast declared in the config."""
    value = cfg.stats["value_column"]
    if value not in activity.columns:
        raise ValueError(f"stats.value_column={value!r} is not in the activity "
                         f"table; available: "
                         f"{[c for c in activity.columns if c.startswith(('A_', 'R_'))]}")

    df = activity.copy()
    if cfg.stats["quality_filter"] == "pass":
        before = len(df)
        df = df[df.quality == "pass"]
        if before != len(df):
            print(f"  using {len(df):,} of {before:,} barcode x biorep rows "
                  f"(quality == 'pass')")
    df = df[np.isfinite(df[value])]

    if not cfg.contrasts:
        print("  no contrasts declared in this config")
        return pd.DataFrame()

    rows = []
    for spec in cfg.contrasts:
        handler = KINDS[spec["kind"]]
        got = handler(df, spec, cfg, value)
        print(f"  {spec['id']:<28} {spec['kind']:<11} {len(got):>3} test(s)")
        rows.extend(got)

    out = pd.DataFrame(rows)
    if out.empty:
        return out

    out = _apply_corrections(cfg, out)
    out = _apply_call_rules(cfg, out, df, value)

    front = ["contrast", "family", "group", "kind", "test", "n1", "n2",
             "n_bioreps", "estimate", "ci_low", "ci_high", "statistic", "df",
             "p", "q_family", "q_global"]
    rest = [c for c in out.columns if c not in front]
    return out[[c for c in front if c in out.columns] + rest]


def _apply_corrections(cfg: RunConfig, out: pd.DataFrame) -> pd.DataFrame:
    """Add q_family and q_global. Both are always reported; fdr_scope only
    selects which one the call rule reads."""
    method = cfg.stats["fdr_method"]
    out["q_global"] = st.adjust(out["p"].to_numpy(), method)
    out["q_family"] = np.nan
    for fam, idx in out.groupby("family").groups.items():
        out.loc[idx, "q_family"] = st.adjust(out.loc[idx, "p"].to_numpy(), method)
    out["q_used"] = out["q_family"] if cfg.stats["fdr_scope"] == "family" \
        else out["q_global"]
    out["stars"] = [st.stars(q) for q in out["q_used"]]
    return out


def _apply_call_rules(cfg: RunConfig, out: pd.DataFrame,
                      activity: pd.DataFrame, value: str) -> pd.DataFrame:
    """Translate q-values plus the guards into a boolean call per row."""
    alpha = cfg.stats["alpha"]
    out["meets_alpha"] = out["q_used"] < alpha
    out["meets_direction"] = True
    out["meets_effect_floor"] = True
    out["effect_floor"] = np.nan

    by_id = {c["id"]: c for c in cfg.contrasts}
    for cid, spec in by_id.items():
        sel = out.contrast == cid
        if not sel.any():
            continue

        direction = spec.get("direction")
        if direction == "less":
            out.loc[sel, "meets_direction"] = out.loc[sel, "estimate"] < 0
        elif direction == "greater":
            out.loc[sel, "meets_direction"] = out.loc[sel, "estimate"] > 0

        floor_spec = spec.get("effect_floor")
        if floor_spec:
            ref_rows = activity[_mask(activity, spec.get("reference", {}))]
            pos_rows = activity[_mask(activity, {
                floor_spec.get("column", "plasmid_id"): floor_spec["reference"]})]
            if ref_rows.empty or pos_rows.empty:
                print(f"  warning: contrast {cid!r} effect_floor reference "
                      f"not found; floor not applied")
                continue
            pos_effect = pos_rows[value].mean() - ref_rows[value].mean()
            floor = float(floor_spec.get("fraction", 0.5)) * pos_effect
            out.loc[sel, "effect_floor"] = floor
            print(f"  {cid}: positive control {floor_spec['reference']} effect = "
                  f"{pos_effect:+.4f} log2, floor = {floor:+.4f} "
                  f"({floor_spec.get('fraction', 0.5):.0%})")

            # A positive control that points the wrong way makes the floor
            # meaningless: scaling a threshold by an inverted control
            # produces a threshold that admits everything. This is not a
            # hypothetical -- in MPRA-3 both spiked silencer controls read
            # as activators while both enhancer controls reproduced, and
            # the legacy screen scaled its floor by that inverted value and
            # so applied no effective floor at all.
            expected = floor_spec.get("expected_direction", direction)
            inverted = (expected == "less" and pos_effect > 0) or \
                       (expected == "greater" and pos_effect < 0)
            out.loc[sel, "positive_control_effect"] = pos_effect
            out.loc[sel, "positive_control_inverted"] = inverted

            if inverted:
                policy = floor_spec.get("on_inverted", "block")
                print(f"  !! {cid}: positive control {floor_spec['reference']} "
                      f"points {'up' if pos_effect > 0 else 'down'} but the "
                      f"contrast expects '{expected}'. The reference for this "
                      f"screen did not behave in this run.")
                if policy == "block":
                    print(f"     policy on_inverted='block': no calls made for "
                          f"this contrast. Inspect the control before "
                          f"interpreting, or set on_inverted = 'ignore' to "
                          f"score on p-value and direction alone.")
                    out.loc[sel, "meets_effect_floor"] = False
                else:
                    print("     policy on_inverted='ignore': floor not applied; "
                          "calls rest on the q-value and sign agreement only.")
                    out.loc[sel, "meets_effect_floor"] = True
            else:
                out.loc[sel, "meets_effect_floor"] = \
                    (out.loc[sel, "estimate"] <= floor) if pos_effect < 0 \
                    else (out.loc[sel, "estimate"] >= floor)

    guard = out["biorep_sign_agrees"].fillna(False) \
        if cfg.stats["require_biorep_sign_agreement"] else True
    out["called"] = (out["meets_alpha"] & out["meets_direction"]
                     & out["meets_effect_floor"] & guard)
    # An omnibus ANOVA row has no direction or floor to meet.
    out.loc[out.kind == "anova", "called"] = out.loc[out.kind == "anova", "meets_alpha"]
    return out


def write(cfg: RunConfig, results: pd.DataFrame) -> str:
    path = cfg.out("statistics.tsv")
    results.to_csv(path, sep="\t", index=False, float_format="%.6g")
    print(f"  wrote {path}  ({len(results)} tests)")
    for fam, g in results.groupby("family"):
        print(f"    {fam:<20} {int(g.called.sum()):>3} called of {len(g):>3} "
              f"(alpha={cfg.stats['alpha']}, {cfg.stats['fdr_method']} "
              f"on {cfg.stats['fdr_scope']})")
    return str(path)
