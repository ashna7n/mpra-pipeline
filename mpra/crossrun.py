"""Comparing shared control plasmids between two runs.

When the same plasmids are sequenced in two runs, three quantities can be
put side by side, and they answer different questions:

  A_full    activity with CPM taken over each run's own complete barcode
            set. Comparable across runs only if the two pools have similar
            composition, which they generally do not.
  A_shared  CPM taken over only the barcodes present in both runs, the same
            denominator definition applied identically to each. This is what
            makes absolute activity comparable at all.
  R         the element minus its own promoter's baseline within the same
            biological replicate. Composition-free by construction, since
            the CPM denominator cancels. Defined only for elements that have
            a matched baseline on the same promoter in both runs.

Where the three disagree, the disagreement is the finding, not something to
average away: A_full and A_shared diverging indicates a pool-composition
effect, whereas R diverging indicates the element itself behaved differently.

This is the comparison that revealed MPRA-3's inverted silencer controls:
both enhancer controls reproduced and strengthened while both silencer
controls changed sign.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .config import RunConfig, load_config


def _activity(cfg: RunConfig) -> pd.DataFrame:
    path = cfg.out_dir / "activity.tsv"
    if not path.exists():
        raise FileNotFoundError(f"{path} not found -- run the activity step "
                                f"for {cfg.run_id} first")
    return pd.read_csv(path, sep="\t")


def compare(config_a: str, config_b: str,
            output: str | None = None) -> pd.DataFrame:
    """Side-by-side table for every plasmid present in both runs."""
    ca, cb = load_config(config_a), load_config(config_b)
    a, b = _activity(ca), _activity(cb)

    shared = sorted(set(a.plasmid_id) & set(b.plasmid_id))
    if not shared:
        raise ValueError(f"no plasmid_id is present in both {ca.run_id} and "
                         f"{cb.run_id}; are both using pXSC-style identifiers?")
    print(f"  {len(shared)} plasmid(s) present in both {ca.run_id} and {cb.run_id}")

    rows = []
    for pid in shared:
        ga = a[(a.plasmid_id == pid) & (a.quality == "pass")]
        gb = b[(b.plasmid_id == pid) & (b.quality == "pass")]
        if ga.empty or gb.empty:
            continue
        row = {"plasmid_id": pid,
               "promoter": ga.promoter.iloc[0], "cre": ga.cre.iloc[0],
               "n_" + ca.run_id: len(ga), "n_" + cb.run_id: len(gb)}
        for metric in ("A_full", "A_shared", "R_full"):
            va = ga[metric].mean() if metric in ga else np.nan
            vb = gb[metric].mean() if metric in gb else np.nan
            row[f"{metric}_{ca.run_id}"] = va
            row[f"{metric}_{cb.run_id}"] = vb
            row[f"{metric}_delta"] = vb - va
            if metric == "R_full" and np.isfinite(va) and np.isfinite(vb):
                row["sign_flipped"] = bool(np.sign(va) != np.sign(vb)
                                           and abs(va) > 0.1 and abs(vb) > 0.1)
        rows.append(row)

    out = pd.DataFrame(rows)
    if "sign_flipped" in out.columns:
        flipped = out[out.sign_flipped.fillna(False)]
        if len(flipped):
            print(f"  !! {len(flipped)} control(s) changed sign between runs:")
            for r in flipped.itertuples():
                print(f"     {r.plasmid_id} ({r.promoter} {r.cre}): "
                      f"R {getattr(r, f'R_full_{ca.run_id}'):+.3f} -> "
                      f"{getattr(r, f'R_full_{cb.run_id}'):+.3f}")
            print("     A control that reverses direction between runs cannot "
                  "serve as a reference for the later one.")

    if output:
        out.to_csv(output, sep="\t", index=False, float_format="%.6g")
        print(f"  wrote {output}")
    return out


def main(argv=None) -> int:
    import argparse

    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("config_a", help="run TOML for the earlier run")
    ap.add_argument("config_b", help="run TOML for the later run")
    ap.add_argument("--output", default=None, help="where to write the TSV")
    args = ap.parse_args(argv)
    out = compare(args.config_a, args.config_b, args.output)
    cols = [c for c in out.columns if c.startswith(("plasmid", "promoter", "cre",
                                                    "R_full", "sign"))]
    print()
    print(out[cols].to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
