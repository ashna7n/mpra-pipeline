#!/usr/bin/env python3
"""Check this pipeline against the mpra3_analysis scripts it replaces.

Run after `mpra --config examples/mpra3.toml --steps activity,stats`:

    python tests/verify_against_legacy.py

Any difference should be explainable by a decision that was deliberately
changed, and this script prints which. Differences that are not explained
are a bug.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats as sps

HERE = Path(__file__).parent
ROOT = HERE.parent
LEGACY = ROOT / ".." / "mpra3_analysis" / "results"
NEW = ROOT / "_scratch_results" / "mpra3"


def ok(label: str, passed: bool, detail: str = "") -> bool:
    print(f"  [{'OK ' if passed else 'XX '}] {label}" + (f" -- {detail}" if detail else ""))
    return passed


def main() -> int:
    failures = 0
    print("Activity values")
    legacy = pd.read_csv(LEGACY / "activity_mpra3.tsv", sep="\t")
    new = pd.read_csv(NEW / "activity.tsv", sep="\t")

    merged = legacy.merge(new, on=["barcode_id", "biorep"], suffixes=("_old", "_new"))
    both = merged[merged.A_full_old.notna() & merged.A_full_new.notna()]
    delta = (both.A_full_new - both.A_full_old).abs()
    failures += not ok("A_full reproduces the legacy values",
                       delta.max() < 1e-5,
                       f"n={len(both)}, max |difference| = {delta.max():.2e}")
    failures += not ok("every legacy barcode x biorep row is present",
                       len(merged) >= len(legacy),
                       f"legacy {len(legacy)}, new {len(new)}, joined {len(merged)}")

    print("\nQuality flagging (the deliberate change)")
    dna_side = merged.quality_reason.isin(["dna_below_floor",
                                           "dna_and_rna_below_floor"])
    legacy_excluded = merged.excluded_low_dna == True  # noqa: E712
    failures += not ok("DNA-side flagging matches the legacy exclusions exactly",
                       bool((dna_side == legacy_excluded).all()),
                       f"{int(dna_side.sum())} row(s) on both sides")

    rna_only = merged[merged.quality_reason == "rna_below_floor"]
    ok("additional rows caught only by the new RNA floor", True,
       f"{len(rna_only)}: {sorted(set(rna_only.barcode_id))}")
    print("     These clear every DNA floor -- pooled DNA counts of 1,000 to "
          "3,000 -- while their pooled RNA counts are 1, 4 and 10. They\n"
          "     entered every legacy statistic and produced activity values "
          "near -8 log2, which is most of this run's residual kurtosis.")

    print("\nScreen ranking")
    old_calls = pd.read_csv(LEGACY / "silencer_calls.tsv", sep="\t")
    stats_new = pd.read_csv(NEW / "statistics.tsv", sep="\t")
    screen = stats_new[stats_new.contrast == "silencer_screen"]
    j = old_calls.merge(screen, left_on="plasmid_id", right_on="group")
    failures += not ok("effect sizes agree with the legacy R",
                       (j.R - j.estimate).abs().max() < 0.05,
                       f"n={len(j)}, max |difference| = {(j.R - j.estimate).abs().max():.4f}")
    rho = sps.spearmanr(j.p_raw, j.p).statistic
    failures += not ok("p-value ranking agrees (permutation vs Welch)",
                       rho > 0.9, f"Spearman rho = {rho:.3f}")
    if "p_welch" in j.columns:
        # Two sources of difference, both benign: silencer_calls.tsv rounds
        # p_raw to 6 decimals, and the legacy t-distribution CDF was a
        # hand-rolled continued-fraction incomplete beta rather than scipy's.
        # Agreement to 1e-5 is as close as those two allow.
        d = (j.p_raw - j.p_welch).abs().max()
        failures += not ok("Welch p reproduces the legacy Welch p",
                           d < 1e-5,
                           f"max |difference| = {d:.2e} (legacy rounds to 1e-6 "
                           f"and used its own incomplete-beta t CDF)")

    print("\nCall counts")
    print(f"     legacy is_silencer:       {int(old_calls.is_silencer.sum())} "
          f"of {len(old_calls)}")
    print(f"     this pipeline called:     {int(screen.called.sum())} "
          f"of {len(screen)}")
    print(f"     meets alpha alone:        {int(screen.meets_alpha.sum())}")
    print(f"     + correct direction:      "
          f"{int((screen.meets_alpha & screen.meets_direction).sum())}")
    print(f"     + biorep sign agreement:  "
          f"{int((screen.meets_alpha & screen.meets_direction & screen.biorep_sign_agrees).sum())}")
    if "positive_control_inverted" in screen.columns and \
            bool(screen.positive_control_inverted.iloc[0]):
        print("     The difference is the effect floor. The legacy floor was "
              "0.5 x the positive control's effect, and in this run that\n"
              "     effect is POSITIVE (+0.372), so the rule `R <= +0.186` "
              "admitted nearly every candidate instead of filtering any.\n"
              "     This pipeline detects the inverted control and withholds "
              "calls. Set on_inverted = 'ignore' in the config to score on\n"
              "     q-value and replicate agreement alone, which reproduces "
              "the legacy behaviour honestly labelled.")

    print(f"\n{'all checks passed' if not failures else f'{failures} check(s) FAILED'}")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
