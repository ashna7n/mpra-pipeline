#!/usr/bin/env python3
"""Check that the notebooks agree with the command-line pipeline.

    python tests/test_notebooks.py

The notebooks hold no statistics of their own -- they call the package --
so the real risks are that a notebook stops running, or that the path it
takes through the package produces something different from the CLI path.
Both are checked here against the real MPRA-3 data.

Run after:
    python main.py --config config/mpra3.toml --steps activity,stats,bundle
"""

from __future__ import annotations

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

FAILURES: list[str] = []


def check(label: str, ok: bool, detail: str = "") -> None:
    print(f"  [{'OK ' if ok else 'XX '}] {label}" + (f" -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(label)


def test_notebooks_execute():
    """Each notebook runs top to bottom as a plain Python script."""
    print("\nnotebooks execute")
    for name in ("01_qc_and_counts.py", "02_compare.py"):
        path = ROOT / "notebooks" / name
        if not path.exists():
            check(name, False, "missing")
            continue
        proc = subprocess.run([sys.executable, str(path)], cwd=path.parent,
                              capture_output=True, text=True, timeout=1800)
        check(name, proc.returncode == 0,
              (proc.stderr.strip().splitlines() or ["ran clean"])[-1])


def test_bundle_roundtrip_matches_cli():
    """Activity from the bundle equals activity from the config on disk."""
    print("\nbundle path reproduces the CLI")
    from mpra import activity as activity_mod
    from mpra.bundle import open_bundle

    bundle_path = next((p for p in [
        ROOT / "runs" / "mpra3" / "03_bundle.zip",
        ROOT / "results" / "mpra3" / "mpra3_bundle.zip"] if p.exists()), None)
    reference = ROOT / "results" / "mpra3" / "activity.tsv"
    if bundle_path is None or not reference.exists():
        check("inputs present", False,
              "run `python main.py --config config/mpra3.toml "
              "--steps activity,bundle` first")
        return

    b = open_bundle(bundle_path)
    cfg = b.to_run_config(tempfile.mkdtemp())
    act = activity_mod.compute(cfg)
    ref = pd.read_csv(reference, sep="\t")

    merged = ref.merge(act, on=["barcode_id", "biorep"], suffixes=("_ref", "_nb"))
    check("every row is present", len(merged) == len(ref),
          f"{len(merged)} of {len(ref)}")
    for col in ("A_full", "R_full"):
        a, b_ = f"{col}_ref", f"{col}_nb"
        if a not in merged or b_ not in merged:
            continue
        both = merged[merged[a].notna() & merged[b_].notna()]
        delta = (both[a] - both[b_]).abs().max()
        # The reference TSV is written with %.6f, so agreement cannot be
        # tighter than half a unit in the last place.
        check(f"{col} matches the CLI", delta < 1e-5,
              f"max |difference| = {delta:.2e} over {len(both)} rows")
    check("quality flags match",
          bool((merged.quality_ref == merged.quality_nb).all()))


def test_interactive_comparison_matches_declared_contrast():
    """An ad-hoc comparison equals the declared contrast for the same pair.

    This is the property that keeps the interactive notebook honest: a
    number produced by clicking must equal the number produced by the
    config-driven screen.
    """
    print("\ninteractive comparison reproduces the declared contrast")
    from mpra import compare as compare_mod

    act_path = ROOT / "results" / "mpra3" / "activity.tsv"
    stats_path = ROOT / "results" / "mpra3" / "statistics.tsv"
    if not act_path.exists() or not stats_path.exists():
        check("inputs present", False, "run the activity and stats steps first")
        return

    # Recompute the declared contrasts in memory rather than reading
    # statistics.tsv, which is written with %.6g and so cannot support a
    # tolerance tighter than its own rounding.
    from mpra import contrasts as contrasts_mod
    from mpra.config import load_config

    cfg = load_config(ROOT / "config" / "mpra3.toml")
    act = pd.read_csv(act_path, sep="\t")
    declared = contrasts_mod.run(cfg, act)
    screen = declared[declared.contrast == "silencer_screen"]

    usable = act[act.quality == "pass"]
    reference = usable[usable.plasmid_id == "pXSC206"]

    worst_est, worst_p, n = 0.0, 0.0, 0
    for row in screen.itertuples():
        group = usable[usable.plasmid_id == row.group]
        if group.empty:
            continue
        got = compare_mod.run(group, reference, "A_full",
                              label_a=row.group, label_b="pXSC206")
        worst_est = max(worst_est, abs(got["estimate"] - row.estimate))
        if np.isfinite(row.p) and row.p > 0:
            worst_p = max(worst_p, abs(np.log10(got["p"]) - np.log10(row.p)))
        n += 1

    check("effect sizes identical", worst_est < 1e-12,
          f"max |difference| = {worst_est:.2e} over {n} candidates")
    check("p-values identical", worst_p < 1e-12,
          f"max |log10 difference| = {worst_p:.2e}")
    check("statistics.tsv agrees to its own precision",
          _tsv_agrees(stats_path, screen),
          "stored file is written with %.6g")


def _tsv_agrees(stats_path: Path, computed: pd.DataFrame) -> bool:
    """The written file matches the in-memory result to 6 significant figures."""
    stored = pd.read_csv(stats_path, sep="\t")
    stored = stored[stored.contrast == "silencer_screen"]
    merged = stored.merge(computed, on="group", suffixes=("_file", "_mem"))
    if merged.empty:
        return False
    rel = ((merged.estimate_file - merged.estimate_mem).abs()
           / merged.estimate_mem.abs().clip(lower=1e-12))
    return bool(rel.max() < 1e-5)


def test_aggregation_changes_what_it_should():
    """The aggregation choice changes n and p, but never the effect size."""
    print("\naggregation behaves as documented")
    from mpra import compare as compare_mod

    act_path = ROOT / "results" / "mpra3" / "activity.tsv"
    if not act_path.exists():
        check("inputs present", False, "run the activity step first")
        return
    act = pd.read_csv(act_path, sep="\t")
    act = act[act.quality == "pass"]
    a = act[act.plasmid_id == "pXSC249"]
    b = act[act.plasmid_id == "pXSC206"]

    got = {agg: compare_mod.run(a, b, "A_full", aggregation=agg)
           for agg in ("barcode", "barcode_mean", "biorep")}

    ests = [g["estimate"] for g in got.values()]
    check("effect size is identical across aggregations",
          max(ests) - min(ests) < 1e-9,
          f"{', '.join(f'{e:+.4f}' for e in ests)}")
    check("n falls as observations are collapsed",
          got["barcode"]["n_a"] > got["barcode_mean"]["n_a"] > got["biorep"]["n_a"],
          f"{got['barcode']['n_a']} > {got['barcode_mean']['n_a']} > "
          f"{got['biorep']['n_a']}")
    check("p rises as observations are collapsed",
          got["barcode"]["p"] < got["barcode_mean"]["p"] < got["biorep"]["p"],
          f"{got['barcode']['p']:.2e} < {got['barcode_mean']['p']:.2e} < "
          f"{got['biorep']['p']:.2e}")
    check("the p floor is reported and respected",
          all(g["p"] >= g["p_floor"] - 1e-12 for g in got.values()))


def test_pairing_detection():
    """Pairing is detected only when the same observations are on both sides."""
    print("\npairing detection")
    from mpra import compare as compare_mod

    act_path = ROOT / "results" / "mpra3" / "activity.tsv"
    if not act_path.exists():
        check("inputs present", False, "run the activity step first")
        return
    act = pd.read_csv(act_path, sep="\t")
    act = act[act.quality == "pass"]

    diff = compare_mod.advise(act[act.plasmid_id == "pXSC249"],
                              act[act.plasmid_id == "pXSC206"], "A_full")
    check("different plasmids are not paired", not diff.paired, diff.test)

    same = act[act.plasmid_id == "pXSC249"].copy()
    treated = same.copy()
    treated["A_full"] = treated.A_full - 0.4
    adv = compare_mod.advise(same, treated, "A_full")
    check("the same barcodes under two conditions are paired", adv.paired,
          adv.test)


def test_mpranalyze_degrades_cleanly():
    """With no R present, the bridge reports rather than raising."""
    print("\nMPRAnalyze bridge")
    from mpra import mpranalyze

    status = mpranalyze.check_available()
    check("availability check returns a usable message",
          isinstance(status.message, str) and len(status.message) > 20,
          "available" if status.ok else "not installed (expected here)")

    act_path = ROOT / "results" / "mpra3" / "activity.tsv"
    if not act_path.exists():
        return
    act = pd.read_csv(act_path, sep="\t")
    act = act[act.quality == "pass"]
    a = act[act.plasmid_id == "pXSC249"]
    b = act[act.plasmid_id == "pXSC206"]
    try:
        out = mpranalyze.compare_groups(a, b, "cand", "ref")
        check("compare_groups returns rather than raising",
              out is None or isinstance(out, pd.DataFrame))
    except Exception as exc:  # noqa: BLE001
        check("compare_groups returns rather than raising", False, repr(exc))

    # Different sequences must not be forced into the comparative design.
    dna, rna, annot, filled = mpranalyze._matrices(
        pd.concat([a, b]).assign(condition="base"))
    check("union quantification needs no zero-filling", filled == 0,
          f"{filled} cells filled, matrix {dna.shape}")


def main() -> int:
    for fn in (test_bundle_roundtrip_matches_cli,
               test_interactive_comparison_matches_declared_contrast,
               test_aggregation_changes_what_it_should,
               test_pairing_detection,
               test_mpranalyze_degrades_cleanly,
               test_notebooks_execute):
        try:
            fn()
        except Exception as exc:  # noqa: BLE001
            check(fn.__name__, False, repr(exc))
    print()
    if FAILURES:
        print(f"{len(FAILURES)} FAILED: {FAILURES}")
        return 1
    print("all notebook checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
