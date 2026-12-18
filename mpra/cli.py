#!/usr/bin/env python3
"""Pipeline driver.

    mpra init MPRA_4                    create an experiment
    mpra list                           show experiments found
    mpra find                           show bundles found
    mpra --config <experiment.toml> --steps all
    mpra --config Experiments/MPRA_3/experiment.toml --steps activity,stats
    mpra --config Experiments/MPRA_3/experiment.toml --show-config

Steps run in dependency order regardless of the order given on the command
line. Each step reads what the previous one wrote, so a step can be rerun on
its own without redoing the ones before it.
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import pandas as pd

from .config import load_config, describe
from . import activity as activity_mod
from . import bundle as bundle_mod
from . import contrasts as contrasts_mod
from . import counting as counting_mod
from . import figures as figures_mod
from . import qc as qc_mod
from . import synergy as synergy_mod
from .report import write_report

STEPS = ["count", "bundle", "qc", "activity", "stats", "figures", "report"]


def banner(text: str) -> None:
    print(f"\n{'=' * 72}\n{text}\n{'=' * 72}")


def _load_activity(cfg):
    path = cfg.out_dir / "activity.tsv"
    if not path.exists():
        raise FileNotFoundError(
            f"{path} not found -- run the 'activity' step first.")
    return pd.read_csv(path, sep="\t")


def main(argv=None) -> int:
    # `mpra init` and `mpra list` manage experiments; everything else is
    # the analysis driver. Dispatched before argparse so the two keep
    # their own, much shorter, option sets.
    args_in = list(sys.argv[1:] if argv is None else argv)
    if args_in and args_in[0] in ("init", "list", "migrate"):
        from .scaffold import main as scaffold_main
        return scaffold_main(args_in)
    if args_in and args_in[0] == "find":
        from .locate import main as locate_main
        return locate_main(args_in[1:])

    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True, help="run TOML (see config/)")
    ap.add_argument("--steps", default="qc,activity,stats,figures,report",
                    help=f"comma-separated, or 'all'. Available: {','.join(STEPS)}. "
                         f"Default skips 'count', which needs FASTQs and takes minutes.")
    ap.add_argument("--overwrite", action="store_true",
                    help="recount libraries whose counts file already exists")
    ap.add_argument("--workers", type=int, default=None,
                    help="parallel workers for counting (default: one per "
                         "library, capped by allocated cores)")
    ap.add_argument("--bundle-out", default=None,
                    help="where to write the run bundle (default: <out_dir>/"
                         "<run_id>_bundle.zip)")
    ap.add_argument("--note", default="",
                    help="free-text note recorded in the bundle manifest")
    ap.add_argument("--show-config", action="store_true",
                    help="print the resolved configuration and exit")
    args = ap.parse_args(args_in)

    cfg = load_config(args.config)

    if args.show_config:
        print(describe(cfg))
        return 0

    requested = STEPS if args.steps == "all" else \
        [s.strip() for s in args.steps.split(",") if s.strip()]
    unknown = [s for s in requested if s not in STEPS]
    if unknown:
        ap.error(f"unknown step(s) {unknown}; available: {STEPS}")
    todo = [s for s in STEPS if s in requested]

    banner(f"MPRA pipeline -- run '{cfg.run_id}'")
    print(describe(cfg))
    started = time.time()

    act = None
    qc_tables: dict = {}
    results = pd.DataFrame()

    if "count" in todo:
        banner("STEP 1  raw read processing: FASTQ -> barcode counts")
        counting_mod.run(cfg, overwrite=args.overwrite, workers=args.workers)

    if "bundle" in todo:
        banner("STEP 1b  bundle: pack counts and read QC for downstream use")
        bundle_mod.write(cfg, args.bundle_out, args.note)

    if "activity" in todo:
        banner("STEP 3  activity: pooled counts -> per-barcode log2(RNA/DNA)")
        act = activity_mod.compute(cfg)
        activity_mod.write(cfg, act)

    if "qc" in todo:
        banner("STEP 2  quality control")
        # QC runs after activity when both are requested, because the
        # barcode-effect and residual checks need activity values. On its own
        # it still produces every count-level panel.
        if act is None and (cfg.out_dir / "activity.tsv").exists():
            act = _load_activity(cfg)
        qc_tables = qc_mod.run(cfg, act)

    if "stats" in todo:
        banner("STEP 4  statistics: declared contrasts")
        if act is None:
            act = _load_activity(cfg)
        results = contrasts_mod.run(cfg, act)
        if not results.empty:
            contrasts_mod.write(cfg, results)
        synergy = synergy_mod.run(cfg, act)
        synergy_mod.write(cfg, synergy)

    if "figures" in todo:
        banner("STEP 5  figures")
        if act is None:
            act = _load_activity(cfg)
        if not qc_tables:
            qc_tables = _reload_qc(cfg)
        written = figures_mod.qc_figures(cfg, qc_tables, act)
        if results.empty and (cfg.out_dir / "statistics.tsv").exists():
            results = pd.read_csv(cfg.out_dir / "statistics.tsv", sep="\t")
        written += figures_mod.result_figures(cfg, act, results)
        syn_path = cfg.out_dir / "synergy.tsv"
        if syn_path.exists():
            written += synergy_mod.figure(cfg, pd.read_csv(syn_path, sep="\t"))
        print(f"  wrote {len(written)} figure file(s) to {cfg.figure_dir()}")

    if "report" in todo:
        banner("STEP 6  report")
        if act is None:
            act = _load_activity(cfg)
        if results.empty and (cfg.out_dir / "statistics.tsv").exists():
            results = pd.read_csv(cfg.out_dir / "statistics.tsv", sep="\t")
        if not qc_tables:
            qc_tables = _reload_qc(cfg)
        path = write_report(cfg, act, qc_tables, results)
        print(f"  wrote {path}")

    banner(f"done in {time.time() - started:.1f}s -- outputs in {cfg.out_dir}")
    return 0


def _reload_qc(cfg) -> dict:
    d = cfg.out_dir / "qc"
    if not d.exists():
        return {}
    return {p.stem: pd.read_csv(p, sep="\t") for p in d.glob("*.tsv")}
