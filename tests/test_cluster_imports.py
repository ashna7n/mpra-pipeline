#!/usr/bin/env python3
"""The cluster core must never import pandas or numpy.

    python tests/test_cluster_imports.py

A previous version of the lab's workflow read a 31-row samplesheet with
pandas, which drags in numpy, and on an HPC login node pip will try to
build numpy from source and fail. The fix was to make everything the
cluster runs stdlib-only. This test is what stops that decision from
quietly eroding: it imports each cluster module in a fresh interpreter and
fails if a heavy dependency appears in sys.modules.

The analysis modules are allowed -- and expected -- to use pandas. They
only ever run on a laptop or in molab.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# Imported by Snakemake rules, so they must stay stdlib-only.
CLUSTER_MODULES = ["mpra._tsv", "mpra.config", "mpra.counting",
                   "mpra.aggregate", "mpra.bundle"]
FORBIDDEN = ["pandas", "numpy", "scipy", "matplotlib", "altair"]

# These may use pandas; listed so the test states the boundary rather than
# leaving it implicit.
ANALYSIS_MODULES = ["mpra.io", "mpra.activity", "mpra.qc", "mpra.stats",
                    "mpra.compare", "mpra.contrasts", "mpra.figures"]

FAILURES: list[str] = []


def check(label: str, ok: bool, detail: str = "") -> None:
    print(f"  [{'OK ' if ok else 'XX '}] {label}" + (f" -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(label)


def imports_cleanly(module: str) -> tuple[bool, list[str]]:
    """Import `module` in a fresh interpreter; report forbidden arrivals."""
    code = (
        "import sys\n"
        f"import {module}\n"
        f"bad = [m for m in {FORBIDDEN!r} if m in sys.modules]\n"
        "print(','.join(bad))\n"
    )
    proc = subprocess.run([sys.executable, "-c", code], cwd=ROOT,
                          capture_output=True, text=True, timeout=120)
    if proc.returncode != 0:
        return False, [f"import failed: {proc.stderr.strip().splitlines()[-1]}"]
    found = [m for m in proc.stdout.strip().split(",") if m]
    return not found, found


def test_cluster_modules_are_stdlib_only():
    print("\ncluster modules import nothing heavy")
    for module in CLUSTER_MODULES:
        ok, found = imports_cleanly(module)
        check(module, ok, "clean" if ok else f"pulled in {found}")


def test_cluster_entry_points_run():
    print("\ncluster entry points respond to --help")
    for module in ("mpra.counting", "mpra.aggregate", "mpra.bundle"):
        proc = subprocess.run([sys.executable, "-m", module, "--help"],
                              cwd=ROOT, capture_output=True, text=True,
                              timeout=120)
        check(f"python -m {module} --help", proc.returncode == 0,
              (proc.stderr.strip().splitlines() or ["ok"])[-1]
              if proc.returncode else "ok")


def test_analysis_modules_still_work():
    print("\nanalysis modules import (pandas allowed here)")
    for module in ANALYSIS_MODULES:
        proc = subprocess.run([sys.executable, "-c", f"import {module}"],
                              cwd=ROOT, capture_output=True, text=True,
                              timeout=180)
        check(module, proc.returncode == 0,
              (proc.stderr.strip().splitlines() or ["ok"])[-1]
              if proc.returncode else "ok")


def test_package_import_is_light():
    """`import mpra` itself must stay cheap, since Snakemake does it."""
    print("\nthe package root")
    ok, found = imports_cleanly("mpra")
    check("import mpra", ok, "clean" if ok else f"pulled in {found}")


def main() -> int:
    for fn in (test_package_import_is_light,
               test_cluster_modules_are_stdlib_only,
               test_cluster_entry_points_run,
               test_analysis_modules_still_work):
        fn()
    print()
    if FAILURES:
        print(f"{len(FAILURES)} FAILED: {FAILURES}")
        return 1
    print("all cluster-import checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
