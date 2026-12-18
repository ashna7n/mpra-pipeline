"""Finding run bundles, wherever Oak happens to be mounted.

The cluster publishes each experiment to

    <MPRA root>/Experiments/<NAME>/outputs/<NAME>_bundle.zip

and Oak is mounted on the laptop, so that file simply appears -- there is
no copy step. What differs between machines is only where the mount lands:
`/oak/...` on Sherlock, `/Volumes/...` in Finder, somewhere else on
someone else's setup. So the roots are searched rather than hard-coded.

Order:
  1. $MPRA_EXPERIMENTS, if set
  2. $MPRA_ROOT/Experiments, if set
  3. the usual macOS SMB mount points for an Oak group share
  4. /oak/stanford/groups/*/Users/<user>/MPRA/Experiments
  5. Experiments/ and runs/ beside the notebook, for a local copy

STDLIB ONLY, so the cluster can use it too.
"""

from __future__ import annotations

import os
from pathlib import Path

GROUP = os.environ.get("MPRA_OAK_GROUP", "engreitz")


def candidate_roots(extra: str | Path | None = None) -> list[Path]:
    """Every plausible Experiments/ directory, most specific first."""
    user = os.environ.get("USER") or os.environ.get("LOGNAME") or ""
    roots: list[Path] = []

    def add(p) -> None:
        if not p:
            return
        path = Path(os.path.expandvars(str(p))).expanduser()
        if path not in roots:
            roots.append(path)

    add(extra)
    add(os.environ.get("MPRA_EXPERIMENTS"))
    if os.environ.get("MPRA_ROOT"):
        add(Path(os.environ["MPRA_ROOT"]) / "Experiments")

    # macOS mounts an SMB share under /Volumes/<share>. The share may be
    # the group, or the group's Users directory, depending on how the
    # gateway was set up, so try both shapes.
    for volume in sorted(Path("/Volumes").glob("*")) if Path("/Volumes").is_dir() else []:
        add(volume / "MPRA" / "Experiments")
        if user:
            add(volume / "Users" / user / "MPRA" / "Experiments")
        add(volume / f"{GROUP}" / "Users" / user / "MPRA" / "Experiments" if user else None)

    # Sherlock, and anywhere Oak is mounted at its real path.
    if user:
        add(f"/oak/stanford/groups/{GROUP}/Users/{user}/MPRA/Experiments")
    for p in Path("/oak/stanford/groups").glob("*/Users/*/MPRA/Experiments") \
            if Path("/oak/stanford/groups").is_dir() else []:
        add(p)

    # A local copy next to the notebook or the repo.
    here = Path.cwd().resolve()
    for base in (here, *here.parents):
        add(base / "Experiments")
        add(base / "runs")
        if (base / ".git").exists() or (base / "mpra").is_dir():
            break
    return roots


def find_bundles(extra_root: str | Path | None = None) -> list[dict]:
    """Every bundle found, newest first.

    Each entry carries enough to label it in a dropdown without opening
    the zip, which matters when Oak is a network mount.
    """
    seen: set[Path] = set()
    out: list[dict] = []
    for root in candidate_roots(extra_root):
        try:
            if not root.is_dir():
                continue
            # outputs/ is the current layout; the rest are older ones and
            # a bare runs/ directory, so a folder made before the split
            # still turns up.
            patterns = ("*/outputs/*bundle*.zip", "*/*bundle*.zip",
                        "*bundle*.zip", "*/results/*bundle*.zip")
            for pattern in patterns:
                for path in root.glob(pattern):
                    resolved = path.resolve()
                    if resolved in seen or not path.is_file():
                        continue
                    seen.add(resolved)
                    # .../<EXPERIMENT>/outputs/<name>_bundle.zip, so walk
                    # up past the generated folder to get the name.
                    experiment = path.parent.name
                    if experiment in ("outputs", "results", "runs"):
                        experiment = path.parent.parent.name
                    out.append({
                        "experiment": experiment,
                        "path": str(path),
                        "root": str(root),
                        "size_kb": round(path.stat().st_size / 1024, 1),
                        "modified": path.stat().st_mtime,
                    })
        except (OSError, PermissionError):
            # An unreachable mount point should not take the notebook down.
            continue
    out.sort(key=lambda r: r["modified"], reverse=True)
    return out


def describe_search(extra_root: str | Path | None = None) -> str:
    """Where we looked, for when nothing turns up."""
    lines = ["Looked for bundles in:"]
    for root in candidate_roots(extra_root):
        mark = "found" if root.is_dir() else "not present"
        lines.append(f"  [{mark:^11}] {root}")
    lines += [
        "",
        "If Oak is mounted somewhere else, set MPRA_ROOT or MPRA_EXPERIMENTS:",
        "    export MPRA_ROOT=/Volumes/<share>/Users/$USER/MPRA",
        "",
        "To mount Oak on a Mac: Finder, Cmd-K, then the smb:// address for",
        "your group's Oak gateway (Stanford VPN required).",
    ]
    return "\n".join(lines)


def main(argv=None) -> int:
    import argparse

    ap = argparse.ArgumentParser(description="Find run bundles.")
    ap.add_argument("--root", default=None)
    args = ap.parse_args(argv)

    found = find_bundles(args.root)
    if not found:
        print(describe_search(args.root))
        return 1
    width = max(len(r["experiment"]) for r in found) + 2
    print(f"{'experiment':<{width}}{'KB':>8}  path")
    for r in found:
        print(f"{r['experiment']:<{width}}{r['size_kb']:>8}  {r['path']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
