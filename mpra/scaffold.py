"""Create a new experiment. STDLIB ONLY -- this runs on the cluster too.

    mpra init MPRA_4
    mpra init MPRA_4 --bcl /oak/.../SequencingRuns/260825_NB551514_...

Makes one folder under Experiments/ with a config you edit and empty
reference tables with the right headers. The experiment name is the only
thing the pipeline needs; every path derives from it.

    Experiments/MPRA_4/
      experiment.toml            <- name it here, edit this
      inputs/
        barcodes.tsv             barcode_id, plasmid_id, barcode_seq
        samples.tsv              sample_id, assay, biorep, techrep, counts_file
        plasmid_annotation.tsv   plasmid_id, promoter, cre, role
      outputs/                   everything the pipeline writes
        MPRA_4_bundle.zip        what the notebooks read
        counts/  qc/  analysis/  provenance/
"""

from __future__ import annotations

import os
import re
from datetime import date
from pathlib import Path

TEMPLATE = Path(__file__).resolve().parent.parent / "templates" / "experiment.toml"

HEADERS = {
    "inputs/barcodes.tsv": ["barcode_id", "plasmid_id", "barcode_seq",
                            "source", "native_barcode_id"],
    "inputs/samples.tsv": ["sample_id", "assay", "biorep", "techrep",
                           "treatment", "fastq_r1_glob", "counts_file"],
    "inputs/plasmid_annotation.tsv": ["plasmid_id", "promoter", "cre", "role",
                                      "note"],
}

# Everything you supply goes in inputs/, everything any part of the
# pipeline makes goes in outputs/. experiment.toml stays at the top: it is
# the file you edit, and the folder root should say what the experiment is.
SUBDIRS = ("inputs", "outputs", "outputs/counts", "outputs/qc",
           "outputs/analysis", "outputs/provenance")

NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")


def experiments_root(explicit: str | Path | None = None) -> Path:
    """Where experiment folders live.

    Order: an explicit path, then $MPRA_EXPERIMENTS, then
    $MPRA_ROOT/Experiments, then ./Experiments next to the repo.
    """
    if explicit:
        return Path(explicit).expanduser().resolve()
    env = os.environ.get("MPRA_EXPERIMENTS")
    if env:
        return Path(env).expanduser().resolve()
    root = os.environ.get("MPRA_ROOT")
    if root:
        return Path(root).expanduser().resolve() / "Experiments"
    return (Path(__file__).resolve().parent.parent / "Experiments").resolve()


def init(name: str, root: str | Path | None = None, bcl_dir: str = "",
         fastq_dir: str = "", description: str = "",
         force: bool = False) -> Path:
    """Create the experiment folder. Returns its path."""
    if not NAME_RE.match(name):
        raise ValueError(
            f"experiment name {name!r} must start with a letter or digit and "
            f"contain only letters, digits, dot, dash or underscore -- it "
            f"becomes a directory name and a path on Oak")

    base = experiments_root(root) / name
    config_toml = base / "experiment.toml"
    if config_toml.exists() and not force:
        raise FileExistsError(
            f"{config_toml} already exists. Pass --force to overwrite the "
            f"config, or pick another name.")

    for sub in SUBDIRS:
        (base / sub).mkdir(parents=True, exist_ok=True)

    if not TEMPLATE.exists():
        raise FileNotFoundError(f"template missing: {TEMPLATE}")
    text = (TEMPLATE.read_text()
            .replace("__EXPERIMENT__", name)
            .replace("__DATE__", date.today().isoformat()))
    if bcl_dir:
        text = text.replace('bcl_dir     = ""', f'bcl_dir     = "{bcl_dir}"')
    if fastq_dir:
        text = text.replace('fastq_dir   = ""', f'fastq_dir   = "{fastq_dir}"')
    if description:
        safe = description.replace('"', "'")
        text = text.replace('description = ""', f'description = "{safe}"')
    config_toml.write_text(text)

    created = []
    for rel, header in HEADERS.items():
        path = base / rel
        if path.exists():
            continue
        path.write_text("\t".join(header) + "\n")
        created.append(rel)

    print(f"Created experiment {name!r}")
    print(f"  {config_toml}")
    for rel in created:
        print(f"  {base / rel}   (header only -- fill this in)")
    print()
    print("Next:")
    print(f"  1. edit {config_toml.name} -- the [run] block, and the "
          f"description")
    print(f"  2. fill in inputs/barcodes.tsv and inputs/samples.tsv")
    print(f"  3. bash scripts/inspect_run.sh {name}      (read-only recon)")
    print(f"  4. bash scripts/run_sherlock.sh {name}     (count on the cluster)")
    return base


# Where each thing lived before the inputs/outputs split, and where it
# goes now. Anything not listed is left alone.
MIGRATION = [
    ("config/barcodes.tsv", "inputs/barcodes.tsv"),
    ("config/samples.tsv", "inputs/samples.tsv"),
    ("config/plasmid_annotation.tsv", "inputs/plasmid_annotation.tsv"),
    ("config/SampleSheet_bclconvert.csv", "inputs/SampleSheet_bclconvert.csv"),
    ("counts", "outputs/counts"),
    ("qc", "outputs/qc"),
    ("provenance", "outputs/provenance"),
    ("results", "outputs/analysis"),
]


def migrate(name: str, root: str | Path | None = None,
            apply: bool = False) -> list[tuple[str, str]]:
    """Move an experiment folder from the old flat layout to inputs/outputs.

    Prints the plan and changes nothing unless `apply` is true, because a
    folder on Oak is shared and a wrong move is tedious to undo. The
    config's [paths] block is rewritten to match.
    """
    import re
    import shutil

    base = experiments_root(root) / name
    config_toml = base / "experiment.toml"
    if not config_toml.exists():
        raise FileNotFoundError(f"no experiment.toml in {base}")

    moves: list[tuple[str, str]] = []
    for src_rel, dst_rel in MIGRATION:
        src, dst = base / src_rel, base / dst_rel
        if not src.exists() or dst.exists() and src.resolve() == dst.resolve():
            continue
        moves.append((src_rel, dst_rel))
    bundles = [p for p in base.glob("*bundle*.zip")]

    if not moves and not bundles:
        print(f"{name}: already in the inputs/outputs layout, nothing to do")
        return []

    print(f"{'Migrating' if apply else 'Would migrate'} {name}:")
    for src_rel, dst_rel in moves:
        print(f"  {src_rel:<38} -> {dst_rel}")
    for b in bundles:
        print(f"  {b.name:<38} -> outputs/{b.name}")
    print(f"  experiment.toml [paths] rewritten to point at inputs/")

    if not apply:
        print("\nNothing changed. Re-run with --apply to do it.")
        return moves

    # Only the two top-level folders up front. Creating the leaf
    # directories first would make every directory move a no-op, leaving
    # the originals in place.
    (base / "inputs").mkdir(parents=True, exist_ok=True)
    (base / "outputs").mkdir(parents=True, exist_ok=True)

    for src_rel, dst_rel in moves:
        src, dst = base / src_rel, base / dst_rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        if not dst.exists():
            shutil.move(str(src), str(dst))
            continue
        if src.is_dir() and dst.is_dir():
            # Destination already there: move the contents across and drop
            # the empty shell, rather than skipping and leaving two copies.
            for item in list(src.iterdir()):
                target = dst / item.name
                if target.exists():
                    print(f"  kept existing {dst_rel}/{item.name}")
                    continue
                shutil.move(str(item), str(target))
            if not any(src.iterdir()):
                src.rmdir()
        else:
            print(f"  kept existing {dst_rel}; left {src_rel} in place")

    for b in bundles:
        target = base / "outputs" / b.name
        if not target.exists():
            shutil.move(str(b), str(target))

    for sub in SUBDIRS:
        (base / sub).mkdir(parents=True, exist_ok=True)

    text = config_toml.read_text()
    for old, new in (("config/barcodes.tsv", "inputs/barcodes.tsv"),
                     ("config/samples.tsv", "inputs/samples.tsv"),
                     ("config/plasmid_annotation.tsv",
                      "inputs/plasmid_annotation.tsv"),
                     ("config/SampleSheet_bclconvert.csv",
                      "inputs/SampleSheet_bclconvert.csv")):
        text = text.replace(f'"{old}"', f'"{new}"')
    text = re.sub(r'^(out_dir\s*=\s*)"results"', r'\1"outputs/analysis"',
                  text, flags=re.M)
    config_toml.write_text(text)

    # An empty config/ left behind is just confusing.
    old_config = base / "config"
    if old_config.is_dir() and not any(old_config.iterdir()):
        try:
            old_config.rmdir()
        except OSError:
            pass
    print(f"\nDone. {base}")
    return moves


def discover(root: str | Path | None = None) -> list[dict]:
    """Every experiment found, with whether it has been counted yet."""
    base = experiments_root(root)
    if not base.exists():
        return []
    out = []
    for cfg in sorted(base.glob("*/experiment.toml")):
        folder = cfg.parent
        bundle = next(iter(folder.glob("outputs/*bundle*.zip")), None) \
            or next(iter(folder.glob("*bundle*.zip")), None)
        out.append({
            "experiment": folder.name,
            "path": str(folder),
            "config": str(cfg),
            "has_bundle": bundle is not None,
            "bundle": str(bundle) if bundle else "",
        })
    return out


def main(argv=None) -> int:
    import argparse

    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="action", required=True)

    i = sub.add_parser("init", help="create a new experiment folder")
    i.add_argument("name", help="e.g. MPRA_4")
    i.add_argument("--root", default=None, help="Experiments/ directory")
    i.add_argument("--bcl", default="", help="sequencer output directory")
    i.add_argument("--fastq", default="", help="existing per-sample FASTQ dir")
    i.add_argument("--description", default="")
    i.add_argument("--force", action="store_true")

    sub.add_parser("list", help="list experiments found").add_argument(
        "--root", default=None)

    m = sub.add_parser("migrate",
                       help="move an old flat folder into inputs/outputs")
    m.add_argument("name")
    m.add_argument("--root", default=None)
    m.add_argument("--apply", action="store_true",
                   help="actually move things; without it, only the plan")

    args = ap.parse_args(argv)
    if args.action == "init":
        init(args.name, args.root, args.bcl, args.fastq, args.description,
             args.force)
        return 0
    if args.action == "migrate":
        migrate(args.name, args.root, args.apply)
        return 0

    rows = discover(args.root)
    if not rows:
        print(f"No experiments under {experiments_root(args.root)}")
        print("Create one with:  mpra init <NAME>")
        return 0
    width = max(len(r["experiment"]) for r in rows) + 2
    print(f"{'experiment':<{width}}{'counted':<10}path")
    for r in rows:
        print(f"{r['experiment']:<{width}}{'yes' if r['has_bundle'] else 'no':<10}"
              f"{r['path']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
