"""The run bundle: one small file that carries a sequencing run forward.

Counting turns ~4 GB of FASTQ into ~50 KB of counts. Everything downstream
-- QC, activity, statistics, figures -- needs only that 50 KB. So the
bundle is the handoff: written once on the cluster where the reads live,
then moved as a single file to wherever the analysis happens.

Contents:

    manifest.json              what produced this, when, from what
    counts.tsv                 barcodes x libraries, raw counts
    samples.tsv                one row per library
    barcodes.tsv               the barcode whitelist
    plasmid_annotation.tsv     one row per plasmid
    read_stats.tsv             per-library read-level counting statistics
    read_qc.json               per-library quality arrays
    config.toml                the exact config used, verbatim

The manifest records the pipeline's git commit and a SHA-256 of every
member, so "which code produced this figure" and "has this file changed"
both have answers without needing the original machine.

A bundle is self-describing: `Bundle.open()` needs nothing but the file.
"""

from __future__ import annotations

import hashlib
import io
import json
import subprocess
import zipfile
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

from .config import RunConfig, load_config
from .io import load_annotation, load_barcodes, load_count_matrix, load_samples

BUNDLE_VERSION = 1

MEMBERS = {
    "manifest": "manifest.json",
    "counts": "counts.tsv",
    "samples": "samples.tsv",
    "barcodes": "barcodes.tsv",
    "annotation": "plasmid_annotation.tsv",
    "read_stats": "read_stats.tsv",
    "read_qc": "read_qc.json",
    "config": "config.toml",
}


def _git_commit(start: Path) -> str:
    """Current commit of the repo the pipeline lives in, or 'unknown'."""
    try:
        out = subprocess.run(
            ["git", "-C", str(start), "rev-parse", "HEAD"],
            capture_output=True, text=True, timeout=5, check=False)
        if out.returncode == 0:
            commit = out.stdout.strip()
            dirty = subprocess.run(
                ["git", "-C", str(start), "status", "--porcelain"],
                capture_output=True, text=True, timeout=5, check=False)
            return commit + ("-dirty" if dirty.stdout.strip() else "")
    except (OSError, subprocess.SubprocessError):
        pass
    return "unknown"


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


# ------------------------------------------------------------------ writing

def write(cfg: RunConfig, path: str | Path | None = None,
          note: str = "") -> Path:
    """Build the bundle for a run whose counting step has already run."""
    from . import __version__
    from .counting import load_read_qc
    from .io import read_stats_files

    samples = load_samples(cfg)
    counts = load_count_matrix(cfg, samples)
    barcodes = load_barcodes(cfg)
    annotation = load_annotation(cfg)
    read_stats = read_stats_files(cfg, samples)
    read_qc = load_read_qc(cfg, samples)

    if path is None:
        path = cfg.out_dir / f"{cfg.run_id}_bundle.zip"
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    payload: dict[str, bytes] = {}

    def tsv(df: pd.DataFrame) -> bytes:
        buf = io.StringIO()
        df.to_csv(buf, sep="\t", index=False)
        return buf.getvalue().encode()

    payload[MEMBERS["counts"]] = tsv(counts.reset_index())
    payload[MEMBERS["samples"]] = tsv(samples)
    payload[MEMBERS["barcodes"]] = tsv(barcodes)
    payload[MEMBERS["annotation"]] = tsv(annotation)
    payload[MEMBERS["read_stats"]] = tsv(read_stats) if not read_stats.empty \
        else b"sample_id\n"
    # read_qc holds variable-length arrays, so JSON rather than a table.
    payload[MEMBERS["read_qc"]] = json.dumps(
        read_qc.to_dict(orient="records"), default=str).encode()
    payload[MEMBERS["config"]] = cfg.config_path.read_bytes()

    manifest = {
        "bundle_version": BUNDLE_VERSION,
        "run_id": cfg.run_id,
        "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "pipeline_version": __version__,
        "pipeline_git_commit": _git_commit(Path(__file__).resolve().parent),
        "config_name": cfg.config_path.name,
        "note": note,
        "counting": {k: cfg.counting[k] for k in
                     ("mode", "anchor", "max_mismatches", "seq_column")},
        "n_libraries": int(len(samples)),
        "n_barcodes": int(len(barcodes)),
        "n_plasmids": int(annotation.plasmid_id.nunique()),
        "total_reads_assigned": int(counts.to_numpy().sum()),
        "sha256": {name: _sha256(data) for name, data in sorted(payload.items())},
    }
    payload[MEMBERS["manifest"]] = json.dumps(manifest, indent=2).encode()

    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        for name, data in payload.items():
            z.writestr(name, data)

    size_kb = path.stat().st_size / 1024
    print(f"  wrote {path}  ({size_kb:.0f} KB, {manifest['n_libraries']} libraries, "
          f"{manifest['total_reads_assigned']:,} assigned reads)")
    print(f"  pipeline commit {manifest['pipeline_git_commit'][:12]}")
    return path


# ------------------------------------------------------------------ reading

@dataclass
class Bundle:
    """A loaded run bundle. All tables in memory; nothing else needed."""

    path: Path
    manifest: dict
    counts: pd.DataFrame            # barcode_id index x sample_id columns
    samples: pd.DataFrame
    barcodes: pd.DataFrame
    annotation: pd.DataFrame
    read_stats: pd.DataFrame
    read_qc: pd.DataFrame
    config_toml: str

    @property
    def run_id(self) -> str:
        return self.manifest.get("run_id", "unknown")

    def describe(self) -> str:
        m = self.manifest
        return "\n".join([
            f"run               {m.get('run_id')}",
            f"created           {m.get('created_utc')}",
            f"pipeline          v{m.get('pipeline_version')} "
            f"@ {str(m.get('pipeline_git_commit'))[:12]}",
            f"counting mode     {m.get('counting', {}).get('mode')}",
            f"libraries         {m.get('n_libraries')}",
            f"barcodes          {m.get('n_barcodes')}",
            f"plasmids          {m.get('n_plasmids')}",
            f"assigned reads    {m.get('total_reads_assigned', 0):,}",
            f"note              {m.get('note') or '-'}",
        ])

    def verify(self) -> list[str]:
        """Re-hash every member against the manifest. Returns problems found."""
        problems = []
        expected = self.manifest.get("sha256", {})
        with zipfile.ZipFile(self.path) as z:
            present = set(z.namelist())
            for name, want in expected.items():
                if name not in present:
                    problems.append(f"{name}: missing from the bundle")
                    continue
                got = _sha256(z.read(name))
                if got != want:
                    problems.append(f"{name}: checksum mismatch "
                                    f"(expected {want[:12]}, got {got[:12]})")
        return problems

    # -- turning a bundle back into something the pipeline can run on ----
    def to_run_config(self, workdir: str | Path,
                      out_dir: str | Path | None = None) -> RunConfig:
        """Unpack into a directory and return a RunConfig pointing at it.

        This is what lets a notebook reuse the package's tested code paths
        unchanged: the bundle becomes an ordinary run on disk, and
        activity.compute / qc.run / contrasts.run behave exactly as they do
        from the CLI.
        """
        workdir = Path(workdir)
        workdir.mkdir(parents=True, exist_ok=True)
        cfg_dir = workdir / "config"
        counts_dir = workdir / "counts"
        cfg_dir.mkdir(exist_ok=True)
        counts_dir.mkdir(exist_ok=True)

        self.barcodes.to_csv(cfg_dir / "barcodes.tsv", sep="\t", index=False)
        self.annotation.to_csv(cfg_dir / "plasmid_annotation.tsv", sep="\t",
                               index=False)
        self.samples.to_csv(cfg_dir / "samples.tsv", sep="\t", index=False)

        # One counts file per library, named as the samplesheet expects.
        for s in self.samples.itertuples():
            if s.sample_id not in self.counts.columns:
                continue
            target = counts_dir / s.counts_file
            target.parent.mkdir(parents=True, exist_ok=True)
            sep = "\t" if target.suffix == ".tsv" else ","
            self.counts[s.sample_id].rename("count").rename_axis(
                "barcode_id").reset_index().to_csv(target, sep=sep, index=False)

        out_dir = Path(out_dir) if out_dir else (workdir / "results")
        config_path = workdir / "run.toml"
        text = self.config_toml
        # Repoint the paths section at the unpacked copy; everything else in
        # the original config (floors, tests, contrasts) is preserved
        # verbatim, so a bundle analysis cannot silently use different
        # settings from the run that produced it.
        text = _rewrite_paths(text, {
            "barcodes": str(cfg_dir / "barcodes.tsv"),
            "annotation": str(cfg_dir / "plasmid_annotation.tsv"),
            "samples": str(cfg_dir / "samples.tsv"),
            "counts_dir": str(counts_dir),
            "out_dir": str(out_dir),
        })
        config_path.write_text(text)
        return load_config(config_path)


def _rewrite_paths(toml_text: str, replacements: dict[str, str]) -> str:
    """Replace keys inside the [paths] table, dropping any not listed.

    Done textually rather than by re-serialising so that comments and the
    contrast declarations survive untouched.
    """
    lines = toml_text.splitlines()
    out: list[str] = []
    in_paths = False
    written = False
    for line in lines:
        stripped = line.strip()
        if stripped.startswith("[") and stripped.endswith("]"):
            if in_paths and not written:
                out.extend(f'{k} = "{v}"' for k, v in replacements.items())
                written = True
            in_paths = stripped == "[paths]"
            out.append(line)
            if in_paths:
                out.extend(f'{k} = "{v}"' for k, v in replacements.items())
                written = True
            continue
        if in_paths:
            key = stripped.split("=")[0].strip()
            if stripped and not stripped.startswith("#") and key:
                continue  # drop the original path line
        out.append(line)
    if not written:
        out = ["[paths]"] + [f'{k} = "{v}"' for k, v in replacements.items()] + out
    return "\n".join(out) + "\n"


def open_bundle(path: str | Path) -> Bundle:
    """Load a bundle from a .zip, or from a directory holding its members."""
    path = Path(path)

    def read_member(name: str) -> bytes:
        if path.is_dir():
            p = path / name
            if not p.exists():
                raise FileNotFoundError(f"{path} is missing {name}")
            return p.read_bytes()
        with zipfile.ZipFile(path) as z:
            if name not in z.namelist():
                raise FileNotFoundError(f"{path} is missing {name}")
            return z.read(name)

    def read_tsv(name: str, **kw) -> pd.DataFrame:
        return pd.read_csv(io.BytesIO(read_member(name)), sep="\t", **kw)

    manifest = json.loads(read_member(MEMBERS["manifest"]))
    if manifest.get("bundle_version", 1) > BUNDLE_VERSION:
        raise ValueError(
            f"{path} was written by a newer pipeline (bundle version "
            f"{manifest['bundle_version']} > {BUNDLE_VERSION}). Update the "
            f"mpra package to read it.")

    counts = read_tsv(MEMBERS["counts"]).set_index("barcode_id")
    read_qc_raw = json.loads(read_member(MEMBERS["read_qc"]) or b"[]")

    bundle = Bundle(
        path=path,
        manifest=manifest,
        counts=counts,
        samples=read_tsv(MEMBERS["samples"]),
        barcodes=read_tsv(MEMBERS["barcodes"], dtype=str).fillna(""),
        annotation=read_tsv(MEMBERS["annotation"], dtype=str).fillna(""),
        read_stats=read_tsv(MEMBERS["read_stats"]),
        read_qc=pd.DataFrame(read_qc_raw),
        config_toml=read_member(MEMBERS["config"]).decode(),
    )
    problems = bundle.verify() if not path.is_dir() else []
    if problems:
        raise ValueError(f"{path} failed verification:\n  " + "\n  ".join(problems))
    return bundle


def main(argv=None) -> int:
    """`python -m mpra.bundle <config.toml> [--out path] [--note text]`."""
    import argparse

    ap = argparse.ArgumentParser(description="Write or inspect a run bundle.")
    ap.add_argument("target", help="a run config TOML (write) or a bundle zip (inspect)")
    ap.add_argument("--out", default=None, help="bundle path to write")
    ap.add_argument("--note", default="", help="free-text note stored in the manifest")
    args = ap.parse_args(argv)

    target = Path(args.target)
    if target.suffix == ".zip" or target.is_dir():
        b = open_bundle(target)
        print(b.describe())
        problems = b.verify() if target.is_file() else []
        print("\nchecksums: " + ("all match" if not problems else "\n  ".join(problems)))
        return 0

    write(load_config(target), args.out, args.note)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
