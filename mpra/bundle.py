"""The run bundle: one small file that carries a sequencing run forward.

Counting turns gigabytes of FASTQ into tens of kilobytes of counts.
Everything downstream -- QC, activity, statistics, figures -- needs only
that. So the bundle is the handoff: written on the cluster where the reads
live, published to Oak, and read from wherever the analysis happens.

    manifest.json              what produced this, when, from what
    counts.tsv                 barcodes x libraries, raw counts
    samples.tsv                one row per library
    barcodes.tsv               the barcode whitelist
    plasmid_annotation.tsv     one row per plasmid
    qc_summary.tsv             per-library counting QC
    qc_report.txt              the QC gate, in words
    read_qc.json               per-library quality arrays
    config.toml                the exact config used, verbatim

The manifest records the pipeline's git commit and a SHA-256 of every
member, so "which code produced this figure" and "has this file changed"
both have answers without needing the original machine.

**The write path is stdlib-only** -- it runs on Sherlock. The read path
uses pandas, and only ever runs on a laptop or in molab.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import zipfile
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

from . import _tsv

BUNDLE_VERSION = 2

MEMBERS = {
    "manifest": "manifest.json",
    "counts": "counts.tsv",
    "samples": "samples.tsv",
    "barcodes": "barcodes.tsv",
    "annotation": "plasmid_annotation.tsv",
    "qc_summary": "qc_summary.tsv",
    "qc_report": "qc_report.txt",
    "read_qc": "read_qc.json",
    "config": "config.toml",
}

# Members a bundle must have. qc_report and annotation are optional so a
# bundle written by a bare counting run still loads.
REQUIRED = ["manifest", "counts", "samples", "barcodes"]


def _git_commit(start: Path) -> str:
    try:
        out = subprocess.run(["git", "-C", str(start), "rev-parse", "HEAD"],
                             capture_output=True, text=True, timeout=5,
                             check=False)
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


# ------------------------------------------------------- writing (stdlib)

def write_from_files(output: str | Path, experiment: str, *,
                     counts: str | Path, samples: str | Path,
                     barcodes: str | Path, config: str | Path,
                     annotation: str | Path | None = None,
                     qc_summary: str | Path | None = None,
                     qc_report: str | Path | None = None,
                     read_qc_dir: str | Path | None = None,
                     note: str = "") -> Path:
    """Pack files already on disk into a bundle. The cluster path.

    Everything here is a file the Snakemake workflow has produced, so this
    reads bytes and writes a zip -- no tables are parsed, no dataframe
    library is needed.
    """
    from . import __version__

    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)

    payload: dict[str, bytes] = {}

    def add(key: str, path: str | Path | None, required: bool = False) -> None:
        if path is None:
            if required:
                raise ValueError(f"{key} is required for a bundle")
            return
        p = Path(path)
        if not p.exists():
            if required:
                raise FileNotFoundError(f"{key}: {p} does not exist")
            return
        payload[MEMBERS[key]] = p.read_bytes()

    add("counts", counts, required=True)
    add("samples", samples, required=True)
    add("barcodes", barcodes, required=True)
    add("config", config, required=True)
    add("annotation", annotation)
    add("qc_summary", qc_summary)
    add("qc_report", qc_report)

    # Per-library quality summaries, collected into one JSON array.
    read_qc: list[dict] = []
    if read_qc_dir is not None:
        for p in sorted(Path(read_qc_dir).glob("*.readqc.json")):
            try:
                read_qc.append(json.loads(p.read_text()))
            except (OSError, json.JSONDecodeError) as exc:
                print(f"  warning: could not read {p.name}: {exc}")
    payload[MEMBERS["read_qc"]] = json.dumps(read_qc).encode()

    n_libraries = max(0, len(_tsv.read_rows(samples)))
    barcode_rows = _tsv.read_rows(barcodes)
    counts_rows = _tsv.read_rows(counts)
    total = 0
    for row in counts_rows:
        for key, value in row.items():
            if key != "barcode_id":
                total += _tsv.to_int(value)

    manifest = {
        "bundle_version": BUNDLE_VERSION,
        "experiment": experiment,
        "run_id": experiment,
        "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "pipeline_version": __version__,
        "pipeline_git_commit": _git_commit(Path(__file__).resolve().parent),
        "note": note,
        "n_libraries": n_libraries,
        "n_barcodes": len(barcode_rows),
        "total_reads_assigned": total,
        "sha256": {name: _sha256(data) for name, data in sorted(payload.items())},
    }
    payload[MEMBERS["manifest"]] = json.dumps(manifest, indent=2).encode()

    with zipfile.ZipFile(output, "w", zipfile.ZIP_DEFLATED) as z:
        for name, data in sorted(payload.items()):
            z.writestr(name, data)

    print(f"  wrote {output}  ({output.stat().st_size / 1024:.0f} KB, "
          f"{n_libraries} libraries, {total:,} assigned reads)")
    print(f"  pipeline commit {manifest['pipeline_git_commit'][:12]}")
    return output


def write(cfg, path: str | Path | None = None, note: str = "") -> Path:
    """Bundle a run whose counting step has already run. The local path."""
    out_dir = cfg.out_dir
    counts_dir = Path(cfg.paths.get("counts_dir", out_dir / "counts"))

    # Build the matrix and QC summary first if they are not there yet.
    merged = out_dir / "counts_barcode.tsv"
    qc_summary = out_dir / "qc_summary.tsv"
    qc_report = out_dir / "qc_report.txt"
    if not merged.exists() or not qc_summary.exists():
        from . import aggregate
        aggregate.build(counts_dir, _tsv.read_rows(cfg.paths["samples"]),
                        _tsv.read_rows(cfg.paths["barcodes"]), out_dir)

    return write_from_files(
        path or (out_dir / f"{cfg.run_id}_bundle.zip"),
        cfg.run_id,
        counts=merged, samples=cfg.paths["samples"],
        barcodes=cfg.paths["barcodes"], config=cfg.config_path,
        annotation=cfg.paths.get("annotation"),
        qc_summary=qc_summary if qc_summary.exists() else None,
        qc_report=qc_report if qc_report.exists() else None,
        read_qc_dir=counts_dir, note=note)


# ------------------------------------------------------- reading (pandas)

@dataclass
class Bundle:
    """A loaded run bundle. All tables in memory; nothing else needed."""

    path: Path
    manifest: dict
    counts: "object"            # pandas DataFrame
    samples: "object"
    barcodes: "object"
    annotation: "object"
    qc_summary: "object"
    read_qc: "object"
    qc_report: str
    config_toml: str

    @property
    def run_id(self) -> str:
        return self.manifest.get("experiment") or self.manifest.get("run_id", "?")

    def describe(self) -> str:
        m = self.manifest
        return "\n".join([
            f"experiment        {self.run_id}",
            f"created           {m.get('created_utc')}",
            f"pipeline          v{m.get('pipeline_version')} "
            f"@ {str(m.get('pipeline_git_commit'))[:12]}",
            f"libraries         {m.get('n_libraries')}",
            f"barcodes          {m.get('n_barcodes')}",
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

    def to_run_config(self, workdir: str | Path,
                      out_dir: str | Path | None = None):
        """Unpack into a directory and return a RunConfig pointing at it.

        This is what lets a notebook reuse the package's tested code paths
        unchanged: the bundle becomes an ordinary run on disk, and
        activity.compute / qc.run / contrasts.run behave exactly as from
        the command line.
        """
        from .config import load_config

        workdir = Path(workdir)
        cfg_dir = workdir / "config"
        counts_dir = workdir / "counts"
        cfg_dir.mkdir(parents=True, exist_ok=True)
        counts_dir.mkdir(parents=True, exist_ok=True)

        self.barcodes.to_csv(cfg_dir / "barcodes.tsv", sep="\t", index=False)
        self.annotation.to_csv(cfg_dir / "plasmid_annotation.tsv", sep="\t",
                               index=False)
        self.samples.to_csv(cfg_dir / "samples.tsv", sep="\t", index=False)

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
        config_path.write_text(_rewrite_paths(self.config_toml, {
            "barcodes": str(cfg_dir / "barcodes.tsv"),
            "annotation": str(cfg_dir / "plasmid_annotation.tsv"),
            "samples": str(cfg_dir / "samples.tsv"),
            "counts_dir": str(counts_dir),
            "out_dir": str(out_dir),
        }))
        return load_config(config_path)


def _rewrite_paths(toml_text: str, replacements: dict[str, str]) -> str:
    """Replace the [paths] table, leaving comments and contrasts untouched."""
    lines = toml_text.splitlines()
    out: list[str] = []
    in_paths = False
    written = False
    for line in lines:
        stripped = line.strip()
        if stripped.startswith("[") and stripped.endswith("]"):
            in_paths = stripped == "[paths]"
            out.append(line)
            if in_paths:
                out.extend(f'{k} = "{v}"' for k, v in replacements.items())
                written = True
            continue
        if in_paths:
            key = stripped.split("=")[0].strip()
            if stripped and not stripped.startswith("#") and key:
                continue
        out.append(line)
    if not written:
        out = ["[paths]"] + [f'{k} = "{v}"' for k, v in replacements.items()] + out
    return "\n".join(out) + "\n"


def _shape_read_qc(records: list[dict], samples, pd):
    """Join the per-library quality records to the samplesheet.

    The cluster writes one .readqc.json per library, keyed only by
    sample_id, because it has no reason to carry the experimental design
    around. The analysis side wants assay, biorep and treatment alongside,
    plus the modal read length derived from the length histogram.
    """
    if not records:
        return pd.DataFrame()
    df = pd.DataFrame(records)

    lengths = df.pop("read_length_counts") if "read_length_counts" in df \
        else pd.Series([{}] * len(df))
    modal, frac = [], []
    for counts in lengths:
        counts = {int(k): v for k, v in (counts or {}).items()}
        total = sum(counts.values())
        if not total:
            modal.append(None)
            frac.append(float("nan"))
            continue
        best = max(counts, key=counts.get)
        modal.append(best)
        frac.append(round(counts[best] / total, 4))
    df["modal_read_length"] = modal
    df["frac_at_modal_length"] = frac
    df["read_length_counts"] = list(lengths)

    design = [c for c in ("sample_id", "assay", "biorep", "techrep",
                          "treatment") if c in samples.columns]
    if "sample_id" in df.columns and len(design) > 1:
        df = df.merge(samples[design], on="sample_id", how="left")
    for col in ("assay", "biorep", "techrep", "treatment"):
        if col not in df.columns:
            df[col] = ""
    front = ["sample_id", "assay", "biorep", "techrep", "treatment"]
    return df[front + [c for c in df.columns if c not in front]]


def open_bundle(path: str | Path) -> Bundle:
    """Load a bundle from a .zip, or a directory holding its members."""
    import io as _io

    import pandas as pd

    path = Path(path)

    def read_member(name: str, required: bool = True) -> bytes | None:
        if path.is_dir():
            p = path / name
            if not p.exists():
                if required:
                    raise FileNotFoundError(f"{path} is missing {name}")
                return None
            return p.read_bytes()
        with zipfile.ZipFile(path) as z:
            if name not in z.namelist():
                if required:
                    raise FileNotFoundError(f"{path} is missing {name}")
                return None
            return z.read(name)

    def read_tsv(name: str, required: bool = True, **kw):
        raw = read_member(name, required)
        if raw is None:
            return pd.DataFrame()
        return pd.read_csv(_io.BytesIO(raw), sep="\t", **kw)

    manifest = json.loads(read_member(MEMBERS["manifest"]))
    if manifest.get("bundle_version", 1) > BUNDLE_VERSION:
        raise ValueError(
            f"{path} was written by a newer pipeline (bundle version "
            f"{manifest['bundle_version']} > {BUNDLE_VERSION}). Update the "
            f"mpra package to read it.")

    counts = read_tsv(MEMBERS["counts"]).set_index("barcode_id")
    report_raw = read_member(MEMBERS["qc_report"], required=False)
    read_qc_raw = read_member(MEMBERS["read_qc"], required=False) or b"[]"
    samples = read_tsv(MEMBERS["samples"])

    bundle = Bundle(
        path=path,
        manifest=manifest,
        counts=counts,
        samples=samples,
        barcodes=read_tsv(MEMBERS["barcodes"], dtype=str).fillna(""),
        annotation=read_tsv(MEMBERS["annotation"], required=False,
                            dtype=str).fillna(""),
        qc_summary=read_tsv(MEMBERS["qc_summary"], required=False),
        read_qc=_shape_read_qc(json.loads(read_qc_raw), samples, pd),
        qc_report=(report_raw or b"").decode(),
        config_toml=read_member(MEMBERS["config"]).decode(),
    )
    problems = bundle.verify() if path.is_file() else []
    if problems:
        raise ValueError(f"{path} failed verification:\n  " + "\n  ".join(problems))
    return bundle


def main(argv=None) -> int:
    """`python -m mpra.bundle` -- write a bundle, or inspect one."""
    import argparse

    ap = argparse.ArgumentParser(description="Write or inspect a run bundle.")
    sub = ap.add_subparsers(dest="action", required=True)

    w = sub.add_parser("write", help="pack files on disk into a bundle")
    w.add_argument("--output", required=True)
    w.add_argument("--experiment", required=True)
    w.add_argument("--counts", required=True)
    w.add_argument("--samples", required=True)
    w.add_argument("--barcodes", required=True)
    w.add_argument("--config", required=True)
    w.add_argument("--annotation", default=None)
    w.add_argument("--qc-summary", default=None)
    w.add_argument("--qc-report", default=None)
    w.add_argument("--read-qc-dir", default=None)
    w.add_argument("--note", default="")

    i = sub.add_parser("show", help="print a bundle's manifest and verify it")
    i.add_argument("bundle")

    args = ap.parse_args(argv)
    if args.action == "write":
        write_from_files(args.output, args.experiment, counts=args.counts,
                         samples=args.samples, barcodes=args.barcodes,
                         config=args.config, annotation=args.annotation,
                         qc_summary=args.qc_summary, qc_report=args.qc_report,
                         read_qc_dir=args.read_qc_dir, note=args.note)
        return 0

    b = open_bundle(args.bundle)
    print(b.describe())
    problems = b.verify() if Path(args.bundle).is_file() else []
    print("\nchecksums: " + ("all match" if not problems
                             else "\n  ".join(problems)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
