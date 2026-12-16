"""Stage 1 -- raw read processing: FASTQ to per-barcode counts.

Policy, carried over from 01_count_barcodes.py and validated against the
original matcha-based counts (Pearson r > 0.9999 per library in
shawn_compat mode):

  shawn_compat  first N bp of R1, <= max_mismatches with a unique nearest
                whitelist neighbour. No anchor check, no poly-G filter.
                Exists to reproduce published counts, not for new runs.
  strict        the above, plus the downstream constant anchor must be
                present at the expected offset, plus reads whose barcode is
                almost all G are discarded as sequencer artefact rather than
                counted as unmatched.

Mismatch rescue uses a precomputed neighbour map. A variant sequence one
mismatch from two or more whitelist barcodes is discarded, never assigned to
the nearer one, because at Hamming distance 1 there is no nearer one.

Read-level quality metrics are collected in the same pass. Converting every
quality string to an array would dominate the runtime, so quality is taken
from a systematic sample (every `qc_sample_every`-th read) which spreads
across the whole file rather than over-representing its start. At the
default of 1 in 50 a 19M-read library still contributes ~380,000 sampled
reads, far more than needed for a stable per-position mean.
"""

from __future__ import annotations

import gzip
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

from .config import RunConfig
from .io import load_barcodes, load_samples

BASES = "ACGT"
PHRED_OFFSET = 33
MAX_TRACKED_CYCLES = 300


def build_matcher(barcode_ids: list[str], barcode_seqs: list[str],
                  max_mismatches: int = 1):
    """Return (exact, rescue, ambiguous, length).

    exact      sequence -> barcode_id
    rescue     1-mismatch variant -> barcode_id, only where unambiguous
    ambiguous  variants equidistant from two or more whitelist barcodes
    """
    lengths = {len(s) for s in barcode_seqs}
    if len(lengths) != 1:
        raise ValueError(f"whitelist barcodes have mixed lengths: {sorted(lengths)}")
    length = lengths.pop()

    exact = dict(zip(barcode_seqs, barcode_ids))
    if len(exact) != len(barcode_seqs):
        seen: Counter = Counter(barcode_seqs)
        raise ValueError(f"duplicate barcode sequences in whitelist: "
                         f"{[s for s, n in seen.items() if n > 1]}")

    rescue: dict[str, str] = {}
    ambiguous: set[str] = set()
    if max_mismatches >= 1:
        hits: dict[str, set[str]] = {}
        for bid, seq in zip(barcode_ids, barcode_seqs):
            for pos in range(length):
                for base in BASES:
                    if base == seq[pos]:
                        continue
                    hits.setdefault(seq[:pos] + base + seq[pos + 1:], set()).add(bid)
        for variant, who in hits.items():
            if variant in exact:
                continue
            if len(who) == 1:
                rescue[variant] = next(iter(who))
            else:
                ambiguous.add(variant)
    return exact, rescue, ambiguous, length


def _open_fastq(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else open(path)


class _QualityAccumulator:
    """Per-position and per-read quality, from a systematic sample of reads."""

    def __init__(self, barcode_length: int):
        self.barcode_length = barcode_length
        self.n_sampled = 0
        self.pos_sum = np.zeros(MAX_TRACKED_CYCLES, dtype=np.float64)
        self.pos_n = np.zeros(MAX_TRACKED_CYCLES, dtype=np.int64)
        self.pos_below_q30 = np.zeros(MAX_TRACKED_CYCLES, dtype=np.int64)
        self.lengths: Counter = Counter()
        self.read_mean_hist = np.zeros(46, dtype=np.int64)   # mean Q, 0..45
        self.barcode_mean_sum = 0.0
        self.n_with_N = 0

    def add(self, seq: str, qual: str) -> None:
        q = np.frombuffer(qual.encode("ascii"), dtype=np.uint8).astype(np.int16)
        q -= PHRED_OFFSET
        n = min(len(q), MAX_TRACKED_CYCLES)
        self.pos_sum[:n] += q[:n]
        self.pos_n[:n] += 1
        self.pos_below_q30[:n] += (q[:n] < 30)
        self.lengths[len(qual)] += 1
        if len(q):
            m = int(round(float(q.mean())))
            self.read_mean_hist[min(max(m, 0), 45)] += 1
        self.barcode_mean_sum += float(q[:self.barcode_length].mean()) \
            if len(q) >= self.barcode_length else 0.0
        if "N" in seq:
            self.n_with_N += 1
        self.n_sampled += 1

    def summary(self) -> dict:
        used = self.pos_n > 0
        cycles = int(used.sum())
        per_pos_mean = (self.pos_sum[used] / self.pos_n[used]).round(3).tolist()
        per_pos_frac_lt_q30 = (self.pos_below_q30[used]
                               / self.pos_n[used]).round(5).tolist()
        total = max(self.n_sampled, 1)
        mean_q = float(self.pos_sum[used].sum() / max(self.pos_n[used].sum(), 1))
        return {
            "n_reads_sampled": self.n_sampled,
            "n_cycles": cycles,
            "mean_quality": round(mean_q, 3),
            "mean_quality_barcode_region": round(self.barcode_mean_sum / total, 3),
            "frac_reads_with_N": round(self.n_with_N / total, 6),
            "per_position_mean_quality": per_pos_mean,
            "per_position_frac_below_q30": per_pos_frac_lt_q30,
            "read_length_counts": {str(k): v for k, v in
                                   sorted(self.lengths.items())},
            "read_mean_quality_hist": self.read_mean_hist.tolist(),
        }


def count_fastq(fastq_path: str | Path, exact: dict, rescue: dict,
                ambiguous: set, length: int, mode: str, anchor: str,
                anchor_slack: int, polyg_frac: float,
                qc_sample_every: int = 50) -> tuple[Counter, Counter, dict]:
    """Count one R1 FASTQ.

    Returns (per-barcode counts, read-level stats, quality summary).
    """
    counts: Counter = Counter()
    stats: Counter = Counter()
    polyg_min = int(round(polyg_frac * length))
    qual_acc = _QualityAccumulator(length)

    with _open_fastq(Path(fastq_path)) as fh:
        # Consume the file four lines at a time by zipping the handle with
        # itself. This avoids a modulo and a branch on every line, which at
        # ~20M reads per library is most of the loop's cost.
        handle = iter(fh)
        for read_index, record in enumerate(zip(handle, handle, handle, handle)):
            seq = record[1].rstrip("\n")
            if read_index % qc_sample_every == 0:
                qual_acc.add(seq, record[3].rstrip("\n"))

            stats["total_reads"] += 1
            bc = seq[:length]
            if len(bc) < length:
                stats["reads_too_short"] += 1
                continue

            if mode == "strict":
                if bc.count("G") >= polyg_min:
                    stats["reads_polyg"] += 1
                    continue
                window = seq[length:length + len(anchor) + anchor_slack]
                if anchor not in window:
                    stats["reads_anchor_missing"] += 1
                    continue

            if bc in exact:
                counts[exact[bc]] += 1
                stats["reads_matched_exact"] += 1
            elif bc in rescue:
                counts[rescue[bc]] += 1
                stats["reads_matched_1mm"] += 1
            elif bc in ambiguous:
                stats["reads_ambiguous_1mm"] += 1
            else:
                stats["reads_unmatched"] += 1

    return counts, stats, qual_acc.summary()


def _counts_stem(name: str) -> str:
    for suffix in (".counts.tsv", "_counts.csv", ".counts.csv", ".tsv", ".csv"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return name


def _count_one(job: dict) -> dict:
    """Count a single library. Top-level so it can be sent to a worker."""
    counts, stats, readqc = count_fastq(
        job["fastq"], job["exact"], job["rescue"], job["ambiguous"],
        job["length"], job["mode"], job["anchor"], job["anchor_slack"],
        job["polyg_frac"], job["qc_sample_every"])

    out_counts = Path(job["out_counts"])
    sep = "\t" if out_counts.suffix == ".tsv" else ","
    pd.DataFrame({"barcode_id": job["barcode_ids"],
                  "count": [counts.get(b, 0) for b in job["barcode_ids"]]}
                 ).to_csv(out_counts, sep=sep, index=False)

    stem = _counts_stem(out_counts.name)
    pd.Series(dict(sorted(stats.items()))).to_csv(
        out_counts.parent / f"{stem}.stats.tsv", sep="\t", header=False)
    readqc["sample_id"] = job["sample_id"]
    readqc["fastq"] = Path(job["fastq"]).name
    (out_counts.parent / f"{stem}.readqc.json").write_text(json.dumps(readqc))

    matched = stats["reads_matched_exact"] + stats["reads_matched_1mm"]
    total = stats["total_reads"]
    return {"sample_id": job["sample_id"], "fastq": Path(job["fastq"]).name,
            "total_reads": total, "matched": matched,
            "match_rate": matched / total if total else 0.0,
            "mean_quality": readqc["mean_quality"]}


def run(cfg: RunConfig, overwrite: bool = False,
        qc_sample_every: int | None = None,
        workers: int | None = None) -> pd.DataFrame:
    """Count every library listed in the samplesheet.

    Writes <counts_dir>/<counts_file>, a matching .stats.tsv and a
    .readqc.json per library, and returns a summary frame. Libraries whose
    counts file already exists are skipped unless overwrite=True, because
    counting is the only step in this pipeline that takes minutes rather
    than seconds.

    Libraries are independent, so they are counted in parallel. One core per
    library is the useful maximum; `workers` defaults to that, capped by the
    cores actually allocated (SLURM_CPUS_PER_TASK when running under SLURM,
    otherwise the machine's count). workers=1 forces the serial path, which
    is easier to read a traceback out of.
    """
    fastq_dir = cfg.paths.get("fastq_dir")
    if fastq_dir is None:
        raise ValueError("paths.fastq_dir must be set to run the count step")
    counts_dir = Path(cfg.paths.get("counts_dir", cfg.out_dir / "counts"))
    counts_dir.mkdir(parents=True, exist_ok=True)

    c = cfg.counting
    every = qc_sample_every or c.get("qc_sample_every", 50)
    bc = load_barcodes(cfg)
    seq_col = c["seq_column"]
    if seq_col not in bc.columns:
        raise ValueError(f"counting.seq_column={seq_col!r} not in the barcode table")
    exact, rescue, ambiguous, length = build_matcher(
        bc.barcode_id.tolist(), bc[seq_col].tolist(), c["max_mismatches"])
    if length != c["barcode_length"]:
        print(f"  note: whitelist barcodes are {length}bp, config says "
              f"{c['barcode_length']}bp -- using {length}bp from the whitelist")
    print(f"  whitelist: {len(exact)} barcodes, {len(rescue):,} rescuable "
          f"1-mismatch variants, {len(ambiguous):,} ambiguous variants discarded")

    samples = load_samples(cfg)

    # Resolve every FASTQ before counting anything, so a missing or
    # ambiguous file fails immediately rather than after ten minutes of work.
    jobs = []
    for s in samples.itertuples():
        out_counts = counts_dir / s.counts_file
        if out_counts.exists() and not overwrite:
            print(f"  {s.sample_id}: counts exist, skipping (use --overwrite to redo)")
            continue

        pattern = getattr(s, "fastq_r1_glob", "") or f"{s.sample_id}*_R1*.fastq.gz"
        matches = sorted(Path(fastq_dir).glob(pattern))
        if not matches:
            raise FileNotFoundError(
                f"No FASTQ matching {pattern!r} in {fastq_dir} for {s.sample_id}")
        if len(matches) > 1:
            raise ValueError(f"{s.sample_id}: {pattern!r} matches "
                             f"{len(matches)} files: {[m.name for m in matches]}")
        jobs.append({
            "sample_id": s.sample_id, "fastq": str(matches[0]),
            "out_counts": str(out_counts), "barcode_ids": bc.barcode_id.tolist(),
            "exact": exact, "rescue": rescue, "ambiguous": ambiguous,
            "length": length, "mode": c["mode"], "anchor": c["anchor"],
            "anchor_slack": c["anchor_search_slack"],
            "polyg_frac": c["polyg_frac"], "qc_sample_every": every,
        })

    if not jobs:
        return pd.DataFrame()

    n_workers = workers if workers is not None else _default_workers(len(jobs))
    print(f"  counting {len(jobs)} librar{'y' if len(jobs) == 1 else 'ies'} "
          f"on {n_workers} worker{'' if n_workers == 1 else 's'}")

    if n_workers == 1:
        results = [_count_one(j) for j in jobs]
    else:
        import multiprocessing as mp
        with mp.get_context("spawn").Pool(n_workers) as pool:
            results = pool.map(_count_one, jobs)

    for r in sorted(results, key=lambda r: r["sample_id"]):
        if r["total_reads"]:
            print(f"  {r['sample_id']}: {r['total_reads']:,} reads, "
                  f"{r['matched']:,} matched ({r['match_rate']:.1%}), "
                  f"mean Q{r['mean_quality']:.1f}")
        else:
            print(f"  {r['sample_id']}: empty FASTQ")

    return pd.DataFrame(results)


def _default_workers(n_jobs: int) -> int:
    """One core per library, capped by the cores actually allocated."""
    import os

    slurm = os.environ.get("SLURM_CPUS_PER_TASK")
    available = int(slurm) if slurm and slurm.isdigit() else (os.cpu_count() or 1)
    return max(1, min(n_jobs, available))


def load_read_qc(cfg: RunConfig, samples: pd.DataFrame | None = None) -> pd.DataFrame:
    """Per-library read-quality summaries, one row per library.

    The per-position arrays are kept as lists in the `per_position_mean_quality`
    and `per_position_frac_below_q30` columns so a single frame carries
    everything the quality panel needs.
    """
    samples = load_samples(cfg) if samples is None else samples
    counts_dir = Path(cfg.paths.get("counts_dir", cfg.out_dir / "counts"))
    rows = []
    for s in samples.itertuples():
        path = counts_dir / f"{_counts_stem(Path(s.counts_file).name)}.readqc.json"
        if not path.exists():
            continue
        d = json.loads(path.read_text())
        lengths = {int(k): v for k, v in d.pop("read_length_counts", {}).items()}
        total = sum(lengths.values()) or 1
        modal = max(lengths, key=lengths.get) if lengths else None
        rows.append({
            "sample_id": s.sample_id, "assay": s.assay, "biorep": s.biorep,
            "techrep": s.techrep, "treatment": s.treatment,
            "modal_read_length": modal,
            "frac_at_modal_length": round(lengths.get(modal, 0) / total, 4)
            if modal else np.nan,
            "read_length_counts": lengths,
            **{k: v for k, v in d.items() if k not in ("sample_id", "fastq")},
        })
    return pd.DataFrame(rows)
