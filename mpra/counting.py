"""Stage 1 -- raw read processing: FASTQ to per-barcode counts.

STDLIB ONLY. This module runs on Sherlock and must not import pandas or
numpy; see mpra/_tsv.py for why, and tests/test_cluster_imports.py for the
check that keeps it true.

Matching policy, carried over from the lab's earlier counters and validated
against the original matcha-based MPRA-1 counts (Pearson r > 0.9999 per
library in shawn_compat mode):

  shawn_compat  the first N bases of R1, with <= max_mismatches to a unique
                nearest whitelist neighbour. No anchor check, no poly-G
                filter. Exists to reproduce published counts.
  strict        the above, plus the downstream constant anchor must be
                present, plus reads whose extracted k-mer is almost all G
                are tallied separately and dropped.

Three things this does not take on trust.

**Orientation.** Read1 may contain the barcode or its reverse complement
depending on where the custom primer sits. Getting it wrong does not throw
an error, it returns zeros: a previous run of this assay searched for an
anchor that sits on the opposite strand and extracted nothing from ~70M
reads across 31 libraries. So orientation is probed on the first
`probe_reads` reads and recorded in the QC table, where a flip shows up as
a number rather than as silently empty counts.

**Anchor position.** A naive first-match anchor search can find the anchor
early inside a barcode that happens to contain it, losing that barcode
entirely. The search therefore starts at the designed position and prefers
the anchor there.

**Poly-G.** On a two-colour NextSeq an unlit cluster is called G, not N, so
dark cycles and dead clusters produce G-rich reads that look like data.
Those are tallied as reads_polyg and dropped, rather than inflating
reads_unmatched and making a chemistry problem look like a library design
problem.
"""

from __future__ import annotations

import gzip
import json
from collections import Counter
from pathlib import Path

from . import _tsv

BASES = "ACGT"
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
PHRED_OFFSET = 33
MAX_TRACKED_CYCLES = 300


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def build_matcher(barcode_ids: list[str], barcode_seqs: list[str],
                  max_mismatches: int = 1):
    """Return (exact, rescue, ambiguous, length).

    exact      sequence -> barcode_id
    rescue     1-mismatch variant -> barcode_id, only where unambiguous
    ambiguous  variants equidistant from two or more whitelist barcodes

    A variant one mismatch from two different barcodes is discarded, never
    assigned to the nearer one, because at Hamming distance 1 there is no
    nearer one. With a minimum pairwise distance of 2 across a whitelist,
    that case is common rather than exotic.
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


def polyg_safe(barcode_seqs: list[str], length: int, polyg_frac: float) -> dict:
    """Check that no real barcode would be caught by the poly-G filter.

    The filter is only safe if the most G-rich designed barcode sits below
    the trigger. Returns the worst case so the caller can refuse rather
    than silently delete a CRE.
    """
    threshold = int(round(polyg_frac * length))
    worst_n, worst_seq = -1, ""
    for s in barcode_seqs:
        n = s.count("G")
        if n > worst_n:
            worst_n, worst_seq = n, s
    return {
        "threshold_g": threshold,
        "max_g_in_a_real_barcode": worst_n,
        "worst_barcode": worst_seq,
        "safe": worst_n < threshold,
    }


def _open_fastq(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else open(path)


class _QualityAccumulator:
    """Per-cycle and per-read quality, from a systematic sample of reads.

    Converting every quality string would dominate the runtime, so quality
    comes from every Nth read, which spreads across the whole file instead
    of over-representing its start. At 1 in 50 a 19M-read library still
    contributes ~380,000 sampled reads.
    """

    def __init__(self, barcode_length: int):
        self.barcode_length = barcode_length
        self.n_sampled = 0
        self.pos_sum = [0] * MAX_TRACKED_CYCLES
        self.pos_n = [0] * MAX_TRACKED_CYCLES
        self.pos_lt_q30 = [0] * MAX_TRACKED_CYCLES
        self.lengths: Counter = Counter()
        self.read_mean_hist = [0] * 46
        self.barcode_q_sum = 0.0
        self.n_with_N = 0

    def add(self, seq: str, qual: str) -> None:
        n = len(qual)
        tracked = n if n < MAX_TRACKED_CYCLES else MAX_TRACKED_CYCLES
        total = 0
        bc_total = 0
        pos_sum, pos_n, pos_lt = self.pos_sum, self.pos_n, self.pos_lt_q30
        for i in range(tracked):
            q = ord(qual[i]) - PHRED_OFFSET
            pos_sum[i] += q
            pos_n[i] += 1
            if q < 30:
                pos_lt[i] += 1
            total += q
            if i < self.barcode_length:
                bc_total += q
        self.lengths[n] += 1
        if n:
            m = round(total / n)
            self.read_mean_hist[0 if m < 0 else (45 if m > 45 else m)] += 1
        if n >= self.barcode_length and self.barcode_length:
            self.barcode_q_sum += bc_total / self.barcode_length
        if "N" in seq:
            self.n_with_N += 1
        self.n_sampled += 1

    def summary(self) -> dict:
        used = [i for i, n in enumerate(self.pos_n) if n]
        cycles = len(used)
        per_pos_mean = [round(self.pos_sum[i] / self.pos_n[i], 3) for i in used]
        per_pos_lt = [round(self.pos_lt_q30[i] / self.pos_n[i], 5) for i in used]
        denom = self.n_sampled or 1
        total_q = sum(self.pos_sum[i] for i in used)
        total_n = sum(self.pos_n[i] for i in used) or 1
        return {
            "n_reads_sampled": self.n_sampled,
            "n_cycles": cycles,
            "mean_quality": round(total_q / total_n, 3),
            "mean_quality_barcode_region": round(self.barcode_q_sum / denom, 3),
            "frac_reads_with_N": round(self.n_with_N / denom, 6),
            "per_position_mean_quality": per_pos_mean,
            "per_position_frac_below_q30": per_pos_lt,
            "read_length_counts": {str(k): v for k, v in sorted(self.lengths.items())},
            "read_mean_quality_hist": self.read_mean_hist,
        }


def _extract(seq: str, length: int, offset: int, anchor: str,
             anchor_window: int, anchor_mode: str = "position") -> str | None:
    """Pull the barcode out of one read.

    Two modes, because they disagree about what a displaced anchor means
    and the right answer depends on the amplicon:

    position (default)
        The barcode is always the fixed slice at `offset`. The anchor, if
        given, is only a filter: the read is kept when the anchor appears
        in the window after the barcode. Safe when any slippage happens
        between the barcode and the anchor, because the barcode has not
        moved.

    search
        The barcode is the `length` bases immediately 5' of the anchor,
        wherever the anchor is found at or after its designed position.
        Right when slippage happens upstream of the barcode, so barcode
        and anchor move together.

    Measured on MPRA-3 gDNA_BR-1_1: the two differ on 145 of 3.2M reads
    (0.005%), and the difference is not only recovery -- `search` also
    reassigns reads between barcodes of the same plasmid, which is worse
    than dropping them. Hence `position` is the default here. Switch to
    `search` only if the extraction rate says the anchor is genuinely
    drifting.

    The search never looks before the designed position. An anchor-like
    sequence inside the barcode would otherwise win and return a
    frame-shifted k-mer, which silently mislabels the read rather than
    failing.

    `anchor_window` means different things in the two modes, which is why
    its default is small. In `position` it is slack: how far past the
    designed position the anchor may still sit and the read still be
    accepted at the fixed slice. An anchor much later than designed means
    the read structure is not what the config says, so accepting it and
    taking the fixed slice anyway would be wrong -- 8 is about right for a
    26-cycle read. In `search` it is the range to look over, and a larger
    value is the point.
    """
    designed = offset + length
    if not anchor:
        bc = seq[offset:designed]
        return bc if len(bc) == length else None

    if anchor_mode == "search":
        if seq.startswith(anchor, designed):
            return seq[offset:designed]
        hit = seq.find(anchor, designed, designed + anchor_window)
        if hit < designed:
            return None
        return seq[hit - length:hit]

    bc = seq[offset:designed]
    if len(bc) < length:
        return None
    if anchor not in seq[designed:designed + len(anchor) + anchor_window]:
        return None
    return bc


def detect_orientation(fastq_path: str | Path, exact_fwd: dict,
                       exact_rc: dict, length: int, offset: int,
                       anchor: str, anchor_rc: str, anchor_window: int,
                       probe_reads: int = 200_000,
                       anchor_mode: str = "position") -> dict:
    """Which strand does Read1 carry, and is the anchor where we expect?

    The probe is deliberately anchor-free: it takes the k-mer at the
    configured offset and asks which whitelist it matches, the designed
    barcodes or their reverse complements. Requiring the anchor here would
    be circular, because a read on the other strand carries a different
    constant sequence, so an anchor-dependent probe cannot see the very
    flip it is meant to detect.

    The anchor is then checked separately, in both orientations. A library
    whose reads match a whitelist but carry neither anchor is counted
    without the anchor filter, and `anchor_found` says so, rather than the
    anchor silently rejecting every read.

    Both hit rates are always reported, so a wrong call is a number in the
    QC table rather than an empty count column.
    """
    seen = fwd = rc = 0
    anchor_at_designed = anchor_rc_at_designed = 0
    designed = offset + length

    with _open_fastq(Path(fastq_path)) as fh:
        handle = iter(fh)
        for record in zip(handle, handle, handle, handle):
            seq = record[1].rstrip("\n")
            kmer = seq[offset:designed]
            if len(kmer) == length:
                if kmer in exact_fwd:
                    fwd += 1
                if kmer in exact_rc:
                    rc += 1
            if anchor and seq.startswith(anchor, designed):
                anchor_at_designed += 1
            if anchor_rc and seq.startswith(anchor_rc, designed):
                anchor_rc_at_designed += 1
            seen += 1
            if seen >= probe_reads:
                break

    denom = seen or 1
    chosen = "fwd" if fwd >= rc else "rc"
    # Which anchor, if either, is actually present often enough to filter on.
    frac_anchor = anchor_at_designed / denom
    frac_anchor_rc = anchor_rc_at_designed / denom
    if not anchor:
        which = ""
    elif max(frac_anchor, frac_anchor_rc) < 0.5:
        which = ""          # neither: do not filter on an absent anchor
    else:
        which = "fwd" if frac_anchor >= frac_anchor_rc else "rc"

    return {"orientation_used": chosen,
            "probe_reads": seen,
            "frac_hit_fwd": round(fwd / denom, 5),
            "frac_hit_rc": round(rc / denom, 5),
            "anchor_orientation": which,
            "anchor_found": bool(which),
            "frac_anchor_at_designed": round(frac_anchor, 5),
            "frac_anchor_rc_at_designed": round(frac_anchor_rc, 5)}


def count_fastq(fastq_path: str | Path, exact: dict, rescue: dict,
                ambiguous: set, length: int, mode: str, anchor: str,
                anchor_window: int, polyg_frac: float, offset: int = 0,
                qc_sample_every: int = 50,
                anchor_mode: str = "position") -> tuple[Counter, Counter, dict]:
    """Count one R1 FASTQ.

    Returns (per-barcode counts, read-level stats, quality summary).
    """
    counts: Counter = Counter()
    stats: Counter = Counter()
    polyg_min = int(round(polyg_frac * length))
    qual = _QualityAccumulator(length)
    use_anchor = bool(anchor) and mode == "strict"

    with _open_fastq(Path(fastq_path)) as fh:
        # Four lines at a time by zipping the handle with itself: no modulo
        # and no branch per line, which at ~20M reads per library is most
        # of the loop's cost.
        handle = iter(fh)
        for index, record in enumerate(zip(handle, handle, handle, handle)):
            seq = record[1].rstrip("\n")
            if index % qc_sample_every == 0:
                qual.add(seq, record[3].rstrip("\n"))

            stats["total_reads"] += 1
            bc = _extract(seq, length, offset,
                          anchor if use_anchor else "", anchor_window,
                          anchor_mode)
            if bc is None:
                stats["reads_anchor_missing" if use_anchor
                      else "reads_too_short"] += 1
                continue

            if mode == "strict" and bc.count("G") >= polyg_min:
                stats["reads_polyg"] += 1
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

    total = stats["total_reads"] or 1
    extracted = total - stats["reads_anchor_missing"] - stats["reads_too_short"]
    stats["reads_extracted"] = extracted
    return counts, stats, qual.summary()


def counts_stem(name: str) -> str:
    for suffix in (".counts.tsv", "_counts.csv", ".counts.csv", ".tsv", ".csv"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return name


def count_one(fastq: str | Path, barcode_rows: list[dict], out_counts: str | Path,
              counting_cfg: dict, qc_sample_every: int = 50,
              sample_id: str = "") -> dict:
    """Count a single library and write its three output files.

    This is the unit of work a Snakemake rule calls, one library per job.
    """
    seq_col = counting_cfg.get("seq_column", "barcode_seq")
    ids = [r["barcode_id"] for r in barcode_rows]
    seqs = [r[seq_col] for r in barcode_rows]
    max_mm = int(counting_cfg.get("max_mismatches", 1))
    mode = counting_cfg.get("mode", "strict")
    anchor = counting_cfg.get("anchor", "") or ""
    anchor_window = int(counting_cfg.get("anchor_window", 24))
    polyg_frac = float(counting_cfg.get("polyg_frac", 0.875))
    offset = int(counting_cfg.get("offset", 0))
    orientation = counting_cfg.get("orientation", "auto")
    anchor_mode = counting_cfg.get("anchor_mode", "position")

    exact, rescue, ambiguous, length = build_matcher(ids, seqs, max_mm)

    safety = polyg_safe(seqs, length, polyg_frac)
    if mode == "strict" and not safety["safe"]:
        raise ValueError(
            f"the poly-G filter would discard a real barcode: "
            f"{safety['worst_barcode']} has {safety['max_g_in_a_real_barcode']} "
            f"G of {length}, at or above the threshold of {safety['threshold_g']}. "
            f"Raise counting.polyg_frac or disable it.")

    orient_info = {"orientation_used": orientation, "frac_hit_fwd": None,
                   "frac_hit_rc": None, "probe_reads": 0,
                   "anchor_orientation": "fwd" if anchor else "",
                   "anchor_found": bool(anchor)}
    if orientation == "auto":
        exact_rc, rescue_rc, ambiguous_rc, _ = build_matcher(
            ids, [revcomp(s) for s in seqs], max_mm)
        orient_info = detect_orientation(
            fastq, exact, exact_rc, length, offset, anchor,
            revcomp(anchor) if anchor else "", anchor_window,
            int(counting_cfg.get("probe_reads", 200_000)), anchor_mode)
        if orient_info["orientation_used"] == "rc":
            exact, rescue, ambiguous = exact_rc, rescue_rc, ambiguous_rc
        # The anchor is chosen from what the probe actually saw, not from
        # the barcode orientation: the two are independent, and filtering
        # on an anchor that is not in the reads would reject every one.
        if anchor:
            which = orient_info.get("anchor_orientation", "")
            if which == "rc":
                anchor = revcomp(anchor)
            elif not which:
                print(f"  note: neither {anchor} nor its reverse complement "
                      f"sits at the designed position in this library "
                      f"(seen in {orient_info['frac_anchor_at_designed']:.1%} "
                      f"and {orient_info['frac_anchor_rc_at_designed']:.1%} of "
                      f"probe reads). Counting without the anchor filter; "
                      f"anchor_found is false in the QC table.")
                anchor = ""
    elif orientation == "rc":
        exact, rescue, ambiguous, length = build_matcher(
            ids, [revcomp(s) for s in seqs], max_mm)
        anchor = revcomp(anchor) if anchor else ""

    counts, stats, quality = count_fastq(
        fastq, exact, rescue, ambiguous, length, mode, anchor,
        anchor_window, polyg_frac, offset, qc_sample_every, anchor_mode)

    out_counts = Path(out_counts)
    _tsv.write_rows(out_counts,
                    [{"barcode_id": b, "count": counts.get(b, 0)} for b in ids],
                    fieldnames=["barcode_id", "count"])

    stem = counts_stem(out_counts.name)
    _tsv.write_pairs(out_counts.parent / f"{stem}.stats.tsv",
                     sorted(stats.items()))

    quality.update(orient_info)
    quality["sample_id"] = sample_id or stem
    quality["fastq"] = Path(fastq).name
    (out_counts.parent / f"{stem}.readqc.json").write_text(json.dumps(quality))

    total = stats["total_reads"] or 1
    matched = stats["reads_matched_exact"] + stats["reads_matched_1mm"]
    extracted = stats.get("reads_extracted", total)
    return {
        "sample_id": quality["sample_id"],
        "fastq": Path(fastq).name,
        "total_reads": stats["total_reads"],
        "reads_extracted": extracted,
        "frac_barcode_extracted": round(extracted / total, 5),
        "matched": matched,
        "match_rate": round(matched / total, 5),
        "frac_polyg_of_extracted": round(
            stats.get("reads_polyg", 0) / (extracted or 1), 5),
        "barcodes_detected": sum(1 for b in ids if counts.get(b, 0) > 0),
        "barcodes_designed": len(ids),
        "orientation_used": orient_info["orientation_used"],
        "frac_hit_fwd": orient_info["frac_hit_fwd"],
        "frac_hit_rc": orient_info["frac_hit_rc"],
        "mean_quality": quality["mean_quality"],
    }


def _count_job(job: dict) -> dict:
    """Top-level so it can be sent to a worker process."""
    return count_one(job["fastq"], job["barcode_rows"], job["out_counts"],
                     job["counting"], job["qc_sample_every"], job["sample_id"])


def run(cfg, overwrite: bool = False, qc_sample_every: int | None = None,
        workers: int | None = None) -> list[dict]:
    """Count every library in a run config. The local / CLI path.

    On the cluster, Snakemake calls `python -m mpra.counting` once per
    library instead, so each one is its own job with its own log and
    retry. This function is the same work in one process, for a laptop.
    """
    import os

    fastq_dir = cfg.paths.get("fastq_dir")
    if fastq_dir is None:
        raise ValueError("paths.fastq_dir must be set to run the count step")
    counts_dir = Path(cfg.paths.get("counts_dir", cfg.out_dir / "counts"))
    counts_dir.mkdir(parents=True, exist_ok=True)

    every = qc_sample_every or cfg.counting.get("qc_sample_every", 50)
    barcode_rows = _tsv.read_rows(cfg.paths["barcodes"])
    _tsv.require_columns(barcode_rows,
                         ["barcode_id", cfg.counting["seq_column"]],
                         str(cfg.paths["barcodes"]))
    samples = _tsv.read_rows(cfg.paths["samples"])
    _tsv.require_columns(samples, ["sample_id", "counts_file"],
                         str(cfg.paths["samples"]))

    # Resolve every FASTQ up front, so a missing or ambiguous file fails
    # now rather than after ten minutes of work.
    jobs = []
    for s in samples:
        out_counts = counts_dir / s["counts_file"]
        if out_counts.exists() and not overwrite:
            print(f"  {s['sample_id']}: counts exist, skipping "
                  f"(use --overwrite to redo)")
            continue
        pattern = s.get("fastq_r1_glob") or f"{s['sample_id']}*_R1*.fastq.gz"
        matches = sorted(Path(fastq_dir).glob(pattern))
        if not matches:
            raise FileNotFoundError(
                f"No FASTQ matching {pattern!r} in {fastq_dir} for "
                f"{s['sample_id']}")
        if len(matches) > 1:
            raise ValueError(f"{s['sample_id']}: {pattern!r} matched "
                             f"{len(matches)} files: {[m.name for m in matches]}")
        jobs.append({"fastq": str(matches[0]), "barcode_rows": barcode_rows,
                     "out_counts": str(out_counts), "counting": cfg.counting,
                     "qc_sample_every": every, "sample_id": s["sample_id"]})

    if not jobs:
        return []

    if workers is None:
        slurm = os.environ.get("SLURM_CPUS_PER_TASK", "")
        available = int(slurm) if slurm.isdigit() else (os.cpu_count() or 1)
        workers = max(1, min(len(jobs), available))
    print(f"  counting {len(jobs)} librar{'y' if len(jobs) == 1 else 'ies'} "
          f"on {workers} worker{'' if workers == 1 else 's'}")

    if workers == 1:
        results = [_count_job(j) for j in jobs]
    else:
        import multiprocessing as mp
        with mp.get_context("spawn").Pool(workers) as pool:
            results = pool.map(_count_job, jobs)

    for r in sorted(results, key=lambda r: r["sample_id"]):
        print(f"  {r['sample_id']}: {r['total_reads']:,} reads, "
              f"{r['matched']:,} matched ({r['match_rate']:.1%}), "
              f"{r['orientation_used']}, mean Q{r['mean_quality']:.1f}")
    return results


def main(argv=None) -> int:
    """`python -m mpra.counting` -- count one library. Called by Snakemake."""
    import argparse

    ap = argparse.ArgumentParser(description="Count barcodes in one R1 FASTQ.")
    ap.add_argument("--fastq", required=True)
    ap.add_argument("--barcodes", required=True, help="barcode whitelist TSV")
    ap.add_argument("--output", required=True, help="counts TSV to write")
    ap.add_argument("--sample-id", default="")
    ap.add_argument("--mode", default="strict", choices=["strict", "shawn_compat"])
    ap.add_argument("--anchor", default="")
    ap.add_argument("--anchor-window", type=int, default=8)
    ap.add_argument("--anchor-mode", default="position",
                    choices=["position", "search"],
                    help="position: barcode is the fixed slice, anchor only "
                         "filters. search: barcode is taken 5' of the located "
                         "anchor.")
    ap.add_argument("--offset", type=int, default=0)
    ap.add_argument("--orientation", default="auto", choices=["auto", "fwd", "rc"])
    ap.add_argument("--mismatches", type=int, default=1)
    ap.add_argument("--polyg-frac", type=float, default=0.875)
    ap.add_argument("--probe-reads", type=int, default=200_000)
    ap.add_argument("--seq-column", default="barcode_seq")
    ap.add_argument("--qc-sample-every", type=int, default=50)
    args = ap.parse_args(argv)

    rows = _tsv.read_rows(args.barcodes)
    _tsv.require_columns(rows, ["barcode_id", args.seq_column], args.barcodes)

    summary = count_one(
        args.fastq, rows, args.output,
        {"mode": args.mode, "anchor": args.anchor,
         "anchor_window": args.anchor_window, "offset": args.offset,
         "anchor_mode": args.anchor_mode,
         "orientation": args.orientation, "max_mismatches": args.mismatches,
         "polyg_frac": args.polyg_frac, "probe_reads": args.probe_reads,
         "seq_column": args.seq_column},
        args.qc_sample_every, args.sample_id)

    for key, value in summary.items():
        print(f"  {key}: {value}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
